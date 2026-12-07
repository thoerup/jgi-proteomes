#!/usr/bin/env python3
"""Fetch protein sequences for JGI-sourced rows of a TSV from the JGI Data Portal.

Input columns (tab separated):
    1 label      appended to the FASTA header of each sequence it names
    2 domain     Bacteria/Eukaryota; only used to order which portal is tried first
    3 organism   JGI genome display name, e.g. "Selaginella moellendorffii v1.0"
    4 accession  protein id, unique only within column 3
    5 source     only rows whose last non-empty field is "jgi" are processed

There is no per-protein endpoint at JGI, so whole proteomes are downloaded and
the sequences pulled out locally.  Rows are grouped by organism (which is also
what makes column 4 unambiguous), so each proteome is fetched once no matter how
many accessions reference it.  Proteomes are cached, making reruns free.

See NOTES-jgi-api.md for the API details this relies on, all verified live.
"""

import sys

if sys.version_info < (3, 7):
    sys.exit("jgi_fetch_proteins needs Python 3.7 or newer; this is %s" % sys.version.split()[0])

import argparse
import base64
import gzip
import http.client
import io
import json
import os
import re
import shutil
import socket
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile

PORTAL_LIST = "https://files.jgi.doe.gov/{portal}_file_list/"
DOWNLOAD_POST = "https://files-download.jgi.doe.gov/download_files/"
DOWNLOAD_GET = "https://files-download.jgi.doe.gov/download_files/{jamo_id}/"
RESTORE = "https://files.jgi.doe.gov/request_archived_files/"
RESTORE_STATUS = "https://files.jgi.doe.gov/request_archived_files/requests/{rid}"

# Portal index groups paged by --deep-index.  Phycocosm has no endpoint of its
# own that returns anything (phycocosm_file_list answers every query, even q=*,
# with zero organisms); its genomes are served by mycocosm_file_list under the
# "phycocosm" group (295 organisms, a superset of "algae").  "fungi" is 3880.
PORTAL_GROUPS = {"mycocosm": ["phycocosm", "fungi"]}

# Page size cap reported by the API (max_page_size).
PAGE = 50


def log(msg):
    print(msg, file=sys.stderr, flush=True)


class JGIError(RuntimeError):
    pass


class AuthError(JGIError):
    """401: the token is dead; nothing further in the run can succeed."""


class StoreFullError(JGIError):
    """No room left where the proteomes are being written."""


SSL_REMEDY = (
    "TLS certificate verification failed. On macOS with the python.org "
    "installer this means the certificates were never installed: run "
    "'/Applications/Python 3.x/Install Certificates.command' (or 'pip install "
    "certifi' and set SSL_CERT_FILE to the path certifi.where() prints)."
)


def ensure_space(path, need, margin=200 * 1024 * 1024):
    """Refuse to start a download that cannot fit, with a margin."""
    try:
        free = shutil.disk_usage(path).free
    except OSError:
        return
    if free < (need or 0) + margin:
        raise StoreFullError("only %.1f MB free at %s, need %.1f MB plus margin"
                             % (free / 1e6, path, (need or 0) / 1e6))


# --------------------------------------------------------------------------
# HTTP
# --------------------------------------------------------------------------

def token_expiry(token):
    """Expiry (epoch seconds) from the JWT payload, or None if unreadable.

    The token is not verified here; only its exp claim is read, so a run can
    warn up front instead of 401ing hours in.
    """
    try:
        payload = token.split(".")[1]
        payload += "=" * (-len(payload) % 4)
        return int(json.loads(base64.urlsafe_b64decode(payload))["exp"])
    except Exception:
        return None


TOKEN_SOURCE = [""]  # where the last load_token() found it, for --check


def _read_token_file(path):
    with open(path, encoding="utf-8-sig", errors="replace") as fh:
        tok = fh.read().strip()
    if tok.startswith("{\\rtf"):
        raise JGIError("%s is an RTF document, not plain text (TextEdit's default). "
                       "Save it as plain text: Format > Make Plain Text." % path)
    # Tolerate a pasted `export JGI_TOKEN='...'` line and quotes of any kind.
    tok = re.sub(r"^\s*(export\s+)?JGI_TOKEN\s*=\s*", "", tok)
    return tok.strip("\'\"\u2018\u2019\u201c\u201d \t\r\n")


def load_token(token_file=None):
    """The JGI session token, from the first of:

      1. --token-file PATH (or JGI_TOKEN_FILE in the environment)
      2. jgi_token.txt in the current directory or next to the scripts
      3. the JGI_TOKEN environment variable
      4. ~/.jgi_token

    A file is the practical route when the shell's variable cannot be changed
    (a running container) or should not hold secrets.  The file may contain
    the bare token, "Bearer <token>", or a whole `export JGI_TOKEN=...` line.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    explicit = token_file or os.environ.get("JGI_TOKEN_FILE")
    candidates = ([explicit] if explicit else []) + [
        os.path.join(os.getcwd(), "jgi_token.txt"), os.path.join(here, "jgi_token.txt")]
    for path in candidates:
        if path and os.path.exists(path):
            tok = _read_token_file(path)
            if tok:
                TOKEN_SOURCE[0] = path
                log("token read from %s" % path)
                return tok
    tok = os.environ.get("JGI_TOKEN", "").strip().strip("\'\"\u2018\u2019\u201c\u201d")
    if tok:
        TOKEN_SOURCE[0] = "JGI_TOKEN environment variable"
        return tok
    path = os.path.expanduser("~/.jgi_token")
    if os.path.exists(path):
        tok = _read_token_file(path)
        if tok:
            TOKEN_SOURCE[0] = path
            log("token read from %s" % path)
            return tok
    TOKEN_SOURCE[0] = "(none found)"
    return ""


# A small Phytozome file (Selaginella primaryTranscriptOnly, 5.1 MB) used by
# --check to prove that a download, the only call that enforces auth, works.
CHECK_FILE_ID = "52b9c8d1166e730e43a3503d"


def self_check(token_file=None, cache_dir="jgi_cache", store=None):
    """Print what a run would use and test one authenticated download."""
    import platform
    print("python      : %s (%s)" % (platform.python_version(), sys.executable))
    print("library     : %s" % os.path.abspath(__file__))
    where = store or os.getcwd()
    try:
        print("disk        : %.1f GB free at %s" % (shutil.disk_usage(where).free / 1e9, where))
    except OSError as e:
        print("disk        : cannot stat %s (%s)" % (where, e))
    try:
        tok = load_token(token_file)
    except JGIError as e:
        print("token       : %s" % e)
        return 2
    print("token from  : %s" % TOKEN_SOURCE[0])
    if not tok:
        print("token       : MISSING (see --help for where it is looked for)")
        return 2
    if tok.split()[-1].count(".") != 2:
        print("token       : does not look like a JGI session token (expected three dot-separated "
              "parts); check that the whole token was copied")
    exp = token_expiry(tok.split()[-1])
    if exp is None:
        print("token       : could not read expiry (is it the whole token?)")
    else:
        left = (exp - time.time()) / 3600
        print("token       : %s until %s (%+.1f h)" % ("valid" if left > 0 else "EXPIRED",
              time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime(exp)), left))
    idx = load_index(cache_dir)
    print("index       : %s" % ("%d genomes" % len(idx) if idx else "not found (names will be resolved online)"))
    try:
        client = Client(tok, timeout=120, retries=1)
        t0 = time.time()
        data = client.get_bytes(DOWNLOAD_GET.format(jamo_id=CHECK_FILE_ID))
        print("download    : OK, %d bytes in %.1fs, auth works" % (len(data), time.time() - t0))
        return 0
    except JGIError as e:
        print("download    : FAILED: %s" % e)
        return 1



class Client:
    """Thin JDP client.

    Auth is "Authorization: Bearer <token>".  The token copied from the Data
    Portal may or may not already carry the "Bearer " prefix, so it is
    normalised to exactly one: sending it twice is rejected with 401 "Token
    string should not contain spaces", and sending the bare token with no
    keyword is rejected with a plain 401.  Note that the search endpoints
    answer unauthenticated requests, so only a download proves auth works.

    Every request is retried with exponential backoff on transient failures
    (connection errors, timeouts, truncated bodies, 429 and 5xx).  4xx other
    than 429 are final: 401 is an expired token, 404 an unknown code.
    """

    RETRYABLE = (urllib.error.URLError, http.client.HTTPException,
                 socket.timeout, ConnectionError, TimeoutError)

    def __init__(self, token, timeout=600, retries=4, require=True):
        if not token:
            if require:
                raise JGIError(
                    "no JGI token: set JGI_TOKEN, or put the token in the file named by "
                    "JGI_TOKEN_FILE (default ~/.jgi_token).  Get one from "
                    "https://data.jgi.doe.gov -> avatar menu -> 'Copy My Session Token'."
                )
            # Resolution-only runs need no auth: the list/search endpoints answer
            # unauthenticated requests.  Downloads would 401.
            log("note: no JGI token; resolving names only, downloads would fail")
            self.token = None
        else:
            token = token.strip()
            # Accept the token with or without the prefix; emit exactly one.
            while token.lower().startswith("bearer "):
                token = token[7:].strip()
            self.token = "Bearer " + token
        self.timeout = timeout
        self.retries = retries
        self.calls = 0

    def warn_if_expiring(self):
        if not self.token:
            return
        exp = token_expiry(self.token[7:])
        if exp is None:
            log("note: could not read the token's expiry; a run may 401 partway if it expires")
            return
        left = exp - time.time()
        if left <= 0:
            # Resolution works without auth; only downloads will 401.
            log("WARNING: the JGI session token expired at %s; resolution still works, "
                "every download will fail with 401 until a fresh token is supplied"
                % time.strftime("%Y-%m-%d %H:%M UTC", time.gmtime(exp)))
            return
        if left < 3600:
            log("WARNING: the JGI session token expires in %d min; a long run will "
                "401 partway; rerun with a fresh token to continue (the cache keeps "
                "what was already fetched)" % (left // 60))
        else:
            log("token valid for another %.1f h" % (left / 3600))

    def _request(self, req):
        """Perform a request and read the whole body, retrying transient failures."""
        if self.token:
            req.add_header("Authorization", self.token)
        attempt = 0
        while True:
            self.calls += 1
            try:
                with urllib.request.urlopen(req, timeout=self.timeout) as r:
                    return r.read(), r.headers
            except urllib.error.HTTPError as e:
                body = e.read()[:200].decode("utf-8", "replace")
                if e.code == 401:
                    raise AuthError(
                        "401 from JGI: the session token is invalid or has expired. "
                        "Session tokens are short lived; copy a fresh one from the Data Portal."
                    ) from e
                if e.code != 429 and e.code < 500:
                    raise JGIError("HTTP %s from %s: %s" % (e.code, req.full_url, body)) from e
                problem = "HTTP %s: %s" % (e.code, body.strip() or "(no body)")
            except self.RETRYABLE as e:
                reason = getattr(e, "reason", None)
                if isinstance(reason, ssl.SSLCertVerificationError) or \
                        "CERTIFICATE_VERIFY_FAILED" in str(e):
                    raise JGIError(SSL_REMEDY) from e
                problem = "%s: %s" % (type(e).__name__, e)
            attempt += 1
            if attempt > self.retries:
                raise JGIError("giving up on %s after %d attempts (%s)"
                               % (req.full_url, attempt, problem))
            delay = 2 ** attempt
            log("      %s; retry %d/%d in %ds" % (problem, attempt, self.retries, delay))
            time.sleep(delay)

    def get_json(self, url, params=None):
        if params:
            url = url + "?" + urllib.parse.urlencode(params)
        body, _ = self._request(urllib.request.Request(url))
        try:
            return json.loads(body)
        except ValueError:
            raise JGIError("non-JSON response from %s: %r" % (url, body[:120]))

    def get_bytes(self, url):
        body, _ = self._request(urllib.request.Request(url))
        return body

    def post_json(self, url, payload):
        req = urllib.request.Request(
            url, data=json.dumps(payload).encode(), method="POST",
            headers={"Content-Type": "application/json"})
        body, headers = self._request(req)
        return body, headers.get("Content-Type", "")


# --------------------------------------------------------------------------
# Input parsing
# --------------------------------------------------------------------------

class Row:
    __slots__ = ("lineno", "fields", "is_jgi", "result")

    def __init__(self, lineno, fields):
        self.lineno = lineno
        self.fields = fields
        self.result = ""
        src = last_nonempty(fields)
        self.is_jgi = src.strip().lower() == "jgi"

    @property
    def label(self):
        return self.fields[0].strip() if len(self.fields) > 0 else ""

    @property
    def domain(self):
        return self.fields[1].strip() if len(self.fields) > 1 else ""

    @property
    def organism(self):
        return self.fields[2].strip() if len(self.fields) > 2 else ""

    @property
    def accession(self):
        return self.fields[3].strip() if len(self.fields) > 3 else ""


def last_nonempty(fields):
    """Last field that is not blank.

    The input has CRLF endings and at least one row carries a trailing tab, so
    its literal last field is "" rather than the source tag.  Taking the last
    non-empty field keeps such rows instead of silently dropping them.
    """
    for f in reversed(fields):
        if f.strip():
            return f
    return ""


def decode_text(raw, what):
    """UTF-8 (with or without BOM), else Windows-1252 with a warning.

    A CAZy export saved by Excel on a Mac or Windows can be cp1252; a strict
    UTF-8 decode would abort the whole run on the first accented strain name.
    """
    try:
        return raw.decode("utf-8-sig")
    except UnicodeDecodeError:
        log("note: %s is not UTF-8; reading it as Windows-1252" % what)
        return raw.decode("cp1252", "replace")


def read_rows(path):
    with open(path, "rb") as fh:
        raw = fh.read()
    text = decode_text(raw, path)
    crlf = b"\r\n" in raw
    lines = text.splitlines()
    rows = []
    for i, line in enumerate(lines, 1):
        if not line.strip():
            continue
        rows.append(Row(i, line.split("\t")))
    return rows, crlf


# --------------------------------------------------------------------------
# Organism name -> portal record
# --------------------------------------------------------------------------

# JGI display names occasionally contain a zero-width space ("Abortiporus
# biennis \u200bCIRM-BRFM 1778 v1.0"), which the CAZy export renders as "?".
# Both are dropped before comparing, so the two spellings meet in the middle.
INVISIBLE_RE = re.compile(r"[\u200b-\u200f\ufeff\u00a0?]")


def norm(name):
    return re.sub(r"\s+", " ", INVISIBLE_RE.sub("", name or "")).strip().lower()


def loose(name):
    """norm() with all whitespace removed: "PhC 192" and "PhC192" compare equal.

    The CAZy export and JGI disagree on spaces inside strain codes often enough
    (NRRL 22315 / NRRL22315, CCMP 2712 / CCMP2712) that this second key is
    worth a try after the exact one.  It is still a whole-name comparison.
    """
    return re.sub(r"\s+", "", norm(name))


def binomial(name):
    """First two words: the species-level key used by --species-fallback."""
    words = norm(strip_version(name)).split()
    return " ".join(words[:2])


VERSION_RE = re.compile(r"\s+v(\d+)(?:\.(\d+))?$", re.I)


def strip_version(name):
    return VERSION_RE.sub("", name or "").strip()


def version_suffixes(name):
    """Code suffixes implied by the display name's version: v5.6 -> 5_6, 5; v1.0 -> 1."""
    m = VERSION_RE.search(name or "")
    if not m:
        return []
    major, minor = m.group(1), m.group(2)
    out = []
    if minor and minor != "0":
        out.append("%s_%s" % (major, minor))  # Chlre5_6 for "... v5.6"
    out.append(major)
    return out


def candidate_codes(name):
    """Guess JGI portal short codes for a display name, most likely first.

    Mycocosm/Phycocosm codes are built from the genus and species epithet plus
    a version digit, e.g. "Acephala macrosclerotiorum ... v1.0" -> Acema1 and
    "Chlamydomonas reinhardtii CC-503 v5.6" -> Chlre5_6.  Suffixes taken from
    the name's version go first, then 1..3; stems go 3+2 letters first.  The
    convention is common but not universal (Scheffersomyces stipitis is
    Picst3, strain-coded genomes are TetrdesSNI2_1), so every guess is
    confirmed against the record's own name before use, and the ones the
    heuristic cannot reach are what --deep-index is for.
    """
    base = strip_version(name)
    words = re.findall(r"[A-Za-z]+", base)
    if not words:
        return []
    genus = words[0]
    species = words[1] if len(words) > 1 else ""
    stems = []
    for glen in (3, 4):
        for slen in (2, 3, 4):
            stem = genus[:glen].capitalize() + species[:slen].lower()
            if stem not in stems:
                stems.append(stem)
    suffixes = version_suffixes(name)
    for n in ("1", "2", "3"):
        if n not in suffixes:
            suffixes.append(n)
    out = []
    for suffix in suffixes:
        for stem in stems:
            code = stem + suffix
            if code not in out:
                out.append(code)
    return out


def files_of(org):
    return org.get("files") or []


def match_exact(payload, target):
    for org in payload.get("organisms") or []:
        if norm(org.get("name")) == norm(target):
            return org
    return None


def resolve_via_list_query(client, name, portal):
    """Portal-scoped free-text query; answers with the genome's full file list.

    Phytozome and IMG genomes come back this way with their display name
    matching column 3 verbatim.  The portal-scoped endpoint is what makes this
    cheap: the global /search/ endpoint took 48 s and 5 MB for a common name,
    phytozome_file_list/?q= answered the same name in 2.5 s.
    """
    q = strip_version(name)
    try:
        data = client.get_json(PORTAL_LIST.format(portal=portal),
                               {"q": q, "x": PAGE, "api_version": 2})
    except JGIError as e:
        log("    %s query failed for %r: %s" % (portal, q, e))
        return None, None
    org = match_exact(data, name)
    if org and files_of(org):
        return org, ("%s:q" % portal, {"portal": portal, "q": q})
    return None, None


def resolve_via_code(client, name, max_probes):
    """Probe guessed short codes on Mycocosm (which also serves Phycocosm).

    Mycocosm's annotated genomes are not reachable by free-text query at all --
    a query for "Acephala macrosclerotiorum" returns only its raw sequencing
    projects, never the Acema1 portal, so this path is what covers them.
    Each probe is one round trip (about 0.5-4 s); max_probes caps the fan-out
    for names that will never resolve.
    """
    codes = candidate_codes(name)
    if max_probes:
        codes = codes[:max_probes]
    for code in codes:
        try:
            data = client.get_json(PORTAL_LIST.format(portal="mycocosm"),
                                   {"organism": code, "api_version": 2})
        except JGIError:
            continue  # unknown code answers 404
        org = match_exact(data, name)
        if org and files_of(org):
            return org, ("mycocosm:%s" % code, {"portal": "mycocosm", "code": code})
    return None, None


def resolve_via_index(client, name, cache):
    """Last resort: page a portal's whole index looking for an exact name.

    Correct but slow (6-60 s per 50-organism page: 6 pages for phycocosm,
    ~78 for fungi), so it only runs under --deep-index.  The name->code pairs
    it sees are cached along the way, so a sweep is paid at most once.
    """
    for portal, groups in PORTAL_GROUPS.items():
        for group in groups:
            page = 1
            while True:
                params = {"group": group, "x": PAGE, "api_version": 2, "p": page,
                          "ff[file_name_pattern]": r".*protein.*\.fa.*"}
                t0 = time.time()
                try:
                    data = client.get_json(PORTAL_LIST.format(portal=portal), params)
                except JGIError as e:
                    log("    index page %d of %s/%s failed: %s" % (page, portal, group, e))
                    break
                orgs = data.get("organisms") or []
                log("    index %s/%s page %d: %d organisms (%s-%s), %.0fs"
                    % (portal, group, page, len(orgs), data.get("start"), data.get("end"),
                       time.time() - t0))
                if not orgs:
                    break
                for org in orgs:
                    if org.get("name") and org.get("portal_detail_id"):
                        cache.setdefault("codes", {})[norm(org["name"])] = {
                            "portal": portal, "code": org["portal_detail_id"]}
                    if norm(org.get("name")) == norm(name) and files_of(org):
                        return org, ("%s:index" % portal,
                                     {"portal": portal, "code": org["portal_detail_id"]})
                # next_page is an integer, or false on the last page (observed).
                nxt = data.get("next_page")
                if not nxt:
                    break
                page = nxt if isinstance(nxt, int) else page + 1
    return None, None


def load_index(cache_dir):
    """The Mycocosm index written by jgi_survey.py, if one is to hand.

    Looked for in the cache dir, then in data/ next to this script (the repo
    ships a sweep).  With it, every Mycocosm/Phycocosm display name resolves
    offline and the network is only touched for names it lacks.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    for path in (os.path.join(cache_dir, "index-mycocosm.json"),
                 os.path.join(here, "data", "index-mycocosm.json")):
        if os.path.exists(path):
            with open(path) as fh:
                idx = json.load(fh)
            orgs = list((idx.get("organisms") or {}).values())
            log("using Mycocosm index %s (%d genomes)" % (path, len(orgs)))
            return orgs
    return None


def index_record(rec):
    """An index record in the shape the API returns, as ids_payload expects."""
    return {"id": rec["id"], "name": rec["name"], "kingdom": rec["kingdom"],
            "portal_detail_id": rec.get("code"),
            "top_hit": {"_id": rec["top_hit"]} if rec.get("top_hit") else {},
            "files": rec.get("files") or []}


def resolve_via_index_file(name, index, species_fallback=False):
    """Offline: exact name, then whitespace-insensitive, then (opt-in) species.

    Returns (org, how).  The species fallback takes every index genome whose
    binomial matches and prefers the one with the most protein files; it is
    logged as such because the accessions of a *different* strain will not be
    in it: fine for "does JGI have this species", wrong for mining.
    """
    if not index:
        return None, None
    key = norm(name)
    for rec in index:
        if norm(rec.get("name")) == key and rec.get("files"):
            return index_record(rec), "index:exact"
    lkey = loose(name)
    for rec in index:
        if loose(rec.get("name")) == lkey and rec.get("files"):
            log("    note: matched ignoring spaces: %r" % rec.get("name"))
            return index_record(rec), "index:loose"
    if species_fallback:
        b = binomial(name)
        # "Genus sp." is not a species: two "sp." records are different organisms.
        if len(b.split()) == 2 and b.split()[1] not in ("sp", "sp.", "cf", "cf.", "aff", "aff."):
            hits = [rec for rec in index if binomial(rec.get("name")) == b and rec.get("files")]
            if hits:
                hits.sort(key=lambda r: -len(r["files"]))
                log("    SPECIES FALLBACK: no genome named %r; using %r (%d candidate%s)"
                    % (name, hits[0]["name"], len(hits), "" if len(hits) == 1 else "s"))
                return index_record(hits[0]), "index:species"
    return None, None


def resolve_cached(client, name, route):
    """Re-fetch a genome by the route that found it last time."""
    params = {"api_version": 2}
    if route.get("code"):
        # organism=<code> is only honoured by mycocosm; phytozome answers it
        # with an empty 200, so those are cached by their query instead.
        params["organism"] = route["code"]
    elif route.get("q"):
        params.update({"q": route["q"], "x": PAGE})
    else:
        return None
    data = client.get_json(PORTAL_LIST.format(portal=route["portal"]), params)
    org = match_exact(data, name)
    return org if org and files_of(org) else None


def resolve_organism(client, name, domain, cache, args, index=None):
    org, how = resolve_via_index_file(name, index, getattr(args, "species_fallback", False))
    if org:
        return org, how

    route = (cache.get("codes") or {}).get(norm(name))
    if route:
        try:
            org = resolve_cached(client, name, route)
            if org:
                return org, "cache:%s" % (route.get("code") or route.get("q"))
        except JGIError:
            pass

    # Domain (column 2) only orders the attempts: bacteria/archaea are IMG
    # genomes, so try that first for them; everything else is Phytozome or
    # Mycocosm/Phycocosm.  Every portal is still tried either way.
    steps = [
        lambda: resolve_via_list_query(client, name, "phytozome"),
        lambda: resolve_via_code(client, name, args.max_probes),
        lambda: resolve_via_list_query(client, name, "img"),
    ]
    if norm(domain) in ("bacteria", "archaea"):
        steps.insert(0, steps.pop())

    for step in steps:
        org, how = step()
        if org:
            label, route = how
            cache.setdefault("codes", {})[norm(name)] = route
            return org, label
    if args.deep_index:
        org, how = resolve_via_index(client, name, cache)
        if org:
            label, route = how
            cache.setdefault("codes", {})[norm(name)] = route
            return org, label
    return None, None


# --------------------------------------------------------------------------
# Choosing protein FASTAs
# --------------------------------------------------------------------------

# Protein FASTAs, as named across JGI's portals and release generations:
#   Acema1_GeneCatalog_proteins_20150224.aa.fasta.gz        Mycocosm, classic
#   Lipchi1_FilteredModels1_proteins_2023-09-10.fasta.gz    Mycocosm, 2023+ (no .aa)
#   Albya1_all_proteins_2024-02-28.fasta.gz                 Mycocosm, 2023+ all models
#   Phatr2_chromosomes_geneModels_FilteredModels2_aa.fasta.gz   older Phycocosm (_aa)
#   proteins.Helro1_FilteredModels3.fasta.gz                old Genome Portal animals
#   Smoellendorffii_91_protein_primaryTranscriptOnly.fa.gz  Phytozome
#   Aspac1_all_proteins.fasta.gz                            Mycocosm, undated
#   97188.assembled.faa                                     IMG
PROTEIN_RE = re.compile(
    r"(\.aa\.fasta(\.gz)?$)"
    r"|(_aa\.fasta(\.gz)?$)"
    r"|(protein[s]?(_primaryTranscriptOnly)?\.fa(sta)?(\.gz)?$)"
    r"|(proteins?_\d{4}-\d{2}-\d{2}\.fasta(\.gz)?$)"
    r"|(^proteins\..*\.fasta(\.gz)?$)"
    r"|(\.faa(\.gz)?$)",
    re.I)
# Same stems also appear on things that are not proteomes: promoter DNA, the
# per-protein annotation tables (_KEGG/_KOG/_GO/_IPR/_SigP.tab.gz), nucleotide
# model files (_nt.fasta), .info.txt sidecars, tarballs and gff.
NOT_PROTEIN_RE = re.compile(
    r"(promoter)|(\.tab(\.gz)?$)|(transcript)|(_CDS_)|(\.nt\.fasta)|(_nt\.fasta)|(cds\.fa)"
    r"|(\.info\.txt$)|(\.tar(\.gz)?$)|(\.gff)|(proteinId_)|(\.readme)", re.I)
# "primaryTranscriptOnly" marks one protein per gene rather than a nucleotide
# file, and those are the smallest proteomes on offer, so it must not trip the
# "transcript" exclusion above.  Dropping the qualifier before testing keeps
# Smoellendorffii_91_protein_primaryTranscriptOnly.fa.gz while still rejecting
# Smoellendorffii_91_transcript_primaryTranscriptOnly.fa.gz.
PRIMARY_ONLY_RE = re.compile(r"_?primaryTranscriptOnly", re.I)


# Which gene-model set a protein FASTA holds, best first.  Rank 0 is the
# filtered / best-models set (the "most likely gene model"): Mycocosm's
# GeneCatalog and FilteredModels, Phytozome's primaryTranscriptOnly, and the
# primary alleles of a diploid assembly.  Rank 2 is every model, rank 3 the
# secondary alleles, which for 16 of 1,444 genomes in one survey is the
# *smallest* file, so size alone would have picked the wrong models there.
KIND_RANKS = [
    (0, re.compile(r"GeneCatalog|FilteredModels|best_proteins|filtered_proteins|"
                   r"primary_alleles|primaryTranscriptOnly", re.I)),
    (2, re.compile(r"all_proteins|AllModels", re.I)),
    (3, re.compile(r"secondary_alleles", re.I)),
]
# Partial sets that must never outrank the main file of the same kind: the
# diatoms' "bd_unmapped" models (scaffolds not placed on chromosomes).
PARTIAL_RE = re.compile(r"unmapped", re.I)


def kind_rank(name):
    for rank, rx in KIND_RANKS:
        if rx.search(name):
            return rank + (1 if PARTIAL_RE.search(name) else 0)
    return 1 + (1 if PARTIAL_RE.search(name) else 0)  # plain protein.fa.gz, ExternalModels, unrecognised


def protein_files(org):
    """Protein FASTAs for an organism, best gene-model set first.

    Order is by kind (see KIND_RANKS), then by size within a kind: the
    filtered gene catalogue / primary-transcript set is both the better answer
    and the smaller file, the all-models file is the fallback, and secondary
    alleles come last: primary transcripts and best models first, as the
    most likely gene model.
    """
    seen, out = {}, []
    for f in files_of(org):
        n = f.get("file_name") or ""
        if not PROTEIN_RE.search(n) or NOT_PROTEIN_RE.search(PRIMARY_ONLY_RE.sub("", n)):
            continue
        key = (n, f.get("file_size"))
        if key in seen:
            continue
        seen[key] = 1
        out.append(f)
    out.sort(key=lambda f: (kind_rank(f.get("file_name") or ""),
                            f.get("file_size") or 0, f.get("file_name") or ""))
    return out


# --------------------------------------------------------------------------
# Download
# --------------------------------------------------------------------------

def safe_name(file_name):
    """A JGI file name made safe for every filesystem (no separators, colons)."""
    return re.sub(r"[\\/:\x00]", "_", file_name or "unnamed")


def ids_payload(org, fileinfo):
    """Body shared by the download and restore endpoints."""
    entry = {"file_ids": [fileinfo["_id"]]}
    top = (org.get("top_hit") or {}).get("_id")
    if top:
        entry["top_hit"] = top
    # Mycocosm (and hence Phycocosm) downloads are rejected without the portal id.
    if org.get("mycocosm_portal_id"):
        entry["mycocosm_portal_id"] = org["mycocosm_portal_id"]
    elif str(org.get("kingdom") or "").lower() == "mycocosm" and org.get("portal_detail_id"):
        entry["mycocosm_portal_id"] = org["portal_detail_id"]
    return {"ids": {org["id"]: entry}}


def request_restore(client, org, fileinfo, wait, cache, poll=30):
    """Ask for a PURGED (tape-archived) file and wait for it to come back.

    Observed shapes: POST /request_archived_files/ answers
    {"request_id": int, "updated_count": n, "restored_count": n,
    "request_status_url": ...}; GET .../requests/<id> answers
    {"status": "ready"|"expired"|..., "expiration_date": ..., "file_ids": [...]}
    with lowercase status values.  A restore can take up to 24 h, so the
    request id is remembered in the cache: a later run polls the same request
    instead of placing a new one.
    """
    fid = fileinfo["_id"]
    pending = cache.setdefault("restores", {})
    rid = pending.get(fid)
    if rid:
        log("      restore request %s was placed by an earlier run; polling it" % rid)
    else:
        body, _ = client.post_json(RESTORE, ids_payload(org, fileinfo))
        try:
            info = json.loads(body.decode("utf-8", "replace"))
        except ValueError:
            raise JGIError("restore request returned non-JSON: %r" % body[:120])
        rid = info.get("request_id")
        if rid is None:
            raise JGIError("restore request returned no request_id: %s" % str(info)[:200])
        pending[fid] = rid
        log("      restore requested: request %s (restored_count=%s, updated_count=%s); "
            "waiting up to %ds" % (rid, info.get("restored_count"),
                                    info.get("updated_count"), wait))
    deadline = time.time() + wait
    while True:
        try:
            st = client.get_json(RESTORE_STATUS.format(rid=rid))
            status = str(st.get("status") or "").lower()
        except JGIError as e:
            status = "(status check failed: %s)" % e
        log("      restore request %s: %s" % (rid, status))
        if status == "ready":
            pending.pop(fid, None)
            return
        if status in ("expired", "failed", "error", "cancelled"):
            pending.pop(fid, None)
            raise JGIError("restore request %s ended as %s" % (rid, status))
        remaining = deadline - time.time()
        if remaining <= 0:
            raise JGIError(
                "restore request %s is still %s after %ds; restores can take up to "
                "24 h; rerun later and it will be polled again" % (rid, status, wait))
        time.sleep(min(poll, remaining))


def extract_member(blob, ctype, want_name):
    """Unwrap whatever the download endpoint handed back into file bytes."""
    if "zip" in (ctype or "").lower() or blob[:2] == b"PK":
        with zipfile.ZipFile(io.BytesIO(blob)) as z:
            names = [n for n in z.namelist() if n.endswith(want_name)]
            if not names:
                names = [n for n in z.namelist()
                         if not n.lower().endswith(".csv") and not n.endswith("/")]
            if not names:
                raise JGIError("download zip held no data file")
            return z.read(names[0])
    return blob


def fetch_file(client, org, fileinfo, cache_dir, wait_restore, cache, path=None):
    """Return the bytes of one proteome, using the on-disk cache when possible.

    The file lands at `path` when given (the two-step fetcher's store), else
    under cache_dir keyed by file id.
    """
    name = fileinfo["file_name"]
    if path is None:
        path = os.path.join(cache_dir, "%s__%s" % (fileinfo["_id"], safe_name(name)))
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    if os.path.exists(path) and os.path.getsize(path) > 0:
        log("      cached %s" % name)
        with open(path, "rb") as fh:
            return fh.read()

    if str(fileinfo.get("file_status") or "").upper() == "PURGED":
        if not wait_restore:
            raise JGIError("file is on tape (PURGED); rerun with --wait-restore")
        request_restore(client, org, fileinfo, wait_restore, cache)

    ensure_space(os.path.dirname(path) or ".", fileinfo.get("file_size"))
    log("      downloading %s (%s bytes)" % (name, fileinfo.get("file_size")))
    t0 = time.time()
    try:
        blob, ctype = client.post_json(DOWNLOAD_POST, ids_payload(org, fileinfo))
        data = extract_member(blob, ctype, name)
    except JGIError as e:
        log("      POST download failed (%s); trying direct GET" % e)
        data = client.get_bytes(DOWNLOAD_GET.format(jamo_id=fileinfo["_id"]))

    if not data:
        raise JGIError("empty download for %s" % name)
    expected = fileinfo.get("file_size")
    if expected and len(data) != expected:
        log("      note: got %d bytes, index says %s" % (len(data), expected))
    log("      %d bytes in %.0fs" % (len(data), time.time() - t0))
    tmp = path + ".part"
    with open(tmp, "wb") as fh:
        fh.write(data)
    os.replace(tmp, path)
    return data


# --------------------------------------------------------------------------
# FASTA
# --------------------------------------------------------------------------

def iter_fasta(data):
    if data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    text = data.decode("utf-8", "replace")
    header, chunks = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                yield header, "\n".join(chunks)
            header, chunks = line[1:].strip(), []
        elif header is not None:
            chunks.append(line.strip())
    if header is not None:
        yield header, "\n".join(chunks)


def header_keys(header):
    """Identifiers a header can be matched on.

    Covers the styles seen live (Phytozome "413384|PACid:15413900", Mycocosm
    "jgi|Acema1|209813|CE209812_277" and IMG "Ga0137305_10011") without
    assuming any of them.
    """
    keys = set()
    first = header.split()[0] if header.split() else header
    for token in (header, first):
        for part in token.split("|"):
            part = part.strip()
            if part:
                keys.add(part)
    keys.add(first)
    return keys


def index_proteome(data, wanted):
    """Pull just the wanted accessions out of a proteome."""
    found = {}
    remaining = set(wanted)
    for header, seq in iter_fasta(data):
        if not remaining:
            break
        for key in header_keys(header) & remaining:
            found[key] = (header, seq)
            remaining.discard(key)
    return found


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def wrap(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def save_cache(cache_path, cache):
    tmp = cache_path + ".part"
    with open(tmp, "w") as fh:
        json.dump(cache, fh, indent=1)
    os.replace(tmp, cache_path)


def process(args):
    client = Client(load_token(args.token_file), retries=args.retries,
                    require=not args.resolve_only)
    client.warn_if_expiring()
    index = load_index(args.cache_dir)
    rows, crlf = read_rows(args.input)
    jgi_rows = [r for r in rows if r.is_jgi]
    log("%d rows, %d marked jgi" % (len(rows), len(jgi_rows)))
    if not jgi_rows:
        log("nothing to do")

    by_org = {}
    for r in jgi_rows:
        by_org.setdefault(r.organism, []).append(r)
    log("%d distinct organisms" % len(by_org))

    os.makedirs(args.cache_dir, exist_ok=True)
    cache_path = os.path.join(args.cache_dir, "resolve-cache.json")
    cache = {}
    if os.path.exists(cache_path):
        try:
            with open(cache_path) as fh:
                cache = json.load(fh)
        except ValueError:
            cache = {}

    errors, out_records = [], []
    t_start = time.time()

    for i, (organism, group) in enumerate(sorted(by_org.items()), 1):
        log("")
        log("[%d/%d] %s  (%d accession%s)" % (i, len(by_org), organism, len(group),
                                             "" if len(group) == 1 else "s"))
        t0 = time.time()
        try:
            org, how = resolve_organism(client, organism, group[0].domain, cache, args, index)
        except JGIError as e:
            org, how = None, None
            log("    resolve failed: %s" % e)
        if not org:
            log("    UNRESOLVED: no JGI genome whose name matches exactly (%.0fs)"
                % (time.time() - t0))
            for r in group:
                r.result = "failure"
                errors.append((r, "organism not resolved"))
            save_cache(cache_path, cache)
            continue

        log("    resolved via %s -> %s  [%s, %.0fs]"
            % (how, org.get("portal_detail_id") or org.get("id"), org.get("kingdom"),
               time.time() - t0))
        candidates = protein_files(org)
        if not candidates:
            log("    no protein FASTA exposed for this genome")
            for r in group:
                r.result = "failure"
                errors.append((r, "no protein FASTA available"))
            save_cache(cache_path, cache)
            continue

        log("    protein FASTAs, best gene-model set first:")
        for f in candidates:
            log("      %10s  %s  [%s]" % (f.get("file_size"), f["file_name"], f.get("file_status")))

        if args.resolve_only:
            for r in group:
                r.result = "(resolve-only)"
            save_cache(cache_path, cache)
            continue

        pending = {r.accession: r for r in group}
        for f in candidates:
            if not pending:
                break
            try:
                data = fetch_file(client, org, f, args.cache_dir, args.wait_restore, cache)
            except (AuthError, StoreFullError) as e:
                save_cache(cache_path, cache)
                log("")
                log("STOPPING: %s" % e)
                log("Nothing further can succeed. What was fetched is kept in %s; rerun to "
                    "continue from there." % args.cache_dir)
                return 3
            except JGIError as e:
                log("      skipping %s: %s" % (f["file_name"], e))
                continue
            finally:
                save_cache(cache_path, cache)  # restore request ids must survive
            try:
                found = index_proteome(data, set(pending))
            except Exception as e:  # a corrupt cached file should not be fatal
                log("      could not parse %s: %s" % (f["file_name"], e))
                continue
            if found:
                log("      matched %d/%d in %s" % (len(found), len(pending), f["file_name"]))
            for acc, (header, seq) in found.items():
                row = pending.pop(acc)
                row.result = f["file_name"]
                out_records.append((row, header, seq))
            if pending:
                log("      still missing: %s" % ", ".join(sorted(pending)))

        for acc, row in pending.items():
            row.result = "failure"
            errors.append((row, "accession not found in any protein FASTA"))

    save_cache(cache_path, cache)

    if not args.resolve_only:
        write_outputs(args, rows, out_records, errors, crlf)

    ok = sum(1 for r in jgi_rows if r.result and r.result != "failure")
    log("")
    log("done: %d/%d jgi rows resolved, %d failed, %d API calls, %.0fs"
        % (ok, len(jgi_rows), len(errors), client.calls, time.time() - t_start))
    return 0 if not errors else 1


def write_outputs(args, rows, out_records, errors, crlf):
    eol = "\r\n" if crlf else "\n"

    with open(args.out_fasta, "w") as fh:
        for row, header, seq in out_records:
            # Column 1 appended to the header, as requested.
            fh.write(">%s %s\n%s\n" % (header, row.label, wrap(seq)))
    log("wrote %s (%d sequences)" % (args.out_fasta, len(out_records)))

    with open(args.out_tsv, "w", newline="") as fh:
        for row in rows:
            fields = list(row.fields)
            while fields and not fields[-1].strip():
                fields.pop()
            fields.append(row.result if row.is_jgi else "")
            fh.write("\t".join(fields) + eol)
    log("wrote %s" % args.out_tsv)

    if errors:
        with open(args.out_errors, "w", newline="") as fh:
            fh.write("\t".join(["line", "label", "organism", "accession", "reason"]) + eol)
            for row, reason in errors:
                fh.write("\t".join([str(row.lineno), row.label, row.organism,
                                    row.accession, reason]) + eol)
        log("wrote %s (%d skipped rows)" % (args.out_errors, len(errors)))


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input", nargs="?", help="the accession TSV (not needed with --check)")
    p.add_argument("--resolve-only", action="store_true",
                   help="resolve names and list candidate files, download nothing")
    p.add_argument("--deep-index", action="store_true",
                   help="if a name will not resolve, page the Mycocosm/Phycocosm index (slow)")
    p.add_argument("--species-fallback", action="store_true",
                   help="if no genome has exactly this name, take the same species' "
                        "best-annotated genome from the index (logged; its accessions differ)")
    p.add_argument("--max-probes", type=int, default=12, metavar="N",
                   help="short-code guesses to try per unresolved name (0 = all; default 12)")
    p.add_argument("--retries", type=int, default=4, metavar="N",
                   help="retries per request on transient failures, backoff 2/4/8/16 s")
    p.add_argument("--token-file", metavar="PATH",
                   help="file holding the JGI session token (default: jgi_token.txt next to "
                        "the scripts or in the current directory, else $JGI_TOKEN, else ~/.jgi_token)")
    p.add_argument("--check", action="store_true",
                   help="print what a run would use (python, library, token, index) and test "
                        "one authenticated download, then exit")
    p.add_argument("--cache-dir", default="jgi_cache")
    p.add_argument("--out-fasta", default="jgi_proteins.faa")
    p.add_argument("--out-tsv", default=None)
    p.add_argument("--out-errors", default="jgi_proteins.errors.tsv")
    p.add_argument("--wait-restore", type=int, default=0, metavar="SECONDS",
                   help="request tape-archived (PURGED) files and wait this long for them "
                        "(0 = skip them); the request is remembered, so a later run resumes it")
    args = p.parse_args()
    if args.check:
        return self_check(args.token_file, args.cache_dir, args.cache_dir)
    if not args.input:
        p.error("the input TSV is required (or use --check)")
    if args.out_tsv is None:
        stem = os.path.splitext(os.path.basename(args.input))[0]
        args.out_tsv = stem + ".annotated.tsv"
    try:
        return process(args)
    except JGIError as e:
        log("error: %s" % e)
        return 2


if __name__ == "__main__":
    sys.exit(main())
