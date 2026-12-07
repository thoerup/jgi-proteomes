#!/usr/bin/env python3
"""Step 1 of 2: download JGI proteomes into a local store.

    python3 jgi_fetch_proteomes.py INPUT -o /volume/proteomes [options]

INPUT is either the accession TSV used by the one-step script (column 3 is
the JGI genome display name, only rows tagged "jgi" count) or, with
--species, a species list such as species.tsv (header row;
column 1 a bare binomial, column 2 Fungus/Alga/Plant, used only to order the
portals).  A species matches every JGI genome whose display name starts with
it, so one species can yield several genomes (strains, versions); all are
fetched.

For each genome the protein FASTAs are ranked best gene-model set first: the
filtered "best models" / primary-transcript / primary-alleles set, then the
all-models file, secondary alleles last, smaller before larger within a kind --
and the first --variants N of them are downloaded (default 1).  Every
variant, downloaded or not, is listed in DIR/manifest.tsv so step 2
(jgi_mine_proteins.py) knows what else exists; when it cannot find an
accession in what was fetched it writes a missing.tsv, and

    python3 jgi_fetch_proteomes.py INPUT -o DIR --only missing.tsv

fetches exactly the next variants it asks for.  Files already in the store are
never fetched again.  Tape-archived files are skipped unless --wait-restore is
given (see jgi_fetch_proteins.py --help).

Store layout: DIR/<portal code or JGI id>/<file name>, plus DIR/manifest.tsv.
"""

import argparse
import csv
import json
import os
import re
import sys
import time


# The one-step script doubles as the library.  It is loaded from the file next
# to this script by path: a plain "import jgi_fetch_proteins" can silently pick
# up a *folder* of that name instead (macOS unpacks jgi_fetch_proteins.zip into
# one), which imports as an empty namespace package and then fails with
# "module 'jgi_fetch_proteins' has no attribute 'Client'".
import importlib.util as _ilu
_here = os.path.dirname(os.path.abspath(__file__))
_lib = os.path.join(_here, "jgi_fetch_proteins.py")
if not os.path.exists(_lib):
    sys.exit("error: jgi_fetch_proteins.py must sit in the same folder as this script "
             "(looked in %s)" % _here)
_spec = _ilu.spec_from_file_location("jgi_fetch_proteins", _lib)
jfp = _ilu.module_from_spec(_spec)
sys.modules["jgi_fetch_proteins"] = jfp
_spec.loader.exec_module(jfp)

MANIFEST_COLUMNS = ["organism", "jgi_id", "code", "kingdom", "rank", "file_name",
                    "file_id", "bytes", "jgi_status", "path", "state", "input_name", "group"]


def log(msg):
    jfp.log(msg)


# --------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------

def read_species_list(path):
    """(name, group) pairs from a Species/Group/Subgroup TSV with a header."""
    with open(path, "rb") as fh:
        text = jfp.decode_text(fh.read(), path)
    out, seen = [], set()
    for i, line in enumerate(text.splitlines()):
        if not line.strip():
            continue
        f = [x.strip() for x in line.split("\t")]
        if i == 0 and f[0].lower() == "species":
            continue
        if f[0] and f[0] not in seen:
            seen.add(f[0])
            out.append((f[0], f[1] if len(f) > 1 else ""))
    return out


def read_accession_list(path):
    """(display name, domain) pairs for the jgi rows of an accession TSV."""
    rows, _ = jfp.read_rows(path)
    out, seen = [], set()
    for r in rows:
        if r.is_jgi and r.organism and r.organism not in seen:
            seen.add(r.organism)
            out.append((r.organism, r.domain))
    return out


def read_only_list(path):
    """{organism: set(file_name)} from a miner missing.tsv (or organism-only list)."""
    want = {}
    with open(path, newline="") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0].lower() in ("organism", "species"):
                continue
            org = row[0].strip()
            fname = row[1].strip() if len(row) > 1 else ""
            want.setdefault(org, set())
            if fname:
                want[org].add(fname)
    return want


# --------------------------------------------------------------------------
# Manifest
# --------------------------------------------------------------------------

def load_manifest(path):
    rows = {}
    if not os.path.exists(path):
        return rows
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rows[row["file_id"]] = row
    return rows


def save_manifest(path, rows):
    tmp = path + ".part"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=MANIFEST_COLUMNS, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for row in sorted(rows.values(), key=lambda r: (r["organism"], int(r["rank"] or 0))):
            w.writerow(row)
    os.replace(tmp, path)


def safe_dir(org):
    key = org.get("portal_detail_id") or org.get("id") or "unknown"
    return re.sub(r"[^A-Za-z0-9._-]+", "_", key)


# --------------------------------------------------------------------------
# Species-level resolution
# --------------------------------------------------------------------------

def index_org(rec):
    """Turn a jgi_survey.py index record back into what ids_payload needs."""
    return {"id": rec["id"], "name": rec["name"], "kingdom": rec["kingdom"],
            "portal_detail_id": rec["code"],
            "top_hit": {"_id": rec["top_hit"]} if rec.get("top_hit") else {},
            "files": rec["files"]}


def resolve_species(client, species, group, index, args):
    """All JGI genomes whose display name starts with the species name.

    Order: the stored Mycocosm index (complete, offline, from jgi_survey.py);
    Phytozome by query for plants; then short-code probes, which stop at the
    first hit.  Returns a list of (org, how).
    """
    key = jfp.norm(species)

    def starts(name):
        n = jfp.norm(name)
        return n == key or n.startswith(key + " ")

    hits = []
    for rec in (index or {}).get("organisms", {}).values():
        if starts(rec.get("name")) and rec.get("files"):
            hits.append((index_org(rec), "index:%s" % rec.get("code")))
    if hits or args.index_only:
        return hits

    order = ["phytozome", "mycocosm"] if jfp.norm(group) == "plant" else ["mycocosm", "phytozome"]
    for portal in order:
        if portal == "phytozome":
            try:
                data = client.get_json(jfp.PORTAL_LIST.format(portal="phytozome"),
                                       {"q": species, "x": jfp.PAGE, "api_version": 2})
            except jfp.JGIError as e:
                log("    phytozome query failed: %s" % e)
                continue
            for org in data.get("organisms") or []:
                if starts(org.get("name")) and jfp.protein_files(org):
                    hits.append((org, "phytozome:q"))
        else:
            codes = jfp.candidate_codes(species)
            if args.max_probes:
                codes = codes[:args.max_probes]
            for code in codes:
                try:
                    data = client.get_json(jfp.PORTAL_LIST.format(portal="mycocosm"),
                                           {"organism": code, "api_version": 2})
                except jfp.JGIError:
                    continue
                for org in data.get("organisms") or []:
                    if starts(org.get("name")) and jfp.protein_files(org):
                        hits.append((org, "mycocosm:%s" % code))
                if hits:
                    break
        if hits:
            break
    return hits


def resolve_display_name(client, name, domain, cache, args, index_list):
    org, how = jfp.resolve_organism(client, name, domain, cache, args, index_list)
    return [(org, how)] if org else []


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input", nargs="?", help="the accession TSV or species list (not needed with --check)")
    p.add_argument("-o", "--store", metavar="DIR",
                   help="proteome store; needs room for every genome's first-choice file "
                        "(jgi_survey.py totals it up front)")
    p.add_argument("--species", action="store_true",
                   help="INPUT is a species list (Species/Group/Subgroup with header), "
                        "matched at species level; default is the accession TSV")
    p.add_argument("--index-only", action="store_true",
                   help="with --species: resolve from the stored index only, never probe "
                        "(names the index lacks are reported unresolved at once)")
    p.add_argument("--variants", type=int, default=1, metavar="N",
                   help="download the N best-ranked protein FASTAs per genome (default 1)")
    p.add_argument("--all-variants", action="store_true",
                   help="download every protein FASTA per genome")
    p.add_argument("--only", metavar="MISSING.tsv",
                   help="fetch only the organisms/files listed (from jgi_mine_proteins.py)")
    p.add_argument("--resolve-only", action="store_true",
                   help="resolve and write the manifest, download nothing")
    p.add_argument("--deep-index", action="store_true",
                   help="page the Mycocosm index for display names that will not resolve")
    p.add_argument("--species-fallback", action="store_true",
                   help="accession input: if no genome has exactly this name, take the "
                        "species' best-annotated genome from the index (logged)")
    p.add_argument("--max-probes", type=int, default=12, metavar="N")
    p.add_argument("--retries", type=int, default=4, metavar="N")
    p.add_argument("--token-file", metavar="PATH",
                   help="file holding the JGI session token (default: jgi_token.txt next to "
                        "the scripts or in the current directory, else $JGI_TOKEN, else ~/.jgi_token)")
    p.add_argument("--check", action="store_true",
                   help="print what a run would use (python, library, token, index) and test "
                        "one authenticated download, then exit")
    p.add_argument("--wait-restore", type=int, default=0, metavar="SECONDS")
    p.add_argument("--cache-dir", default="jgi_cache",
                   help="where resolve-cache.json and index-mycocosm.json live "
                        "(copy data/index-mycocosm.json there to skip the sweep)")
    args = p.parse_args()
    if args.check:
        return jfp.self_check(args.token_file, args.cache_dir, args.store)
    if not args.input or not args.store:
        p.error("INPUT and -o DIR are required (or use --check)")

    client = jfp.Client(jfp.load_token(args.token_file), retries=args.retries,
                        require=not args.resolve_only)
    client.warn_if_expiring()
    os.makedirs(args.store, exist_ok=True)
    os.makedirs(args.cache_dir, exist_ok=True)

    cache_path = os.path.join(args.cache_dir, "resolve-cache.json")
    cache = {}
    if os.path.exists(cache_path):
        with open(cache_path) as fh:
            cache = json.load(fh)
    index = None
    index_path = os.path.join(args.cache_dir, "index-mycocosm.json")
    if args.species and os.path.exists(index_path):
        with open(index_path) as fh:
            index = json.load(fh)
        log("using stored Mycocosm index: %d genomes" % len(index.get("organisms", {})))
    elif args.species:
        log("no %s; species will be resolved by probing (run jgi_survey.py first "
            "to make this complete and fast)" % index_path)

    index_list = jfp.load_index(args.cache_dir) if not args.species else None
    manifest_path = os.path.join(args.store, "manifest.tsv")
    manifest = load_manifest(manifest_path)
    only = read_only_list(args.only) if args.only else None

    inputs = read_species_list(args.input) if args.species else read_accession_list(args.input)
    if only is not None:
        inputs = [(n, g) for n, g in inputs if n in only] or [(n, "") for n in only]
    log("%d %s to fetch" % (len(inputs), "species" if args.species else "organisms"))

    t_start = time.time()
    n_unresolved = n_genomes = n_downloaded = n_tape = n_failed = 0
    bytes_downloaded = 0

    for i, (name, group) in enumerate(inputs, 1):
        log("")
        log("[%d/%d] %s" % (i, len(inputs), name))
        try:
            if args.species:
                hits = resolve_species(client, name, group, index, args)
            else:
                hits = resolve_display_name(client, name, group, cache, args, index_list)
        except jfp.JGIError as e:
            log("    resolve failed: %s" % e)
            hits = []
        jfp.save_cache(cache_path, cache)
        if not hits:
            n_unresolved += 1
            log("    UNRESOLVED")
            continue

        for org, how in hits:
            n_genomes += 1
            files = jfp.protein_files(org)
            log("    %s -> %s  (%d protein FASTA%s, via %s)"
                % (org.get("name"), org.get("portal_detail_id") or org.get("id"),
                   len(files), "" if len(files) == 1 else "s", how))
            wanted = set()
            if only is not None and only.get(name):
                wanted = only[name]
            for rank, f in enumerate(files, 1):
                path = os.path.join(args.store, safe_dir(org), jfp.safe_name(f["file_name"]))
                row = manifest.get(f["_id"]) or {}
                row.update({
                    "organism": org.get("name") or "", "jgi_id": org.get("id") or "",
                    "code": org.get("portal_detail_id") or "", "kingdom": org.get("kingdom") or "",
                    "rank": str(rank), "file_name": f["file_name"], "file_id": f["_id"],
                    "bytes": str(f.get("file_size") or ""), "jgi_status": f.get("file_status") or "",
                    "path": os.path.relpath(path, args.store), "input_name": name,
                    "group": group})
                row.setdefault("state", "not-requested")
                manifest[f["_id"]] = row

                have = os.path.exists(path) and os.path.getsize(path) > 0
                if have:
                    row["state"] = "downloaded"
                if wanted:
                    want = f["file_name"] in wanted
                else:
                    want = args.all_variants or rank <= args.variants
                if not want or have or args.resolve_only:
                    if want and not have:
                        log("      %10s  %s  [%s]  (resolve-only)"
                            % (f.get("file_size"), f["file_name"], f.get("file_status")))
                    continue
                try:
                    jfp.fetch_file(client, org, f, args.cache_dir, args.wait_restore, cache,
                                   path=path)
                    row["state"] = "downloaded"
                    n_downloaded += 1
                    bytes_downloaded += os.path.getsize(path)
                except (jfp.AuthError, jfp.StoreFullError) as e:
                    save_manifest(manifest_path, manifest)
                    jfp.save_cache(cache_path, cache)
                    log("")
                    log("STOPPING: %s" % e)
                    log("Nothing further can succeed. %d files fetched so far are kept in %s "
                        "and the manifest is up to date; rerun the same command to continue."
                        % (n_downloaded, args.store))
                    return 3
                except jfp.JGIError as e:
                    msg = str(e)
                    if "PURGED" in msg or "restore" in msg:
                        row["state"] = "on-tape"
                        n_tape += 1
                    else:
                        row["state"] = "failed: " + msg[:120]
                        n_failed += 1
                    log("      skipping %s: %s" % (f["file_name"], e))
                finally:
                    jfp.save_cache(cache_path, cache)
            save_manifest(manifest_path, manifest)

    save_manifest(manifest_path, manifest)
    log("")
    log("done: %d inputs, %d unresolved, %d genomes, %d files downloaded (%.2f GB), "
        "%d on tape, %d failed, %d API calls, %.0fs"
        % (len(inputs), n_unresolved, n_genomes, n_downloaded, bytes_downloaded / 1e9,
           n_tape, n_failed, client.calls, time.time() - t_start))
    log("manifest: %s" % manifest_path)
    return 0 if not (n_unresolved or n_failed or n_tape) else 1


if __name__ == "__main__":
    sys.exit(main())
