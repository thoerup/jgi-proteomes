#!/usr/bin/env python3
"""Survey which species of a list have an annotated genome at JGI, and how big
the proteomes are.

Input: a TSV with a header and columns Species, Group, Subgroup, for
example a species list reduced from a CAZy download.  Names are bare
binomials, so this matches at species level: a JGI record counts when its
display name starts with the species name ("Acephala macrosclerotiorum" matches
"Acephala macrosclerotiorum EW76-UTF0540 v1.0").  The accession-level script
still requires the full display name.

Step 1 pages the whole Mycocosm index (groups phycocosm and fungi, ~84 pages,
about an hour) once and stores it in <cache>/index-mycocosm.json; reruns resume
from the pages already fetched.  Plants are looked up on Phytozome by query.
Step 2 is offline: match, then write <out>.tsv with one row per species and
JGI genome, and print totals (genomes found, smallest-file bytes, on tape).

    python3 jgi_survey.py species.tsv --out survey
"""

import argparse
import json
import os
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

GROUPS = [("mycocosm", "phycocosm"), ("mycocosm", "fungi")]


def log(msg):
    jfp.log(msg)


def load(path):
    if os.path.exists(path):
        with open(path) as fh:
            return json.load(fh)
    return {"pages": {}, "organisms": {}}


def save(path, data):
    tmp = path + ".part"
    with open(tmp, "w") as fh:
        json.dump(data, fh)
    os.replace(tmp, path)


def slim(org):
    files = [{"_id": f.get("_id"), "file_name": f.get("file_name"),
              "file_size": f.get("file_size"), "file_status": f.get("file_status")}
             for f in jfp.protein_files(org)]
    return {"id": org.get("id"), "name": org.get("name"), "kingdom": org.get("kingdom"),
            "code": org.get("portal_detail_id"),
            "top_hit": (org.get("top_hit") or {}).get("_id"), "files": files}


def sweep(client, index_path):
    index = load(index_path)
    for portal, group in GROUPS:
        page = 1
        while True:
            key = "%s/%s/%d" % (portal, group, page)
            if key in index["pages"]:
                nxt = index["pages"][key]
                if not nxt:
                    break
                page = nxt
                continue
            params = {"group": group, "x": jfp.PAGE, "api_version": 2, "p": page,
                      "ff[file_name_pattern]": r".*protein.*"}
            t0 = time.time()
            try:
                data = client.get_json(jfp.PORTAL_LIST.format(portal=portal), params)
            except jfp.JGIError as e:
                log("page %s failed: %s" % (key, e))
                raise
            orgs = data.get("organisms") or []
            for org in orgs:
                if org.get("id"):
                    index["organisms"][org["id"]] = slim(org)
            nxt = data.get("next_page")
            nxt = nxt if isinstance(nxt, int) and nxt else 0
            index["pages"][key] = nxt
            save(index_path, index)
            log("%s: %d organisms (%s-%s of %s), %.0fs, %d indexed so far"
                % (key, len(orgs), data.get("start"), data.get("end"), data.get("total"),
                   time.time() - t0, len(index["organisms"])))
            if not orgs or not nxt:
                break
            page = nxt
    return index


def read_species(path):
    with open(path, "rb") as fh:
        text = jfp.decode_text(fh.read(), path)
    rows = []
    for i, line in enumerate(text.splitlines()):
        if not line.strip():
            continue
        f = [x.strip() for x in line.split("\t")]
        if i == 0 and f[0].lower() == "species":
            continue
        while len(f) < 3:
            f.append("")
        rows.append((f[0], f[1], f[2]))
    return rows


def match_species(species, index):
    key = jfp.norm(species)
    hits = []
    for org in index["organisms"].values():
        n = jfp.norm(org.get("name"))
        if n == key or n.startswith(key + " "):
            hits.append(org)
    return hits


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("species_tsv")
    p.add_argument("--cache-dir", default="jgi_cache")
    p.add_argument("--out", default="survey", help="output stem (writes <out>.tsv)")
    p.add_argument("--offline", action="store_true", help="match against the stored index only")
    p.add_argument("--token-file", metavar="PATH", help="file holding the JGI session token")
    args = p.parse_args()

    os.makedirs(args.cache_dir, exist_ok=True)
    index_path = os.path.join(args.cache_dir, "index-mycocosm.json")
    client = None
    if not args.offline:
        client = jfp.Client(jfp.load_token(args.token_file))
        client.warn_if_expiring()
        index = sweep(client, index_path)
    else:
        index = load(index_path)
    log("index: %d organisms" % len(index["organisms"]))

    rows = read_species(args.species_tsv)
    out_path = args.out + ".tsv"
    n_species = n_hit = n_genomes = n_tape = 0
    bytes_smallest = bytes_all = 0
    with open(out_path, "w") as fh:
        fh.write("\t".join(["species", "group", "subgroup", "jgi_name", "code", "jgi_id",
                            "n_protein_files", "first_file", "first_bytes",
                            "first_status", "all_protein_bytes"]) + "\n")
        for species, group, sub in rows:
            n_species += 1
            hits = match_species(species, index)
            if not hits and jfp.norm(group) == "plant" and client:
                try:
                    data = client.get_json(jfp.PORTAL_LIST.format(portal="phytozome"),
                                           {"q": species, "x": jfp.PAGE, "api_version": 2})
                    hits = [slim(o) for o in data.get("organisms") or []
                            if jfp.norm(o.get("name")).startswith(jfp.norm(species))
                            and jfp.protein_files(o)]
                except jfp.JGIError as e:
                    log("phytozome query failed for %s: %s" % (species, e))
            if not hits:
                fh.write("\t".join([species, group, sub, "", "", "", "0", "", "", "", ""]) + "\n")
                continue
            n_hit += 1
            for org in hits:
                files = sorted(org["files"], key=lambda f: (
                    jfp.kind_rank(f.get("file_name") or ""), f.get("file_size") or 0))
                if not files:
                    fh.write("\t".join([species, group, sub, org["name"], org["code"] or "",
                                        org["id"], "0", "", "", "", ""]) + "\n")
                    continue
                n_genomes += 1
                small = files[0]
                total = sum(f.get("file_size") or 0 for f in files)
                bytes_smallest += small.get("file_size") or 0
                bytes_all += total
                if (small.get("file_status") or "").upper() == "PURGED":
                    n_tape += 1
                fh.write("\t".join([species, group, sub, org["name"], org["code"] or "",
                                    org["id"], str(len(files)), small["file_name"],
                                    str(small.get("file_size")), str(small.get("file_status")),
                                    str(total)]) + "\n")
    log("wrote %s" % out_path)
    log("species: %d, with a JGI genome: %d, genomes with a proteome: %d, "
        "first-choice files on tape: %d" % (n_species, n_hit, n_genomes, n_tape))
    log("first-choice protein file per genome: %.1f GB total; all protein FASTAs: %.1f GB"
        % (bytes_smallest / 1e9, bytes_all / 1e9))


if __name__ == "__main__":
    sys.exit(main())
