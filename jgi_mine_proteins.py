#!/usr/bin/env python3
"""Step 2 of 2: pull protein sequences out of a local proteome store.  Offline.

    python3 jgi_mine_proteins.py INPUT --proteomes /volume/proteomes [options]

INPUT is the accession TSV (see jgi_fetch_proteins.py: label, domain, JGI
genome display name, accession, source; only rows tagged "jgi" count).  The
store is what jgi_fetch_proteomes.py wrote: DIR/manifest.tsv plus the files.

For each organism the manifest's genomes are matched by exact display name
(falling back to a species-level prefix match when the input name carries no
strain or version), and their downloaded protein FASTAs are mined in the fetcher's rank order, so
the best-models / primary-transcript file answers first and the all-models and
secondary-allele files are only consulted for accessions still missing.

Outputs are the same as the one-step script (jgi_proteins.faa with column 1
appended to each header, <input>.annotated.tsv with the source file per row or
"failure", jgi_proteins.errors.tsv) plus missing.tsv: for every accession
not found in the files on hand, the organism and the next variant that has not
been downloaded yet.  Feed that back to the fetcher:

    python3 jgi_fetch_proteomes.py INPUT -o DIR --only missing.tsv
    python3 jgi_mine_proteins.py INPUT --proteomes DIR
"""

import argparse
import csv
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


def log(msg):
    jfp.log(msg)


def load_manifest(path):
    """({JGI genome name: [rows, best-ranked first]}, {input name: [genome names]})

    The fetcher records the input string that led to each genome, so a row
    whose name the fetcher only matched loosely (or by species fallback) still
    finds its files here.
    """
    by_org, by_input = {}, {}
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            by_org.setdefault(row["organism"], []).append(row)
            key = jfp.norm(row.get("input_name") or "")
            if key and row["organism"] not in by_input.setdefault(key, []):
                by_input[key].append(row["organism"])
    for rows in by_org.values():
        rows.sort(key=lambda r: int(r["rank"] or 0))
    return by_org, by_input


def genomes_for(name, by_org, by_input):
    """Manifest genomes for an input organism name.

    By the input name the fetcher recorded, then JGI's name exactly, then
    ignoring whitespace, then by species prefix.
    """
    key = jfp.norm(name)
    if key in by_input:
        return by_input[key], "input"
    exact = [o for o in by_org if jfp.norm(o) == key]
    if exact:
        return exact, "exact"
    lkey = jfp.loose(name)
    lo = [o for o in by_org if jfp.loose(o) == lkey]
    if lo:
        return lo, "loose"
    prefix = [o for o in by_org if jfp.norm(o).startswith(key + " ")]
    return prefix, "prefix"


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("input")
    p.add_argument("--proteomes", required=True, metavar="DIR",
                   help="store written by jgi_fetch_proteomes.py")
    p.add_argument("--out-fasta", default="jgi_proteins.faa")
    p.add_argument("--out-tsv", default=None)
    p.add_argument("--out-errors", default="jgi_proteins.errors.tsv")
    p.add_argument("--out-missing", default="missing.tsv")
    args = p.parse_args()
    if args.out_tsv is None:
        stem = os.path.splitext(os.path.basename(args.input))[0]
        args.out_tsv = stem + ".annotated.tsv"

    manifest_path = os.path.join(args.proteomes, "manifest.tsv")
    if not os.path.exists(manifest_path):
        log("error: no manifest at %s; run jgi_fetch_proteomes.py first" % manifest_path)
        return 2
    by_org, by_input = load_manifest(manifest_path)
    log("store: %d genomes in manifest" % len(by_org))

    rows, crlf = jfp.read_rows(args.input)
    jgi_rows = [r for r in rows if r.is_jgi]
    log("%d rows, %d marked jgi" % (len(rows), len(jgi_rows)))
    groups = {}
    for r in jgi_rows:
        groups.setdefault(r.organism, []).append(r)

    errors, out_records, missing = [], [], []
    t0 = time.time()
    for i, (organism, group) in enumerate(sorted(groups.items()), 1):
        log("")
        log("[%d/%d] %s  (%d accession%s)" % (i, len(groups), organism, len(group),
                                             "" if len(group) == 1 else "s"))
        genomes, how = genomes_for(organism, by_org, by_input)
        if not genomes:
            log("    not in the store (fetch it first)")
            for r in group:
                r.result = "failure"
                errors.append((r, "organism not in proteome store"))
            missing.append((organism, "", "organism not in store"))
            continue
        if how != "input" and (how != "exact" or len(genomes) > 1):
            log("    matched by %s: %s" % (how, ", ".join(genomes)))
        elif how == "input" and jfp.norm(genomes[0]) != jfp.norm(organism):
            log("    store genome: %s" % ", ".join(genomes))

        pending = {r.accession: r for r in group}
        next_variant = None
        for gname in genomes:
            for row in by_org[gname]:
                if not pending:
                    break
                path = os.path.join(args.proteomes, row["path"])
                if row["state"] != "downloaded" or not os.path.exists(path):
                    if next_variant is None:
                        next_variant = (gname, row["file_name"], row["state"])
                    continue
                with open(path, "rb") as fh:
                    data = fh.read()
                try:
                    found = jfp.index_proteome(data, set(pending))
                except Exception as e:
                    log("      could not parse %s: %s" % (row["file_name"], e))
                    continue
                if found:
                    log("      matched %d/%d in %s" % (len(found), len(pending), row["file_name"]))
                for acc, (header, seq) in found.items():
                    r = pending.pop(acc)
                    r.result = row["file_name"]
                    out_records.append((r, header, seq))
        if pending:
            log("      still missing: %s" % ", ".join(sorted(pending)))
            if next_variant:
                gname, fname, state = next_variant
                log("      next variant not on hand: %s [%s]" % (fname, state))
                missing.append((gname, fname, "%d accession(s) not in fetched variants" % len(pending)))
                reason = "not in fetched variants; next: %s" % fname
            else:
                reason = "accession not found in any protein FASTA"
            for acc, r in pending.items():
                r.result = "failure"
                errors.append((r, reason))

    class Out:  # what write_outputs expects
        pass
    o = Out()
    o.out_fasta, o.out_tsv, o.out_errors = args.out_fasta, args.out_tsv, args.out_errors
    jfp.write_outputs(o, rows, out_records, errors, crlf)

    if missing:
        with open(args.out_missing, "w", newline="") as fh:
            fh.write("organism\tfile_name\treason\n")
            for org, fname, reason in missing:
                fh.write("%s\t%s\t%s\n" % (org, fname, reason))
        log("wrote %s (%d entries); pass it to jgi_fetch_proteomes.py --only"
            % (args.out_missing, len(missing)))

    ok = sum(1 for r in jgi_rows if r.result and r.result != "failure")
    log("")
    log("done: %d/%d jgi rows resolved, %d failed, %.1fs" % (ok, len(jgi_rows), len(errors),
                                                            time.time() - t0))
    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())
