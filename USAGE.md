# Usage

## Token

Get one from data.jgi.doe.gov → avatar → "Copy My Session Token". It is valid
for 12 hours. The scripts look for it in this order:

1. `--token-file PATH` (or `$JGI_TOKEN_FILE`)
2. `jgi_token.txt` next to the scripts or in the current directory
3. `$JGI_TOKEN`
4. `~/.jgi_token`

The file may hold the bare token, `Bearer <token>`, or a pasted
`export JGI_TOKEN='...'` line. A file saved as RTF (TextEdit's default) is
detected and reported.

Name resolution works without a token; only downloads need one. So a run that
resolves every name and then fails every download has a token problem.
`--check` performs one authenticated download to prove the token works. A run
that outlives its token stops at the first 401 with its state saved; rerun with
a fresh token and it resumes.

## Input

Tab separated, no header:

| # | column |
|---|---|
| 1 | label, appended to the FASTA header of each sequence |
| 2 | domain (Bacteria/Eukaryota; only orders which portal is tried first) |
| 3 | JGI genome display name, e.g. `Selaginella moellendorffii v1.0` |
| 4 | protein accession, unique only within column 3 |
| 5 | source; only rows whose last non-empty field is `jgi` are processed |

CRLF line endings, trailing tabs and Windows-1252 files are handled.

## Output

- `jgi_proteins.faa`: the sequences, each header carrying its label.
- `<input>.annotated.tsv`: the input plus a column naming the file each
  sequence came from, or `failure`. Blank for non-`jgi` rows; line endings
  preserved.
- `jgi_proteins.errors.tsv`: skipped rows and the reason.

Failures are logged and never stop the run.

## One step or two

`jgi_fetch_proteins.py` does everything and caches proteomes in `jgi_cache/`.

The two-step pair separates downloading (network, large) from mining
(offline, seconds):

```sh
python3 jgi_fetch_proteomes.py input.tsv -o /volume/proteomes
python3 jgi_mine_proteins.py input.tsv --proteomes /volume/proteomes
```

Step 1 downloads the best-ranked protein file of each genome and lists every
variant in `DIR/manifest.tsv`. Step 2 writes `missing.tsv` naming the next
variant to try for accessions it could not find. Feed it back:

```sh
python3 jgi_fetch_proteomes.py input.tsv -o /volume/proteomes --only missing.tsv
python3 jgi_mine_proteins.py input.tsv --proteomes /volume/proteomes
```

Step 1 never re-downloads a file it already has, so an interrupted run is
restarted.

Other step 1 options: `--species` takes a species list (TSV with header
`Species, Group, Subgroup`) and fetches every genome whose display name starts
with the species; `--variants N` fetches the N best files per genome,
`--all-variants` all of them.

## How names are resolved

1. Look the name up in `data/index-mycocosm.json`, a snapshot of the
   Mycocosm/Phycocosm index. Most names resolve here with no API call.
2. Phytozome and IMG: a portal-scoped search by name.
3. Mycocosm and Phycocosm: probe short codes derived from the name
   (`Acephala macrosclerotiorum ... v1.0` → `Acema1`), at most `--max-probes`
   (default 12).

A match must equal the display name exactly, ignoring zero-width characters
and, as a second try, whitespace (`PhC 192` = `PhC192`). There is no fuzzy
matching.

- `--species-fallback`: if no genome has the exact name (JGI renames genomes),
  use the same species' best-annotated genome and log it. A different strain
  may not contain the accession; the annotated TSV shows the affected rows.
- `--deep-index`: page the live index for genomes with unconventional codes
  (`Tetradesmus deserticola SNI-2 v1.1` is `TetrdesSNI2_1`). Slow, cached.
- `jgi_survey.py SPECIES.tsv` refreshes the index into
  `jgi_cache/index-mycocosm.json` (about an hour, resumable) and reports per
  species which genomes exist, their first-choice proteome, whether it is on
  tape, and total size.

## Which protein file

Files are ranked by gene-model set, then by size within a set:

1. best models: Mycocosm GeneCatalog/FilteredModels, Phytozome
   primaryTranscriptOnly, primary alleles of a diploid
2. other protein files
3. all models
4. secondary alleles

Size alone is not enough: in some diploids the smallest file is the secondary
alleles. Accessions not found in the first file fall through to the next.

## Tape and retries

Files marked `PURGED` are on tape and skipped by default.
`--wait-restore SECONDS` requests them and waits; a restore can take up to
24 hours, and the request is remembered so a later run polls it rather than
placing a new one. Use a short wait to place all requests, then rerun the
next day.

Requests are retried with backoff on transient errors (`--retries`, default 4).
Before each download the scripts check there is room for the file.

## Checking a change

`./release_check.sh` runs pyflakes and vermin if installed, every Python 3 on
the machine against the offline code paths, name resolution of `test.tsv`
without a token, and a packaging round trip with token-file and encoding edge
cases. `--full` adds a live fetch and mine of `test.tsv` (needs a token).
