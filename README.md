# jgi-proteomes

Fetch protein sequences from the [JGI Data Portal](https://data.jgi.doe.gov)
for a list of genomes and accessions. JGI has no per-protein endpoint, so the
scripts download each genome's proteome and extract the sequences locally.
Covers Mycocosm, Phycocosm, Phytozome and IMG.

Python 3.7+, standard library only.

## Quick start

Put a JGI session token (data.jgi.doe.gov → avatar → "Copy My Session Token")
in `jgi_token.txt` next to the scripts, then:

```sh
python3 jgi_fetch_proteomes.py --check                  # Python, token, one test download
python3 jgi_fetch_proteins.py test.tsv --resolve-only   # name matching only
python3 jgi_fetch_proteins.py test.tsv                  # compare with test.annotated.tsv
```

Input is a TSV of label, domain, JGI genome name, accession and source; rows
tagged `jgi` are fetched. Output is a FASTA, an annotated copy of the input and
an error list.

## Scripts

| script | |
|---|---|
| `jgi_fetch_proteins.py` | everything in one step; also the library the others import, so keep them together |
| `jgi_fetch_proteomes.py` | step 1: download proteomes into a directory |
| `jgi_mine_proteins.py` | step 2: extract the sequences offline |
| `jgi_survey.py` | report which genomes exist for a species list |
| `release_check.sh` | offline checks across Python versions |

## Documentation

- [USAGE.md](USAGE.md): token, input and output, the two-step workflow, options
- [NOTES-jgi-api.md](NOTES-jgi-api.md): how the JGI API behaves

## Data use

Downloaded data is governed by JGI's
[data policy](https://jgi.doe.gov/data-policy-support/data-policy) and
[publication policy](https://jgi.doe.gov/Data-Policy-Support/Publication-Policy).
Some genomes are unpublished and restricted; cite the projects you use.
`data/index-mycocosm.json` is a 2026-09-18 snapshot of JGI's public genome
metadata, no sequences.

## Acknowledgements

Thanks to [Peter Ulvskov](https://orcid.org/0000-0003-3776-818X)
(Section for Plant Glycobiology, Department of Plant and Environmental
Sciences, University of Copenhagen),
whose CAZy work prompted these scripts and who tested them on his data.

## License

MIT. Not affiliated with the Joint Genome Institute.
