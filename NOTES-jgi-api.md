# JGI Data Portal API notes

Observed against the live API, September 2026.

## Authentication

Header `Authorization: Bearer <token>`. The token is a 12 h JWT from
data.jgi.doe.gov → avatar → "Copy My Session Token".

| header | download result |
|---|---|
| `Bearer <jwt>` | 200 |
| `<jwt>` | 401 |
| `Bearer Bearer <jwt>` | 401 "Token string should not contain spaces." |
| none | 401 |

Search endpoints answer unauthenticated requests with 200, so only a download
tests a token.

## Endpoints

Spec: `files.jgi.doe.gov/swagger.json`. Downloads are on a separate host,
`files-download.jgi.doe.gov`.

| call | notes |
|---|---|
| `GET /search/?q=` | searches everything; 48 s and 5 MB for a common genus. Not used |
| `GET /{portal}_file_list/?q=&x=50&api_version=2` | portal-scoped search, 1–9 s. Resolves Phytozome and IMG |
| `GET /mycocosm_file_list/?organism=CODE` | one Mycocosm or Phycocosm genome by short code; unknown code 404s in 0.5 s |
| `GET /mycocosm_file_list/?group=G&p=N` | the paged index; groups `phycocosm` (295, 6 pages), `fungi` (3,880, 78 pages); `next_page` is `false` on the last page |
| `POST /download_files/` (download host) | returns a zip; body below. `mycocosm_portal_id` required for Mycocosm |
| `GET /download_files/<_id>/` (download host) | raw file by Mongo `_id` (not `file_id`); Phytozome and IMG only, 404 for Mycocosm |
| `POST /request_archived_files/` | restore `PURGED` (tape) files; same body. Returns `request_id`; poll `GET /request_archived_files/requests/<id>`. Statuses seen: `new`, `pending`, `ready`, `expired`. Up to 24 h |

```json
{"ids": {"<ORGANISM_ID>": {"file_ids": ["<file _id>"], "top_hit": "<top_hit _id>",
                           "mycocosm_portal_id": "Acema1"}}}
```

Dead ends: `phycocosm_file_list` returns zero organisms for every query
(Phycocosm lives under `mycocosm_file_list`); `organism=` on
`phytozome_file_list` silently returns nothing; the legacy Genome Portal
`ext-api` redirects to the JDP docs.

## Name → genome

- **Phytozome, IMG:** a portal search by genus and species returns records whose
  `name` matches the display name exactly. `portal_detail_id` is not unique, so
  match on name.
- **Mycocosm, Phycocosm:** search returns only raw sequencing projects, never
  the annotated genome. Resolved by probing short codes: genus[:3–4] +
  species[:2–4] + version (`v1.0` → `Acema1`, `v5.6` → `Chlre5_6`), accepting
  only an exact name match. Exceptions exist (`Scheffersomyces stipitis` →
  `Picst3`, `Tetradesmus deserticola SNI-2 v1.1` → `TetrdesSNI2_1`); those
  need the paged index (`--deep-index`, or the shipped snapshot).

Display-name quirks: some JGI names contain a zero-width space (CAZy exports it
as `?`); CAZy and JGI disagree on spaces in strain codes (`PhC 192` /
`PhC192`); JGI renames genomes (`Morchella angusticeps NRRL 20909` → `Mel-15`).

## Protein files

The smallest file is usually the filtered best-models set, but not always: in
some diploids it is the secondary alleles. Hence ranking by kind, then size.

| pattern | where |
|---|---|
| `<code>_GeneCatalog_proteins_<date>.aa.fasta.gz` | Mycocosm, classic |
| `<code>_FilteredModels1_proteins_<YYYY-MM-DD>.fasta.gz` | Mycocosm, 2023+ |
| `<code>_all_proteins[_<date>].fasta.gz` | Mycocosm, all models |
| `<code>_..._FilteredModels2_aa.fasta.gz` | older Phycocosm |
| `proteins.<code>_FilteredModels3.fasta.gz` | old Genome Portal (animals) |
| `*_protein_primaryTranscriptOnly.fa.gz`, `*_protein.fa.gz` | Phytozome |
| `*.assembled.faa`, `*.genes.faa` | IMG, mostly on tape |

Look-alikes to exclude: `*_promoters_1k.fa.gz` (DNA), `*_proteins_*_{GO,KEGG,KOG,IPR,SigP}.tab.gz`
(annotation), `*.info.txt`, `*.tar.gz`, `*_nt.fasta.gz`, `*_transcripts_*`,
`*.gff3.gz`. Don't filter on "transcript": `primaryTranscriptOnly` is the best
Phytozome set. Diatom `bd_unmapped` sets are partial and ranked lower.

## FASTA headers

| portal | example | accession |
|---|---|---|
| Mycocosm | `>jgi\|Acema1\|209813\|CE209812_277` | third field |
| Phytozome | `>413384\|PACid:15413900` | first field |
| IMG | `>Ga0137305_10011` | whole token |

The scripts match on every `|`-separated token.

## Reliability

One transient 502 in ~1,400 calls; the retry recovered it.
