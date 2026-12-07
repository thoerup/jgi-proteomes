#!/usr/bin/env bash
# Checks to run before publishing a change or handing someone a packaged copy.
#
#   ./release_check.sh            # static checks, cross-version runs, packaging round trip
#   ./release_check.sh --full     # also a real fetch+mine of test.tsv (needs a valid token)
#
# Each check targets a way the scripts can pass here and fail on someone
# else's machine: undefined names in code paths the tests never reach, syntax
# newer than their Python, a script imported as the wrong thing after
# unzipping, a token in the wrong shape, and the run itself.
set -u
cd "$(dirname "$0")"
FULL=0; [ "${1:-}" = "--full" ] && FULL=1
SCRIPTS="jgi_fetch_proteins.py jgi_fetch_proteomes.py jgi_mine_proteins.py jgi_survey.py"
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
fail=0
ok()   { printf '  ok    %s\n' "$1"; }
bad()  { printf '  FAIL  %s\n' "$1"; fail=1; }
skip() { printf '  skip  %s\n' "$1"; }

echo "1. static"
if python3 -m pyflakes --version >/dev/null 2>&1; then
  if python3 -m pyflakes $SCRIPTS; then ok "pyflakes: no undefined names or unused imports"; else bad "pyflakes"; fi
else skip "pyflakes not installed (pip install pyflakes)"; fi
if command -v vermin >/dev/null 2>&1; then
  v=$(vermin --no-tips $SCRIPTS 2>/dev/null | sed -n 's/.*Minimum required versions: *//p')
  [ -n "$v" ] && ok "vermin: minimum Python $v" || bad "vermin gave no verdict"
else skip "vermin not installed (pip install vermin)"; fi

echo "2. every Python on this machine compiles and runs the offline paths"
found=0
for py in $(ls /usr/bin/python3.[0-9]* /usr/local/bin/python3.[0-9]* /opt/homebrew/bin/python3.[0-9]* 2>/dev/null | grep -v config | sort -u) python3; do
  command -v "$py" >/dev/null 2>&1 || continue
  ver=$("$py" -c 'import sys; print("%d.%d" % sys.version_info[:2])' 2>/dev/null) || continue
  found=1
  if "$py" -m py_compile $SCRIPTS 2>/dev/null \
     && "$py" jgi_fetch_proteomes.py --help >/dev/null 2>&1 \
     && "$py" jgi_mine_proteins.py --help >/dev/null 2>&1 \
     && "$py" jgi_survey.py --help >/dev/null 2>&1 \
     && "$py" -c 'import jgi_fetch_proteins as m; assert m.kind_rank("X_secondary_alleles_proteins.aa.fasta.gz") == 3; assert m.norm("A ​B") == "a b"; assert m.loose("PhC 192") == m.loose("PhC192")' 2>/dev/null; then
    ok "$py ($ver)"
  else bad "$py ($ver)"; fi
done
[ $found = 1 ] || bad "no python3 found"

echo "3. name resolution without a token (index + public search)"
if JGI_TOKEN= JGI_TOKEN_FILE=/nonexistent HOME="$TMP" python3 jgi_fetch_proteins.py test.tsv --resolve-only --cache-dir "$TMP/cache" 2>"$TMP/res.log"; then
  grep -q "done: 9/9" "$TMP/res.log" && ok "test.tsv resolves 9/9" || bad "test.tsv did not resolve 9/9 (see $TMP/res.log)"
else bad "resolve-only failed: $(tail -1 "$TMP/res.log")"; fi

echo "4. packaging round trip: zip, unpack, run from inside, and from the trap layout"
Z="$TMP/build.zip"; STAGE="$TMP/stage/jgi-proteomes"; mkdir -p "$STAGE/data"
cp $SCRIPTS README.md USAGE.md NOTES-jgi-api.md LICENSE test.tsv test.annotated.tsv "$STAGE/"
cp data/index-mycocosm.json "$STAGE/data/" 2>/dev/null
(cd "$TMP/stage" && zip -q -r "$Z" jgi-proteomes) || bad "zip failed"
mkdir "$TMP/unpack" && (cd "$TMP/unpack" && unzip -q "$Z")
if (cd "$TMP/unpack/jgi-proteomes" && JGI_TOKEN= JGI_TOKEN_FILE=/nonexistent HOME="$TMP" python3 jgi_fetch_proteomes.py --check 2>&1 | grep -q "token       : MISSING"); then
  ok "--check runs from inside the unpacked folder and reports the missing token"
else bad "--check inside the unpacked folder"; fi
# The trap: macOS unzips jgi_fetch_proteins.zip into a folder named
# jgi_fetch_proteins, and a copy of a script run from beside that folder would
# import the folder (an empty namespace package) instead of the module.
mkdir -p "$TMP/trap/jgi_fetch_proteins" && cp $SCRIPTS "$TMP/trap/jgi_fetch_proteins/" && cp jgi_fetch_proteomes.py jgi_fetch_proteins.py "$TMP/trap/"
if (cd "$TMP/trap" && JGI_TOKEN= JGI_TOKEN_FILE=/nonexistent HOME="$TMP" python3 ./jgi_fetch_proteomes.py --check 2>&1 | grep -q "^library     : $TMP/trap/jgi_fetch_proteins.py"); then
  ok "a script beside a folder named jgi_fetch_proteins still loads the file, not the folder"
else bad "namespace-package trap"; fi
# Token file shapes.
printf '{\\rtf1\\ansi Bearer x.y.z}\n' > "$TMP/unpack/jgi-proteomes/jgi_token.txt"
if (cd "$TMP/unpack/jgi-proteomes" && JGI_TOKEN= JGI_TOKEN_FILE= HOME="$TMP" python3 jgi_fetch_proteomes.py --check 2>&1 | grep -q "RTF document"); then ok "RTF token file is reported as such"; else bad "RTF token file"; fi
printf "export JGI_TOKEN=\xe2\x80\x98Bearer aaa.bbb.ccc\xe2\x80\x99\n" > "$TMP/unpack/jgi-proteomes/jgi_token.txt"
if (cd "$TMP/unpack/jgi-proteomes" && JGI_TOKEN= JGI_TOKEN_FILE= HOME="$TMP" python3 -c 'import jgi_fetch_proteins as m; assert m.load_token() == "Bearer aaa.bbb.ccc", m.load_token()' 2>/dev/null); then ok "pasted export line with curly quotes is parsed"; else bad "export-line token file"; fi
# Input encodings.
printf 'X\tEukaryota\tAcephala macrosclerotiorum EW76-UTF0540 v1.0\t1\tjgi\r\n' | iconv -f utf-8 -t cp1252 > "$TMP/cp.tsv" 2>/dev/null || cp test.tsv "$TMP/cp.tsv"
printf 'X\tEukaryota\tM\xfcller sp. v1.0\t1\tjgi\r\n' >> "$TMP/cp.tsv"
if JGI_TOKEN= JGI_TOKEN_FILE=/nonexistent HOME="$TMP" python3 jgi_fetch_proteins.py "$TMP/cp.tsv" --resolve-only --cache-dir "$TMP/cache" --max-probes 1 2>&1 | grep -q "not UTF-8; reading it as Windows-1252"; then ok "Windows-1252 input is read, not fatal"; else bad "cp1252 input"; fi

echo "5. full run of test.tsv (fetch + mine)"
if [ $FULL = 1 ]; then
  if python3 jgi_fetch_proteomes.py --check 2>&1 | grep -q "auth works"; then
    if python3 jgi_fetch_proteomes.py test.tsv -o "$TMP/store" --cache-dir "$TMP/cache" >"$TMP/fetch.log" 2>&1 \
       && python3 jgi_mine_proteins.py test.tsv --proteomes "$TMP/store" --out-fasta "$TMP/p.faa" --out-tsv "$TMP/a.tsv" --out-errors "$TMP/e.tsv" --out-missing "$TMP/m.tsv" >"$TMP/mine.log" 2>&1 \
       && grep -q "done: 9/9" "$TMP/mine.log"; then ok "test.tsv: fetched, 9/9 mined"; else bad "test.tsv run (see $TMP/fetch.log, $TMP/mine.log)"; fi
  else bad "no valid token: --check did not report 'auth works'"; fi
else skip "pass --full (and have a valid token) to fetch and mine test.tsv"; fi

echo
[ $fail = 0 ] && echo "ALL CHECKS PASSED" || { echo "SOME CHECKS FAILED"; exit 1; }
