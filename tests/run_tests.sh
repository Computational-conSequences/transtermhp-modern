#!/bin/sh
# Regression tests for TransTermHP. Run from the top directory after `make`:
#     make test        (or: sh tests/run_tests.sh)
# Uses only POSIX sh, awk, sed, grep, diff and gzip (works with the GNU and
# BSD/macOS versions).

TOP=$(cd "$(dirname "$0")/.." && pwd)
TT="${TRANSTERM:-$TOP/transterm}"
D="$TOP/tests/data"
EXP="$TOP/tests/expected"
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
pass=0; fail=0

ok()  { pass=$((pass+1)); echo "ok   - $1"; }
bad() { fail=$((fail+1)); echo "FAIL - $1"; }

# run transterm and keep only what should be identical between equivalent
# inputs: drop the version/date banner, timing, the SEQUENCE description line,
# the --features header line and gene descriptions (after " | ").
tt() {
    "$TT" -p "$TOP/expterm.dat" "$@" 2>"$TMP/stderr" |
        grep -v -e '^TransTermHP' -e '^SEQUENCE' -e '^--features' \
                -e '^--pval-conf' -e '^$' |
        sed 's/ | .*//'
}

same() {  # same "description" fileA fileB
    if diff "$2" "$3" >"$TMP/diff" 2>&1; then ok "$1"
    else bad "$1"; head -20 "$TMP/diff"; fi
}

has() {   # has "description" pattern file
    if grep -q -- "$2" "$3"; then ok "$1"; else bad "$1"; fi
}

[ -x "$TT" ] || { echo "transterm not built: run make first"; exit 1; }

# --- the same CDS gene set in every format gives the same terminators -------
F="--features=CDS"
tt $F "$D/g.fna.gz" "$D/g.gff.gz"            > "$TMP/ref"
grep -q 'TERM' "$TMP/ref" || bad "reference run produced terminators"
gzip -dc "$D/g.fna.gz" > "$TMP/g.fna"        # plain (uncompressed) fasta too
tt $F "$TMP/g.fna" "$D/NC_999999.1.ptt"      > "$TMP/o"; same "ptt == gff" "$TMP/ref" "$TMP/o"
tt $F "$TMP/g.fna" "$D/g.coords"             > "$TMP/o"; same "coords == gff" "$TMP/ref" "$TMP/o"
tt $F "$TMP/g.fna" "$D/g.bed"                > "$TMP/o"; same "bed == gff" "$TMP/ref" "$TMP/o"
tt $F "$TMP/g.fna" "$D/g.gtf"                > "$TMP/o"; same "gtf == gff" "$TMP/ref" "$TMP/o"
tt $F "$D/g.gbff.gz"                         > "$TMP/o"; same "genbank (single file) == fasta+gff" "$TMP/ref" "$TMP/o"
tt $F "$D/g.embl.gz"                         > "$TMP/o"; same "embl (single file) == fasta+gff" "$TMP/ref" "$TMP/o"
tt $F "$D/prokka.gff.gz"                     > "$TMP/o"; same "gff with ##FASTA (single file) == fasta+gff" "$TMP/ref" "$TMP/o"
tt $F "$TMP/g.fna" "$D/g.gbff.gz"            > "$TMP/o"; same "fasta + genbank (annotation only) == fasta+gff" "$TMP/ref" "$TMP/o"
grep -c '^Seq:' "$TMP/stderr" | grep -qx 1 && ok "no duplicate sequence from fasta + genbank" || bad "no duplicate sequence from fasta + genbank"
tt $F "$TMP/g.fna" "$D/prokka.gff.gz"        > "$TMP/o"; same "fasta + gff with ##FASTA == fasta+gff" "$TMP/ref" "$TMP/o"
gzip -dc "$D/g.gff.gz" | awk '{printf "%s\r\n", $0}' > "$TMP/crlf.gff"
tt $F "$TMP/g.fna" "$TMP/crlf.gff"           > "$TMP/o"; same "gff with CRLF line ends" "$TMP/ref" "$TMP/o"
gzip -c "$TOP/expterm.dat" > "$TMP/expterm.dat.gz"
"$TT" -p "$TMP/expterm.dat.gz" $F "$D/g.gbff.gz" 2>/dev/null |
    grep -v -e '^TransTermHP' -e '^SEQUENCE' -e '^--features' -e '^--pval-conf' -e '^$' |
    sed 's/ | .*//' > "$TMP/o"
grep -v '^--pval-conf' "$TMP/ref" > "$TMP/ref2"
same "gzipped expterm.dat" "$TMP/ref2" "$TMP/o"

# --- default feature set includes RNA genes ----------------------------------
tt "$D/g.fna.gz" "$D/g.gff.gz" > "$TMP/def"
has "default run includes the tRNA gene" '^thrW ' "$TMP/def"
"$TT" -p "$TOP/expterm.dat" "$D/g.gbff.gz" 2>/dev/null > "$TMP/full"
has "active --features printed in header" '^--features=CDS,tRNA,rRNA,tmRNA' "$TMP/full"
has "gene descriptions kept from GenBank" 'protein 0, putative with an extra long description' "$TMP/full"
tt "$D/g.gbff.gz" > "$TMP/o"; same "default features: genbank == fasta+gff" "$TMP/def" "$TMP/o"
same "default features: matches stored expected output" "$EXP/default.tt" "$TMP/def"

# --- multi-record GenBank -----------------------------------------------------
tt "$D/two.fna.gz" "$D/two.gff.gz" > "$TMP/r"; tt "$D/two.gbff.gz" > "$TMP/o"
same "two-record genbank == fasta+gff" "$TMP/r" "$TMP/o"
has "plasmid record analysed" 'NC_999998.1' "$TMP/stderr"

# --- awkward GenBank syntax ----------------------------------------------------
"$TT" -p "$TOP/expterm.dat" "$D/quirky.gbk" > "$TMP/q" 2>"$TMP/qerr"
has "partial <1..>300 CDS"              '^T_0001  *1 - 300  *+' "$TMP/q"
has "complement(order(...)) over 2 lines" '^T_0002  *700 - 400  *-' "$TMP/q"
has "remote part of join ignored"       '^remX  *900 - 1000 ' "$TMP/q"
has "pseudo CDS kept"                   '^T_0005 ' "$TMP/q"
has "escaped quotes and wrapped note"   'containing "quoted" words and a / slash' "$TMP/q"
has "trans-spliced CDS skipped with warning" 'transX.*both strands' "$TMP/qerr"
grep -q '^transX' "$TMP/q" && bad "trans-spliced CDS not output" || ok "trans-spliced CDS not output"
gzip -dc "$D/g.gff.gz" > "$TMP/g.gff"
"$TT" -p "$TOP/expterm.dat" "$TMP/g.fna" "$TMP/g.gff" >/dev/null 2>"$TMP/e"
has "origin-spanning feature skipped with warning" 'wrap around the origin' "$TMP/e"

# --- errors ---------------------------------------------------------------------
"$TT" -p "$TOP/expterm.dat" "$D/noseq.gbk" >/dev/null 2>"$TMP/e" && bad "record without sequence rejected" || \
    has "record without sequence rejected" 'has no sequence' "$TMP/e"
"$TT" -p "$TOP/expterm.dat" --features=mRNA "$D/quirky.gbk" >/dev/null 2>"$TMP/e"
has "unknown feature type lists types present" 'Types present: CDS(5)' "$TMP/e"
sed 's/^NC_999999.1/chrX/' "$TMP/g.gff" > "$TMP/bad.gff"
"$TT" -p "$TOP/expterm.dat" "$TMP/g.fna" "$TMP/bad.gff" >/dev/null 2>"$TMP/e"
has "unknown seqid reported" "Can't find a fasta sequence for GFF seqid: chrX" "$TMP/e"
"$TT" -p "$TOP/expterm.dat" "$TMP/missing.fna.gz" "$D/g.bed" >/dev/null 2>"$TMP/e"
has "missing file reported" "couldn't read file" "$TMP/e"

# --- FASTA buffer boundaries (sequences of exactly 1,000,000 bp etc.) -----------
for n in 999999 1000000 1000001; do
    { echo ">c"; awk -v n=$n 'BEGIN{srand(1); for(i=0;i<n;i++) printf "%s", substr("ACGT",int(rand()*4)+1,1); print ""}'; } > "$TMP/b.fna"
    printf 'a 1 2 c\nb 900000 900001 c\n' > "$TMP/b.coords"
    "$TT" -p "$TOP/expterm.dat" "$TMP/b.fna" "$TMP/b.coords" >/dev/null 2>"$TMP/e"
    has "fasta of exactly $n bp" "length $n," "$TMP/e"
done

echo
echo "$pass passed, $fail failed"
[ "$fail" -eq 0 ]
