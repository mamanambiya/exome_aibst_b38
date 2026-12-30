#!/usr/bin/env bash
# Fixture test for bin/check_freq_sites.sh. Run from the repository root:
#   bash tests/check_freq_sites/run.sh
set -u
here=$(cd "$(dirname "$0")" && pwd)
check="$here/../../bin/check_freq_sites.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
fail=0
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$here/sites.vcf" > "$tmp/expected.txt"

expect() { # name, wanted exit code, actual exit code
    if [ "$2" = "$3" ]; then echo "ok   $1"; else echo "FAIL $1 (exit $3, wanted $2)"; fail=1; fi
}

"$check" "$tmp/expected.txt" "$here/complete.frq" "$tmp/r1.tsv" >/dev/null 2>&1; expect "complete output passes" 0 $?
grep -qx $'#sites_missing\t0' "$tmp/r1.tsv"; expect "report shows 0 missing" 0 $?

"$check" "$tmp/expected.txt" "$here/block_missing.frq" "$tmp/r2.tsv" >/dev/null 2>&1; expect "lost block fails by default" 1 $?
grep -qx $'#sites_missing\t2' "$tmp/r2.tsv"; expect "report counts 2 missing" 0 $?
[ "$(grep -v '^#' "$tmp/r2.tsv" | cut -f2 | tr '\n' ' ')" = "1200 1300 " ]; expect "report lists the missing positions" 0 $?

"$check" "$tmp/expected.txt" "$here/block_missing.frq" "$tmp/r3.tsv" warn >/dev/null 2>&1; expect "warn mode exits 0" 0 $?
"$check" "$tmp/expected.txt" "$here/block_missing.frq" "$tmp/r3.tsv" warn 2>&1 >/dev/null | grep -q 'SITE LOSS: 2 of 5'; expect "warn mode still prints the loss" 0 $?

: > "$tmp/empty.txt"
"$check" "$tmp/empty.txt" "$here/complete.frq" "$tmp/r4.tsv" >/dev/null 2>&1; expect "no input sites passes" 0 $?
"$check" "$tmp/expected.txt" "$here/complete.frq" "$tmp/r5.tsv" maybe >/dev/null 2>&1; expect "bad mode is rejected" 2 $?
"$check" "$tmp/expected.txt" >/dev/null 2>&1; expect "missing arguments are rejected" 2 $?

exit $fail
