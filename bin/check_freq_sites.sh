#!/usr/bin/env bash
# Compare the sites going into a frequency extraction with the sites coming out.
#
# Usage: check_freq_sites.sh EXPECTED FRQ REPORT [error|warn]
#   EXPECTED  tab-separated CHROM POS REF ALT, one site per line
#             (e.g. bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n')
#   FRQ       the .frq table; header lines start with '#', columns 2-5 are CHROM POS REF ALT
#   REPORT    written with the counts and one line per missing site
#   mode      error (default): exit 1 when any site is missing; warn: print and exit 0
set -euo pipefail

if [ $# -lt 3 ] || [ $# -gt 4 ]; then
    echo "Usage: $0 EXPECTED FRQ REPORT [error|warn]" >&2
    exit 2
fi
expected=$1
frq=$2
report=$3
mode=${4:-error}
case "$mode" in error|warn) ;; *) echo "mode must be error or warn, got: $mode" >&2; exit 2 ;; esac

awk -F'\t' -v OFS='\t' -v report="$report" '
    FILENAME == ARGV[1] { key = $1":"$2":"$3":"$4; if (!(key in want)) { want[key] = 1; n_in++ } ; next }
    /^#/ { next }
    { key = $2":"$3":"$4":"$5; if ((key in want) && !(key in got)) { got[key] = 1; n_out++ } }
    END {
        n_missing = n_in - n_out
        print "#sites_in", n_in + 0 > report
        print "#sites_out", n_out + 0 > report
        print "#sites_missing", n_missing + 0 > report
        for (k in want) if (!(k in got)) { split(k, f, ":"); print f[1], f[2], f[3], f[4] > report }
        print n_in + 0, n_out + 0, n_missing + 0
    }
' "$expected" "$frq" > "$report.counts"

read -r n_in n_out n_missing < "$report.counts"
rm -f "$report.counts"
{ grep '^#' "$report"; grep -v '^#' "$report" | sort -k1,1 -k2,2n || true; } > "$report.sorted"
mv "$report.sorted" "$report"

if [ "$n_missing" -gt 0 ]; then
    echo "SITE LOSS: $n_missing of $n_in sites in $expected are missing from $frq (list in $report)" >&2
    [ "$mode" = error ] && exit 1
fi
echo "sites in: $n_in, out: $n_out, missing: $n_missing"
