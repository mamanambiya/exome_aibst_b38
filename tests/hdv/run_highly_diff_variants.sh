#!/usr/bin/env bash
# Regression checks for templates/highly_diff_variants.py.
#
# The template is written for Nextflow, so it is first rendered (one level of
# backslash un-escaping, ${...} placeholders stripped) and then run against
# small hand-made frequency tables.  No real dataset is needed.
#
# Usage: tests/hdv/run_highly_diff_variants.sh [python]
set -euo pipefail

PY="${1:-python3}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT

"$PY" "$ROOT/tests/hdv/render_template.py" \
    "$ROOT/templates/highly_diff_variants.py" "$WORK/hdv.py" >/dev/null

fail=0
check() {
    local name="$1" fixture="$2" expect_rows="$3" expect_log="$4"
    local log="$WORK/$name.log"
    if ! "$PY" "$WORK/hdv.py" --annot "$ROOT/tests/hdv/fixtures/$fixture" \
        --outFile "$WORK/$name.tsv" >"$log" 2>&1; then
        echo "FAIL $name: template exited non-zero"
        sed 's/^/      /' "$log"
        fail=1
        return
    fi
    local rows=0
    [ -f "$WORK/$name.tsv" ] && rows=$(($(wc -l <"$WORK/$name.tsv") - 1))
    if [ "$rows" -ne "$expect_rows" ]; then
        echo "FAIL $name: expected $expect_rows top-20 row(s), got $rows"
        fail=1
        return
    fi
    if [ -n "$expect_log" ] && ! grep -q "$expect_log" "$log"; then
        echo "FAIL $name: expected log to mention '$expect_log'"
        fail=1
        return
    fi
    echo "ok   $name"
}

# A variant whose study MAF sits far below the reference populations is a
# downstream variant: the branch must count populations against maf_fold_down,
# which keeps this one out of the top-20 table.
check downstream A_downstream.tsv 0 ""
# No *_MAF_* column: skip the row with a warning rather than raising
# UnboundLocalError on maf_fold_up.
check no_maf_column B_no_maf_col.tsv 0 "no \*_MAF_\* column"
# No *_AC_* column: likewise, instead of UnboundLocalError on ac.
check no_ac_column C_no_ac_col.tsv 0 "no \*_AC_\* column"
# Known positive: a genuine upstream variant must still be reported, so the
# checks above cannot pass by rejecting everything.
check upstream D_upstream.tsv 1 ""

[ "$fail" -eq 0 ] && echo "all checks passed"
exit "$fail"
