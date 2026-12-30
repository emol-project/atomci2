#!/bin/bash
# check.sh -- ac2rdm and acpair on three ATOMCI runs kept here (HF + SD-CI, one pass):
#   he   1S, s p d f, every electron correlated (full CI); run.bas the basis
#   ne   1S, a small basis, 1s closed
#   c    3P, samples/native/c (cc-pVDZ-size, 1s closed)
# nfte.bin, nftri.bin, nftrc2.bin are fort.15, 16 and 21, nfaii.head the first record of
# fort.18. check_pair.py compares with formulas that use none of the angular code here.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
py=${PYTHON:-python3}
"$py" -c 'import numpy' 2> /dev/null || { echo "SKIPPED check.sh: no numpy in $py"; exit 0; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
b=$repo/c/build
"$py" "$here/check_pair.py" "$b/ac2rdm" "$b/acpair" "$b/acorb" "$repo/src/CFPTBL" "$here" "$tmp"
