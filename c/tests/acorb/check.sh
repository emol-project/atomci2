#!/bin/bash
# check.sh -- acorb (C) and scripts/acorb/acorb.py on two ATOMCI runs, both kept here:
#   gto_f_anion  F- 1S, GTO (Sapporo QZP with diffuse d and h), HF and two SD-CI passes:
#                ivcs.bin sets 1 (HF), 2 and 3 (natural orbitals); run.out printed output
#   sto_boron    B 2P odd, STO (samples/native/boron): ivcs.bin set 1 (the input vectors,
#                not orthonormal), set 2 (natural orbitals); nftrc2.bin of TR
# nfaii.head is the first record of fort.18 (the basis); nftrc2.bin is fort.21.
# check_acorb.py compares the tables and the JSON of the two programs (1e-11) and checks
# orthonormality, the electron count and the agreement with the printed vectors.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
py=${PYTHON:-python3}
"$py" -c 'import numpy' 2> /dev/null || { echo "SKIPPED check.sh: no numpy in $py"; exit 0; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
"$py" "$here/check_acorb.py" "$repo/c/build/acorb" "$repo/scripts/acorb/acorb.py" "$here" "$tmp"
