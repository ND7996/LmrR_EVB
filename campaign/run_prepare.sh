#!/bin/bash
# Steps 1-2: build the residue mapping, then check the FEP files.
# Both are quick and run locally. Run from the repository root:
#     bash campaign/run_prepare.sh
set -e
cd "$(dirname "$0")/.."

echo "== step 1: residue mapping =="
python3 campaign/scripts/01_make_mapping.py

echo
echo "== step 2: FEP file check =="
if ! python3 campaign/scripts/02_check_fep.py; then
    echo
    echo "FEP files are not usable yet. Fix them before running production."
    echo "See campaign/README.md, step 2."
    exit 1
fi
