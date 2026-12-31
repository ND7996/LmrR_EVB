#!/bin/bash
# Step 4: collect barriers from campaign/runs/ into campaign/barriers.csv,
# then copy it to the manuscript. Run from the repository root:
#     bash campaign/run_collect.sh
set -e
cd "$(dirname "$0")/.."

python3 campaign/scripts/04_collect_barriers.py

PAPER=../Article_LmrR
if [ -d "$PAPER/data" ]; then
    cp campaign/barriers.csv campaign/mapping.csv "$PAPER/data/"
    echo
    echo "Copied barriers.csv and mapping.csv to $PAPER/data/"
    echo "Now: cd $PAPER && make draft"
fi
