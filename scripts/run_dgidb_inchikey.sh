#!/bin/bash
#SBATCH --job-name=dgidb_inchikey
#SBATCH --output=/bigdata/girkelab/bamba002/drug_discovery_db/scripts/dgidb_inchikey_%j.log
#SBATCH --error=/bigdata/girkelab/bamba002/drug_discovery_db/scripts/dgidb_inchikey_%j.err
#SBATCH --time=6:00:00
#SBATCH --mem=8G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1

# ============================================================
# Run enhanced DGIdb matching with InChIKey priority.
# PubChem API calls are rate-limited (~5 req/s), so this
# can take several hours for 20K+ unmapped drugs.
#
# Usage:
#   sbatch scripts/run_dgidb_inchikey.sh              # full run
#   sbatch scripts/run_dgidb_inchikey.sh --skip-api   # use existing CIDs only
#   bash scripts/run_dgidb_inchikey.sh                # direct (tmux/nohup)
# ============================================================

DRUGDB_DIR="${DRUGDB_DIR:-/bigdata/girkelab/bamba002/drug_discovery_db}"
PYTHON=/rhome/bamba002/.conda/envs/drugdb/bin/python

echo "========================================"
echo "Enhanced DGIdb InChIKey Matching"
echo "Started: $(/bin/date)"
echo "Host: $(/bin/hostname)"
echo "DRUGDB_DIR: $DRUGDB_DIR"
echo "Args: ${*:-<none>}"
echo "========================================"

export DRUGDB_DIR

cd "$DRUGDB_DIR" || exit 1

"$PYTHON" scripts/enhance_dgidb_matching.py "$@"

echo "========================================"
echo "Finished: $(/bin/date)"
echo "========================================"
