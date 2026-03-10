#!/bin/bash
#SBATCH --job-name=target_sim
#SBATCH --output=/bigdata/girkelab/bamba002/drug_discovery_db/scripts/target_sim_%j.log
#SBATCH --error=/bigdata/girkelab/bamba002/drug_discovery_db/scripts/target_sim_%j.err
#SBATCH --time=12:00:00
#SBATCH --mem=16G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1

# ============================================================
# Run protein sequence similarity for gene target mapping
# validation and unmapped target recovery.
#
# Phase A (validation): ~minutes for ~5,500 mapped targets
# Phase B (recovery):   ~hours for ~3,800 unmapped targets
#                        (pairwise alignment against 12K+ ChEMBL sequences)
#
# Usage:
#   sbatch scripts/run_target_similarity.sh                          # full run
#   sbatch scripts/run_target_similarity.sh --skip-recovery          # validation only
#   sbatch scripts/run_target_similarity.sh --max-recovery 500       # limit recovery scope
#   sbatch scripts/run_target_similarity.sh --identity-only          # skip alignments
#   bash scripts/run_target_similarity.sh                            # direct (tmux/nohup)
# ============================================================

DRUGDB_DIR="${DRUGDB_DIR:-/bigdata/girkelab/bamba002/drug_discovery_db}"
PYTHON=/rhome/bamba002/.conda/envs/drugdb/bin/python

echo "========================================"
echo "Target Sequence Similarity"
echo "Started: $(/bin/date)"
echo "Host: $(/bin/hostname)"
echo "DRUGDB_DIR: $DRUGDB_DIR"
echo "Args: ${*:-<none>}"
echo "========================================"

export DRUGDB_DIR

cd "$DRUGDB_DIR" || exit 1

SCRIPT="${DRUGDB_DIR}/scripts/target_seq_similarity.py"

# NFS may be slow to sync — wait up to 30s for the script to appear
i=0
while [ $i -lt 30 ] && [ ! -f "$SCRIPT" ]; do
    i=$((i + 1))
    echo "  Waiting for NFS sync ($i/30)..."
    sleep 1
done

if [ ! -f "$SCRIPT" ]; then
    echo "ERROR: Script not found: $SCRIPT"
    ls -la "${DRUGDB_DIR}/scripts/"compute_target*.py 2>&1
    exit 1
fi

"$PYTHON" "$SCRIPT" "$@"

echo "========================================"
echo "Finished: $(/bin/date)"
echo "========================================"
