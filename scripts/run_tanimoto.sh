#!/bin/bash
#SBATCH --job-name=tanimoto
#SBATCH --output=/bigdata/girkelab/bamba002/drug_discovery_db/scripts/tanimoto_%j.log
#SBATCH --error=/bigdata/girkelab/bamba002/drug_discovery_db/scripts/tanimoto_%j.err
#SBATCH --time=4:00:00
#SBATCH --mem=8G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1

# ============================================================
# Run Tanimoto similarity computation for DGIdb name-matched pairs.
# Submits via SLURM, or runs directly in tmux/nohup.
#
# Usage:
#   sbatch scripts/run_tanimoto.sh          # SLURM
#   bash scripts/run_tanimoto.sh            # direct (use inside tmux/nohup)
# ============================================================

DRUGDB_DIR="${DRUGDB_DIR:-/bigdata/girkelab/bamba002/drug_discovery_db}"
PYTHON=/rhome/bamba002/.conda/envs/drugdb/bin/python

echo "========================================"
echo "Tanimoto Computation Job"
echo "Started: $(/bin/date)"
echo "Host: $(/bin/hostname)"
echo "DRUGDB_DIR: $DRUGDB_DIR"
echo "========================================"

export DRUGDB_DIR

cd "$DRUGDB_DIR" || exit 1

"$PYTHON" scripts/compute_tanimoto.py --batch-size=200

echo "========================================"
echo "Finished: $(/bin/date)"
echo "========================================"
