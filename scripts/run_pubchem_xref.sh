#!/bin/bash
#SBATCH --job-name=pubchem_xref
#SBATCH --output=/bigdata/girkelab/bamba002/drug_discovery_db/scripts/pubchem_xref_%j.log
#SBATCH --error=/bigdata/girkelab/bamba002/drug_discovery_db/scripts/pubchem_xref_%j.err
#SBATCH --time=6:00:00
#SBATCH --mem=16G
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1

# ============================================================
# Build PubChem cross-reference table and populate
# cross_dataset_drug_map from all three data sources.
#
# Phases:
#   1a. Download UniChem bulk ChEMBL<->PubChem mapping (~200MB)
#   1b. Migrate TTD P1-03 PubChem CIDs
#   2.  PubChem name API lookups for unmapped DGIdb drugs
#   3.  Expand coverage: new ChEMBL matches via PubChem CID
#   4.  Populate cross_dataset_drug_map
#
# Usage:
#   sbatch scripts/run_pubchem_xref.sh              # SLURM, full run
#   sbatch scripts/run_pubchem_xref.sh --skip-api   # skip DGIdb API lookups
#   bash scripts/run_pubchem_xref.sh                # direct (tmux/nohup)
#
# Flags passed through to build_pubchem_xref.py:
#   --skip-unichem   Skip UniChem download (use cached file)
#   --skip-api       Skip PubChem name API lookups for DGIdb
#   --skip-expand    Skip updating ttd_drugs/dgidb_drugs with new matches
# ============================================================

DRUGDB_DIR="${DRUGDB_DIR:-/bigdata/girkelab/bamba002/drug_discovery_db}"
PYTHON=/rhome/bamba002/.conda/envs/drugdb/bin/python

echo "========================================"
echo "PubChem Xref Build Job"
echo "Started: $(/bin/date)"
echo "Host: $(/bin/hostname)"
echo "DRUGDB_DIR: $DRUGDB_DIR"
echo "Flags: $*"
echo "========================================"

export DRUGDB_DIR

cd "$DRUGDB_DIR" || exit 1

"$PYTHON" scripts/build_pubchem_xref.py "$@"

echo "========================================"
echo "Finished: $(/bin/date)"
echo "========================================"
