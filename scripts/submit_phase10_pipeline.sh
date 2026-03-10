#!/bin/bash
# =============================================================================
# submit_phase10_pipeline.sh
#
# Submits Phase 10 (PubChem cross-reference + Tanimoto validation) as two
# chained SLURM jobs. The Tanimoto job only starts after PubChem xref
# completes successfully (--dependency=afterok).
#
# Usage:
#   cd ~/bigdata/drug_discovery_db
#   bash scripts/submit_phase10_pipeline.sh              # full pipeline
#   bash scripts/submit_phase10_pipeline.sh --skip-api  # skip PubChem API calls
#
# Any flags are forwarded to run_pubchem_xref.sh (and on to build_pubchem_xref.py).
# Common flags:
#   --skip-unichem  UniChem file already cached in downloads/
#   --skip-api      Skip PubChem name lookups for DGIdb drugs (much faster)
#   --skip-expand   Skip updating ttd_drugs/dgidb_drugs with new PubChem matches
#
# Outputs:
#   scripts/pubchem_xref_<JOBID>.log / .err
#   scripts/tanimoto_<JOBID>.log    / .err
# =============================================================================

set -euo pipefail

DRUGDB_DIR="${DRUGDB_DIR:-/bigdata/girkelab/bamba002/drug_discovery_db}"
SCRIPTS="${DRUGDB_DIR}/scripts"
DB="${DRUGDB_DIR}/chembl_extended.db"
PYTHON=/rhome/bamba002/.conda/envs/drugdb/bin/python

# ---- Preflight checks -------------------------------------------------------

echo "=== Phase 10 Pipeline Submission ==="
echo "Date:       $(/bin/date)"
echo "DRUGDB_DIR: ${DRUGDB_DIR}"
echo "Flags:      ${*:-<none>}"
echo ""

if [[ ! -f "$DB" ]]; then
    echo "ERROR: Database not found at $DB"
    echo "       Run Phase 3-6 (ETL pipeline) first."
    exit 1
fi

if [[ ! -f "$PYTHON" ]]; then
    echo "ERROR: Python not found at $PYTHON"
    echo "       Verify your conda env: conda activate drugdb"
    exit 1
fi

# Check RDKit is available (required for Tanimoto job)
if ! "$PYTHON" -c "from rdkit import Chem" 2>/dev/null; then
    echo "ERROR: RDKit not found in $PYTHON"
    echo "       Install with: conda install -c conda-forge rdkit"
    exit 1
fi

echo "Preflight checks passed."
echo ""

# ---- Submit job 1: build_pubchem_xref.py ------------------------------------

JOB1=$(sbatch --parsable \
    --job-name=pubchem_xref \
    --time=6:00:00 \
    --mem=16G \
    --ntasks=1 \
    --cpus-per-task=1 \
    --output="${SCRIPTS}/pubchem_xref_%j.log" \
    --error="${SCRIPTS}/pubchem_xref_%j.err" \
    "${SCRIPTS}/run_pubchem_xref.sh" "$@")

echo "Submitted job 1 (pubchem_xref):  JOBID=${JOB1}"
echo "  Log: ${SCRIPTS}/pubchem_xref_${JOB1}.log"
echo "  Err: ${SCRIPTS}/pubchem_xref_${JOB1}.err"
echo ""

# ---- Submit job 2: compute_tanimoto.py (depends on job 1) ------------------

JOB2=$(sbatch --parsable \
    --job-name=tanimoto \
    --time=4:00:00 \
    --mem=8G \
    --ntasks=1 \
    --cpus-per-task=1 \
    --dependency=afterok:${JOB1} \
    --kill-on-invalid-dep=yes \
    --output="${SCRIPTS}/tanimoto_%j.log" \
    --error="${SCRIPTS}/tanimoto_%j.err" \
    "${SCRIPTS}/run_tanimoto.sh")

echo "Submitted job 2 (tanimoto):      JOBID=${JOB2}"
echo "  Depends on: ${JOB1} (afterok -- will not start if pubchem_xref fails)"
echo "  Log: ${SCRIPTS}/tanimoto_${JOB2}.log"
echo "  Err: ${SCRIPTS}/tanimoto_${JOB2}.err"
echo ""

# ---- Monitoring -------------------------------------------------------------

echo "=== Monitor with ==="
echo "  squeue -u \$USER"
echo "  tail -f ${SCRIPTS}/pubchem_xref_${JOB1}.log"
echo "  tail -f ${SCRIPTS}/tanimoto_${JOB2}.log"
echo ""
echo "=== Cancel both jobs ==="
echo "  scancel ${JOB1} ${JOB2}"
echo ""
echo "=== Validate results after completion ==="
cat << 'QUERY'
  sqlite3 ~/bigdata/drug_discovery_db/chembl_extended.db << 'EOF'
  SELECT tanimoto_verdict, COUNT(*) AS n, ROUND(AVG(tanimoto),3) AS avg_tan
  FROM cross_dataset_drug_map
  WHERE source_db='DGIdb' AND tanimoto IS NOT NULL
  GROUP BY tanimoto_verdict ORDER BY n DESC;
EOF
QUERY
