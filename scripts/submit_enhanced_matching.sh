#!/bin/bash
# =============================================================================
# submit_enhanced_matching.sh
#
# Submits the enhanced matching pipeline as chained SLURM jobs:
#   Job 1: enhance_dgidb_matching.py  (InChIKey-based DGIdb drug matching)
#   Job 2: compute_target_similarity.py (protein sequence similarity)
#   Job 3: compute_tanimoto.py (Tanimoto for any new name-matched pairs)
#          - depends on Job 1 completing successfully
#
# Jobs 1 and 2 run in parallel (independent).
# Job 3 depends on Job 1 (needs new drug matches before scoring).
#
# Usage:
#   cd ~/bigdata/drug_discovery_db
#   bash scripts/submit_enhanced_matching.sh                 # full pipeline
#   bash scripts/submit_enhanced_matching.sh --skip-api      # skip API calls
#   bash scripts/submit_enhanced_matching.sh --no-tanimoto   # skip Tanimoto re-run
#
# Flags forwarded to individual scripts:
#   --skip-api        Skip PubChem/UniProt API calls (both jobs)
#   --skip-recovery   Skip target recovery Phase B (job 2 only)
#   --max-recovery N  Limit target recovery scope (job 2 only)
#   --identity-only   Skip sequence alignments (job 2 only)
#   --no-tanimoto     Don't submit Tanimoto re-run (job 3)
# =============================================================================

set -euo pipefail

# Guard: this script submits SLURM jobs, so it must run on a login node.
# If run inside a SLURM job, sbatch won't be available.
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
    echo "ERROR: This script must be run from a login node, not inside a SLURM job."
    echo "       Run it with:  bash scripts/submit_enhanced_matching.sh"
    echo "       Do NOT use:   sbatch scripts/submit_enhanced_matching.sh"
    exit 1
fi

DRUGDB_DIR="${DRUGDB_DIR:-/bigdata/girkelab/bamba002/drug_discovery_db}"
SCRIPTS="${DRUGDB_DIR}/scripts"
DB="${DRUGDB_DIR}/chembl_extended.db"
PYTHON=/rhome/bamba002/.conda/envs/drugdb/bin/python

# Parse our flag
NO_TANIMOTO=false
FORWARD_ARGS=()
for arg in "$@"; do
    if [[ "$arg" == "--no-tanimoto" ]]; then
        NO_TANIMOTO=true
    else
        FORWARD_ARGS+=("$arg")
    fi
done

# ---- Preflight checks -------------------------------------------------------

echo "=== Enhanced Matching Pipeline Submission ==="
echo "Date:       $(/bin/date)"
echo "DRUGDB_DIR: ${DRUGDB_DIR}"
echo "Flags:      ${*:-<none>}"
echo ""

if [[ ! -f "$DB" ]]; then
    echo "ERROR: Database not found at $DB"
    exit 1
fi

if [[ ! -f "$PYTHON" ]]; then
    echo "ERROR: Python not found at $PYTHON"
    echo "       Verify your conda env: conda activate drugdb"
    exit 1
fi

# Check BioPython is available (required for target similarity)
if ! "$PYTHON" -c "from Bio.Align import PairwiseAligner" 2>/dev/null; then
    echo "WARNING: BioPython PairwiseAligner not available in $PYTHON"
    echo "         Target similarity job may fail."
    echo "         Fix: conda run -n drugdb pip install biopython"
    echo ""
fi

echo "Preflight checks passed."
echo ""

# ---- Submit job 1: enhance_dgidb_matching.py (parallel) ---------------------

JOB1=$(sbatch --parsable \
    --job-name=dgidb_inchikey \
    --time=6:00:00 \
    --mem=8G \
    --ntasks=1 \
    --cpus-per-task=1 \
    --output="${SCRIPTS}/dgidb_inchikey_%j.log" \
    --error="${SCRIPTS}/dgidb_inchikey_%j.err" \
    "${SCRIPTS}/run_dgidb_inchikey.sh" ${FORWARD_ARGS[@]+"${FORWARD_ARGS[@]}"})

echo "Submitted job 1 (dgidb_inchikey):   JOBID=${JOB1}"
echo "  Log: ${SCRIPTS}/dgidb_inchikey_${JOB1}.log"
echo ""

# ---- Submit job 2: compute_target_similarity.py (parallel) ------------------

JOB2=$(sbatch --parsable \
    --job-name=target_sim \
    --time=12:00:00 \
    --mem=16G \
    --ntasks=1 \
    --cpus-per-task=1 \
    --output="${SCRIPTS}/target_sim_%j.log" \
    --error="${SCRIPTS}/target_sim_%j.err" \
    "${SCRIPTS}/run_target_similarity.sh" ${FORWARD_ARGS[@]+"${FORWARD_ARGS[@]}"})

echo "Submitted job 2 (target_sim):       JOBID=${JOB2}"
echo "  Log: ${SCRIPTS}/target_sim_${JOB2}.log"
echo ""

# ---- Submit job 3: compute_tanimoto.py (depends on job 1) -------------------

if [[ "$NO_TANIMOTO" == "false" ]]; then
    # Check RDKit for Tanimoto
    if ! "$PYTHON" -c "from rdkit import Chem" 2>/dev/null; then
        echo "WARNING: RDKit not available — skipping Tanimoto job."
        echo "         Install: conda install -n drugdb -c conda-forge rdkit"
    else
        JOB3=$(sbatch --parsable \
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

        echo "Submitted job 3 (tanimoto):         JOBID=${JOB3}"
        echo "  Depends on: ${JOB1} (afterok)"
        echo "  Log: ${SCRIPTS}/tanimoto_${JOB3}.log"
        echo ""
    fi
else
    echo "Skipping Tanimoto job (--no-tanimoto)"
    echo ""
fi

# ---- Monitoring -------------------------------------------------------------

echo "=== Monitor with ==="
echo "  squeue -u \$USER"
echo "  tail -f ${SCRIPTS}/dgidb_inchikey_${JOB1}.log"
echo "  tail -f ${SCRIPTS}/target_sim_${JOB2}.log"
echo ""
echo "=== Cancel all jobs ==="
CANCEL_CMD="scancel ${JOB1} ${JOB2}"
if [[ "$NO_TANIMOTO" == "false" ]] && [[ -n "${JOB3:-}" ]]; then
    CANCEL_CMD+=" ${JOB3}"
fi
echo "  $CANCEL_CMD"
echo ""
echo "=== Validate results after completion ==="
cat << 'QUERY'
  sqlite3 ~/bigdata/drug_discovery_db/chembl_extended.db << 'EOF'
  -- DGIdb drug matching summary
  SELECT 'DRUG MATCHING' AS section, match_method, COUNT(*) AS n
  FROM cross_dataset_drug_map WHERE source_db='DGIdb'
  GROUP BY match_method ORDER BY n DESC;

  -- Target mapping validation summary
  SELECT 'TARGET VALIDATION' AS section, source_db, sequence_verdict, COUNT(*) AS n
  FROM cross_dataset_target_map
  GROUP BY source_db, sequence_verdict ORDER BY source_db, n DESC;
EOF
QUERY
