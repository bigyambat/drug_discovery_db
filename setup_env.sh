#!/bin/bash
# Source this file before working: source ~/bigdata/drug_discovery_db/setup_env.sh

# Load anaconda module and activate environment
module load anaconda/2021.11-py39_0
conda activate drugdb

# Set paths
export DRUGDB_DIR=~/bigdata/drug_discovery_db

# Verify
echo "========================================"
echo "Drug Discovery Database Environment"
echo "========================================"
echo "Python: $(which python) ($(python --version 2>&1))"
echo "SQLite: $(which sqlite3) ($(sqlite3 --version 2>&1 | head -1))"
echo "Conda env: $CONDA_DEFAULT_ENV"
echo "Working directory: $DRUGDB_DIR"
echo "========================================"
