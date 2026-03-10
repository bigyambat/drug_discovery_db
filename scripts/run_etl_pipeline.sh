#!/bin/bash
#SBATCH --job-name=drugdb_etl
#SBATCH --time=08:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --output=etl_pipeline_%j.log
#SBATCH --error=etl_pipeline_%j.err

# Load anaconda module and activate conda environment
module load anaconda/2021.11-py39_0
eval "$(conda shell.bash hook)"
conda activate drugdb

# Set working directory
export DRUGDB_DIR=~/bigdata/drug_discovery_db
cd ${DRUGDB_DIR}

echo "=== Starting ETL Pipeline ==="
echo "Date: $(date)"
echo "Working directory: $(pwd)"
echo "Database: ${DRUGDB_DIR}/chembl_extended.db"

# 1. Create extension tables
echo ""
echo "=== Step 1: Creating extension tables ==="
sqlite3 chembl_extended.db < scripts/create_extension_tables.sql
if [ $? -ne 0 ]; then echo "ERROR: Failed to create tables"; exit 1; fi

# 2. Import DGIdb
echo ""
echo "=== Step 2: Importing DGIdb ==="
python3 scripts/import_dgidb.py
if [ $? -ne 0 ]; then echo "ERROR: DGIdb import failed"; exit 1; fi

# 3. Check PubChem mapping status (optional)
echo ""
echo "=== Step 3: Checking compound mappings ==="
python3 scripts/build_pubchem_mapping.py
if [ $? -ne 0 ]; then echo "WARNING: PubChem mapping check had issues"; fi

# 4. Import TTD (uses P1-01, P1-02, P1-03, P1-05, P1-06)
echo ""
echo "=== Step 4: Importing TTD ==="
python3 scripts/import_ttd.py
if [ $? -ne 0 ]; then echo "ERROR: TTD import failed"; exit 1; fi

# 5. Create views
echo ""
echo "=== Step 5: Creating unified views ==="
sqlite3 chembl_extended.db < scripts/create_views.sql
if [ $? -ne 0 ]; then echo "ERROR: View creation failed"; exit 1; fi

# 6. Run validation
echo ""
echo "=== Step 6: Running validation ==="
sqlite3 chembl_extended.db < scripts/validate_database.sql

echo ""
echo "=== ETL Pipeline Complete ==="
echo "Date: $(date)"
