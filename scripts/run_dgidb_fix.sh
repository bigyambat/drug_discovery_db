#!/bin/bash
#SBATCH --job-name=dgidb_fix
#SBATCH --time=04:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --output=dgidb_fix_%j.log
#SBATCH --error=dgidb_fix_%j.err

module load anaconda/2021.11-py39_0
eval "$(conda shell.bash hook)"
conda activate drugdb

export DRUGDB_DIR=~/bigdata/drug_discovery_db
cd ${DRUGDB_DIR}

echo "=== DGIdb Mapping Fix ==="
echo "Date: $(/bin/date)"

# Clear old (broken) DGIdb data first
echo "Clearing old DGIdb tables..."
sqlite3 chembl_extended.db << 'CLEANUP'
DELETE FROM dgidb_interaction_sources;
DELETE FROM dgidb_interaction_types;
DELETE FROM dgidb_interactions;
DELETE FROM dgidb_gene_categories;
DELETE FROM dgidb_drugs;
DELETE FROM dgidb_drug_aliases;
DELETE FROM dgidb_genes;
DELETE FROM import_metadata WHERE source_db = 'DGIdb';
CLEANUP
echo "DGIdb tables cleared."

# Download gene symbol mapping if not already present
if [ ! -f downloads/uniprot_gene_to_accession.tsv ]; then
    echo "Downloading gene symbol mapping..."
    wget -q -O downloads/uniprot_gene_to_accession.tsv.gz \
      "https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession%2Cgene_primary&query=%28organism_id%3A9606%29&compressed=true"
    gunzip -f downloads/uniprot_gene_to_accession.tsv.gz
fi

python3 scripts/import_dgidb.py
if [ $? -ne 0 ]; then echo "ERROR: DGIdb import failed"; exit 1; fi

sqlite3 chembl_extended.db < scripts/create_views.sql

echo ""
echo "=== Quick Validation ==="
sqlite3 -header -column chembl_extended.db << 'VALIDATE'
SELECT 'DGIdb drugs' AS metric, COUNT(*) AS total,
       SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END) AS mapped,
       ROUND(100.0 * SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 1) AS pct
FROM dgidb_drugs;

SELECT 'DGIdb genes' AS metric, COUNT(*) AS total,
       SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END) AS mapped,
       ROUND(100.0 * SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 1) AS pct
FROM dgidb_genes;

SELECT 'Interaction types' AS tbl, COUNT(*) AS rows FROM dgidb_interaction_types;
SELECT 'Non-empty categories' AS tbl, COUNT(*) AS rows FROM dgidb_gene_categories WHERE category IS NOT NULL AND category != '';
SELECT source, COUNT(*) AS interactions FROM unified_drug_targets GROUP BY source;
VALIDATE

echo ""
echo "=== Done at $(/bin/date) ==="
