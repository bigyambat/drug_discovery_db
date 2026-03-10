# Drug Discovery Database Implementation Guide

Based on your PRD, here are the step-by-step instructions to build this database on another machine.

---

## HPC Quick Reference

**This guide is customized for Skylark HPC (SLURM scheduler).**

### Your System Summary
- **Cluster**: Skylark
- **Scheduler**: SLURM
- **Python/Conda**: `module load anaconda/2021.11-py39_0` (conda 24.11.0)
- **SQLite**: Install via conda (no module available)
- **R**: Install via conda (no module available)
- **Storage**: `~/bigdata/` directory

### Key Differences from Standard Installation

| Standard | HPC Alternative |
|----------|-----------------|
| `sudo apt-get install` | `mamba install` or `module load` |
| Install to `/usr/local` | Install to `~/local` or `~/miniforge3` |
| Store data in `~/` | Store in `$SCRATCH` (larger quota) |
| Run long commands directly | Submit via `sbatch` (SLURM) or `qsub` (PBS) |
| `pip install package` | `pip install --user package` or use conda |

### Common HPC Scheduler Commands

| Action | SLURM | PBS/Torque |
|--------|-------|------------|
| Submit job | `sbatch script.sh` | `qsub script.pbs` |
| Check queue | `squeue -u $USER` | `qstat -u $USER` |
| Cancel job | `scancel JOBID` | `qdel JOBID` |
| Interactive session | `srun --pty bash` | `qsub -I` |

### Required Disk Space

- **Download + extraction**: ~30GB
- **Final database + indexes**: ~30GB
- **Temporary working space**: ~5GB
- **Total recommended**: **~70GB** (use scratch filesystem)

---

## Phase 1: Environment Setup (HPC - No Sudo Required)

### Your HPC System: Skylark (SLURM)

Based on your available modules, here's the setup tailored for your system:

**Available**: `anaconda/2021.11-py39_0` (includes conda 24.11.0)
**Not available as modules**: standalone sqlite, standalone R

### 1.1 Setup Using Anaconda Module (Recommended for Your System)

```bash
# Step 1: Load the anaconda module
module load anaconda/2021.11-py39_0

# Step 2: Create a conda environment with all required packages
conda create -n drugdb python=3.11 sqlite pandas requests tqdm -c conda-forge -y

# Step 3: Activate the environment
conda activate drugdb

# Step 4: Verify installations
which python       # Should show path in your conda env
which sqlite3      # Should show conda's sqlite3
python --version   # Should show 3.11.x
sqlite3 --version  # Should show SQLite version

# Step 5: (Optional) Install R if you need drugTargetInteractions integration
conda install -n drugdb r-base r-rsqlite r-dbi r-data.table -c conda-forge -y
conda activate drugdb  # Reactivate to get R in path

# Step 6: (Optional) Install R Bioconductor packages
R -e 'if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos="https://cloud.r-project.org"); BiocManager::install("drugTargetInteractions")'
```

### 1.2 Alternative: Install Miniforge for Latest Packages

If the anaconda module's packages are too old:

```bash
cd ~
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p ~/miniforge3
~/miniforge3/bin/conda init bash
source ~/.bashrc
mamba create -n drugdb python=3.11 sqlite pandas requests tqdm -y
mamba activate drugdb
# Optional: Add R
mamba install r-base r-rsqlite r-dbi r-data.table -y
```

### 1.3 Create Project Directory Structure

```bash
ls -la ~/bigdata/
mkdir -p ~/bigdata/drug_discovery_db/{downloads,scripts,logs}
export DRUGDB_DIR=~/bigdata/drug_discovery_db
cd ${DRUGDB_DIR}
df -h ~/bigdata/
```

### 1.4 Create Setup Script

Create `~/bigdata/drug_discovery_db/setup_env.sh`:

```bash
#!/bin/bash
# Source this file before working: source ~/bigdata/drug_discovery_db/setup_env.sh

# Load anaconda module and initialize conda for this shell
module load anaconda/2021.11-py39_0
eval "$(conda shell.bash hook)"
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
```

Make it executable and test:

```bash
chmod +x ~/bigdata/drug_discovery_db/setup_env.sh
source ~/bigdata/drug_discovery_db/setup_env.sh
```

### 1.5 Verify Everything Works

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
python -c "import sqlite3; import pandas; print('Python OK')"
sqlite3 --version
sqlite3 /tmp/test.db "CREATE TABLE test(id INT); INSERT INTO test VALUES(1); SELECT * FROM test;"
rm /tmp/test.db
echo "All checks passed!"
```

---

## Phase 2: Download Data Sources (HPC Considerations)

**Important HPC Notes:**
- Use scratch/work filesystem for large files (not home directory - often has quotas)
- Login nodes may have time limits - use `screen`/`tmux` or submit as a job
- Use `wget -c` to resume interrupted downloads

### 2.1 Download ChEMBL 36 SQLite Database (~25GB)

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
cd ${DRUGDB_DIR}/downloads

# Option A: Direct download using screen/tmux
screen -S download
wget -c ftp://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_36_sqlite.tar.gz
# Ctrl+A, D to detach; screen -r download to reattach

# Option B: Submit as SLURM job (recommended)
cat > ${DRUGDB_DIR}/scripts/download_chembl.sh << 'EOF'
#!/bin/bash
#SBATCH --job-name=download_chembl
#SBATCH --time=04:00:00
#SBATCH --mem=4G
#SBATCH --output=download_%j.log
#SBATCH --error=download_%j.err

cd ~/bigdata/drug_discovery_db/downloads
echo "Starting download at $(/bin/date)"
wget -c ftp://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_36_sqlite.tar.gz
echo "Download complete at $(/bin/date)"
echo "File size: $(ls -lh chembl_36_sqlite.tar.gz)"
EOF

sbatch ${DRUGDB_DIR}/scripts/download_chembl.sh
squeue -u $USER

# Option C: If FTP is blocked, try HTTPS
# wget -c https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/chembl_36_sqlite.tar.gz

# After download completes, extract
cat > ${DRUGDB_DIR}/scripts/extract_chembl.sh << 'EOF'
#!/bin/bash
#SBATCH --job-name=extract_chembl
#SBATCH --time=01:00:00
#SBATCH --mem=4G
#SBATCH --output=extract_%j.log

cd ~/bigdata/drug_discovery_db/downloads
echo "Extracting at $(/bin/date)"
tar -xzvf chembl_36_sqlite.tar.gz
mv chembl_36/chembl_36.db ../chembl_extended.db
echo "Done at $(/bin/date)"
ls -lh ../chembl_extended.db
EOF

sbatch ${DRUGDB_DIR}/scripts/extract_chembl.sh

# Verify
source ~/bigdata/drug_discovery_db/setup_env.sh
ls -lh ${DRUGDB_DIR}/chembl_extended.db  # Should be ~25GB
sqlite3 ${DRUGDB_DIR}/chembl_extended.db "SELECT COUNT(*) FROM molecule_dictionary;"  # ~2.8M
```

### 2.2 Check Disk Space (Important!)

```bash
df -h ~/bigdata/
du -sh ~/bigdata/*

# You need ~70GB free space
FREE_SPACE=$(df -BG ~/bigdata/ | tail -1 | awk '{print $4}' | tr -d 'G')
echo "Free space in bigdata: ${FREE_SPACE}GB"
if [ "$FREE_SPACE" -lt 70 ]; then
    echo "WARNING: Less than 70GB free."
fi
```

### 2.3 Download DGIdb Data

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
cd ${DRUGDB_DIR}/downloads

# DGIdb files are small - can download directly
wget -c https://dgidb.org/data/latest/interactions.tsv -O dgidb_interactions.tsv
wget -c https://dgidb.org/data/latest/genes.tsv -O dgidb_genes.tsv
wget -c https://dgidb.org/data/latest/drugs.tsv -O dgidb_drugs.tsv
wget -c https://dgidb.org/data/latest/categories.tsv -O dgidb_categories.tsv

# Verify downloads
wc -l dgidb_*.tsv

# Check column names (important for debugging import issues)
echo "--- interactions.tsv columns ---"
head -1 dgidb_interactions.tsv | tr '\t' '\n' | cat -n
echo "--- drugs.tsv columns ---"
head -1 dgidb_drugs.tsv | tr '\t' '\n' | cat -n
echo "--- genes.tsv columns ---"
head -1 dgidb_genes.tsv | tr '\t' '\n' | cat -n
echo "--- categories.tsv columns ---"
head -1 dgidb_categories.tsv | tr '\t' '\n' | cat -n

# Download UniProt gene symbol -> accession mapping (~8MB)
# REQUIRED: DGIdb stores gene symbols (EGFR, BRAF), ChEMBL stores UniProt accessions (P00533, P15056)
# This file bridges gene symbols to accessions for DGIdb gene-to-tid mapping
wget -q -O uniprot_gene_to_accession.tsv.gz \
  "https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession%2Cgene_primary&query=%28organism_id%3A9606%29&compressed=true"
gunzip -f uniprot_gene_to_accession.tsv.gz
echo "Gene symbol mapping: $(wc -l < uniprot_gene_to_accession.tsv) entries"
head -3 uniprot_gene_to_accession.tsv
# Expected: Entry  Gene Names (primary)
#           P00533 EGFR
#           P15056 BRAF
```

### 2.4 Download TTD Data

```bash
cd ${DRUGDB_DIR}/downloads

# TTD website: https://ttd.idrblab.cn/full-data-download
# TTD File Format: 3-column tab-separated key-value pairs
#   Column 0: Record ID (e.g., T12345 for targets, D0ABC1 for drugs)
#   Column 1: Field key (e.g., TARGNAME, DRUGINFO, UNIPROID)
#   Column 2: Field value
#
# IMPORTANT: Drug-target relationships are embedded in P1-01 via DRUGINFO lines
# under each target record. There is NO separate drug-target mapping file.

# Target data (includes drug-target relationships via DRUGINFO lines)
wget -c https://ttd.idrblab.cn/files/download/P1-01-TTD_target_download.txt

# Drug data
wget -c https://ttd.idrblab.cn/files/download/P1-02-TTD_drug_download.txt

# Cross-matching IDs (PubChem, ChEBI - NO ChEMBL IDs)
wget -c https://ttd.idrblab.cn/files/download/P1-03-TTD_crossmatching.txt

# Drug synonyms (optional)
wget -c https://ttd.idrblab.cn/files/download/P1-04-Drug_synonyms.txt

# Drug-disease mapping (uses FLAT format, not 3-col)
wget -c https://ttd.idrblab.cn/files/download/P1-05-Drug_disease.txt

# Target-disease mapping
wget -c https://ttd.idrblab.cn/files/download/P1-06-Target_disease.txt

# Download UniProt human entry-name-to-accession mapping (~8MB)
# REQUIRED: TTD stores entry names (FGFR1_HUMAN), ChEMBL stores accessions (P11362)
wget -q -O uniprot_human_idmapping.tsv.gz \
  "https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession%2Cid&query=%28organism_id%3A9606%29&compressed=true"
gunzip -f uniprot_human_idmapping.tsv.gz
echo "UniProt mapping: $(wc -l < uniprot_human_idmapping.tsv) entries"
head -3 uniprot_human_idmapping.tsv

# Verify downloads
ls -lh P1-*.txt uniprot_human_idmapping.tsv
head -50 P1-01-TTD_target_download.txt
```

### 2.5 Download Aging Databases (Optional)

```bash
cd ${DRUGDB_DIR}/downloads
wget -c https://genomics.senescence.info/genes/human_genes.zip
unzip -o human_genes.zip
wget -c https://genomics.senescence.info/drugs/dataset.zip -O drugage.zip
unzip -o drugage.zip
```

---

## Phase 3: Create Extension Tables

### 3.1 Create SQL Schema File

Create `~/bigdata/drug_discovery_db/scripts/create_extension_tables.sql`:

```sql
-- ============================================
-- TTD INTEGRATION TABLES
-- ============================================

CREATE TABLE IF NOT EXISTS ttd_targets (
    ttd_target_id TEXT PRIMARY KEY,
    target_name TEXT,
    target_type TEXT,
    biochemical_class TEXT,
    uniprot_id TEXT,
    tid INTEGER REFERENCES target_dictionary(tid),
    druggability_score REAL,
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_ttd_tid ON ttd_targets(tid);
CREATE INDEX IF NOT EXISTS idx_ttd_uniprot ON ttd_targets(uniprot_id);

CREATE TABLE IF NOT EXISTS ttd_drugs (
    ttd_drug_id TEXT PRIMARY KEY,
    drug_name TEXT,
    cas_number TEXT,
    pubchem_cid INTEGER,
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    highest_clinical_status TEXT,
    therapeutic_class TEXT,
    company TEXT,
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_ttd_drugs_molregno ON ttd_drugs(molregno);
CREATE INDEX IF NOT EXISTS idx_ttd_drugs_pubchem ON ttd_drugs(pubchem_cid);

CREATE TABLE IF NOT EXISTS ttd_drug_target_mapping (
    ttd_drug_id TEXT REFERENCES ttd_drugs(ttd_drug_id),
    ttd_target_id TEXT REFERENCES ttd_targets(ttd_target_id),
    mechanism_of_action TEXT,
    activity_type TEXT,
    activity_value TEXT,
    PRIMARY KEY (ttd_drug_id, ttd_target_id)
);

CREATE TABLE IF NOT EXISTS ttd_diseases (
    ttd_target_id TEXT REFERENCES ttd_targets(ttd_target_id),
    icd11_code TEXT,
    disease_name TEXT,
    therapeutic_area TEXT
);
CREATE INDEX IF NOT EXISTS idx_ttd_diseases_target ON ttd_diseases(ttd_target_id);

-- ============================================
-- DGIdb INTEGRATION TABLES
-- ============================================

CREATE TABLE IF NOT EXISTS dgidb_genes (
    dgidb_gene_id TEXT PRIMARY KEY,
    gene_symbol TEXT,
    entrez_id INTEGER,
    ensembl_id TEXT,
    gene_name TEXT,
    tid INTEGER REFERENCES target_dictionary(tid),
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_dgidb_genes_tid ON dgidb_genes(tid);
CREATE INDEX IF NOT EXISTS idx_dgidb_genes_entrez ON dgidb_genes(entrez_id);
CREATE INDEX IF NOT EXISTS idx_dgidb_genes_symbol ON dgidb_genes(gene_symbol);

CREATE TABLE IF NOT EXISTS dgidb_gene_categories (
    dgidb_gene_id TEXT REFERENCES dgidb_genes(dgidb_gene_id),
    category TEXT,
    source TEXT,
    PRIMARY KEY (dgidb_gene_id, category)
);

CREATE TABLE IF NOT EXISTS dgidb_drugs (
    dgidb_drug_id TEXT PRIMARY KEY,
    drug_name TEXT,
    chembl_id TEXT,
    concept_id TEXT,
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    approval_status TEXT,
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_dgidb_drugs_molregno ON dgidb_drugs(molregno);
CREATE INDEX IF NOT EXISTS idx_dgidb_drugs_chembl ON dgidb_drugs(chembl_id);

CREATE TABLE IF NOT EXISTS dgidb_drug_aliases (
    dgidb_drug_id TEXT REFERENCES dgidb_drugs(dgidb_drug_id),
    alias TEXT,
    PRIMARY KEY (dgidb_drug_id, alias)
);

CREATE TABLE IF NOT EXISTS dgidb_interactions (
    interaction_id INTEGER PRIMARY KEY AUTOINCREMENT,
    dgidb_gene_id TEXT REFERENCES dgidb_genes(dgidb_gene_id),
    dgidb_drug_id TEXT REFERENCES dgidb_drugs(dgidb_drug_id),
    interaction_score REAL,
    source_count INTEGER,
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_dgidb_interactions_gene ON dgidb_interactions(dgidb_gene_id);
CREATE INDEX IF NOT EXISTS idx_dgidb_interactions_drug ON dgidb_interactions(dgidb_drug_id);

CREATE TABLE IF NOT EXISTS dgidb_interaction_types (
    interaction_id INTEGER REFERENCES dgidb_interactions(interaction_id),
    interaction_type TEXT,
    directionality TEXT,
    PRIMARY KEY (interaction_id, interaction_type)
);

CREATE TABLE IF NOT EXISTS dgidb_interaction_sources (
    interaction_id INTEGER REFERENCES dgidb_interactions(interaction_id),
    source_db TEXT,
    source_trust_level TEXT,
    pmid TEXT,
    PRIMARY KEY (interaction_id, source_db)
);

-- ============================================
-- CROSS-REFERENCE TABLES
-- ============================================

CREATE TABLE IF NOT EXISTS compound_xrefs (
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    source_db TEXT,
    source_id TEXT,
    confidence TEXT,
    PRIMARY KEY (molregno, source_db, source_id)
);
CREATE INDEX IF NOT EXISTS idx_xrefs_source ON compound_xrefs(source_db, source_id);

CREATE TABLE IF NOT EXISTS target_xrefs (
    tid INTEGER REFERENCES target_dictionary(tid),
    source_db TEXT,
    source_id TEXT,
    PRIMARY KEY (tid, source_db, source_id)
);
CREATE INDEX IF NOT EXISTS idx_target_xrefs_source ON target_xrefs(source_db, source_id);

-- ============================================
-- AGING-SPECIFIC TABLES (OPTIONAL)
-- ============================================

CREATE TABLE IF NOT EXISTS aging_pathways (
    pathway_id INTEGER PRIMARY KEY,
    pathway_name TEXT,
    pathway_source TEXT,
    external_id TEXT
);

CREATE TABLE IF NOT EXISTS target_aging_annotation (
    tid INTEGER REFERENCES target_dictionary(tid),
    pathway_id INTEGER REFERENCES aging_pathways(pathway_id),
    annotation_source TEXT,
    evidence_type TEXT,
    PRIMARY KEY (tid, pathway_id)
);

CREATE TABLE IF NOT EXISTS compound_aging_annotation (
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    aging_relevance_score REAL,
    senolytic INTEGER,
    geroprotector INTEGER,
    annotation_source TEXT,
    PRIMARY KEY (molregno)
);

-- ============================================
-- VERSION TRACKING TABLE
-- ============================================

CREATE TABLE IF NOT EXISTS import_metadata (
    source_db TEXT PRIMARY KEY,
    version TEXT,
    import_date DATE,
    record_count INTEGER,
    notes TEXT
);
```

### 3.2 Execute Schema Creation

```bash
cd ~/bigdata/drug_discovery_db
sqlite3 chembl_extended.db < scripts/create_extension_tables.sql
```

---

<!-- CONTINUED IN NEXT SECTION: Phase 4 ETL Scripts -->

## Phase 4: ETL Scripts

### 4.1 Create DGIdb Import Script (v2 - Fixed)

Create `~/bigdata/drug_discovery_db/scripts/import_dgidb.py`:

> **v2 Fixes over v1:**
> 1. Multi-strategy drug-to-ChEMBL mapping (ChEMBL ID extraction + name matching + normalized names)
> 2. Gene symbol → tid mapping via UniProt gene symbol → accession → ChEMBL tid
> 3. Auto-detect TSV column names (handles DGIdb version differences)
> 4. Uses `drug_name` (not `drug_claim_name`) as join key between drugs/interactions
>    (`drug_claim_name` differs between drugs.tsv and interactions.tsv, causing 0 joins)
> 5. Proper interaction_types parsing with column auto-detection
> 6. Proper gene_categories parsing with column auto-detection

```python
#!/usr/bin/env python3
"""
Import DGIdb data into ChEMBL extension tables (v2 - fixed).

IMPORTANT NOTES:
  - DGIdb 5.0 does NOT have a 'drug_chembl_id' column.
  - Drug-to-ChEMBL mapping uses 6 strategies (see match_drug_to_molregno).
  - DGIdb TSV files may have HTML prepended - handled automatically.
  - drug_claim_name differs between drugs.tsv and interactions.tsv,
    so we use drug_name as the canonical join key.
"""

import sqlite3
import pandas as pd
import io
import re
from datetime import date
from collections import defaultdict
import os

# =====================================================================
# CONFIGURATION
# =====================================================================

DRUGDB_DIR = os.environ.get('DRUGDB_DIR', os.path.expanduser("~/bigdata/drug_discovery_db"))
DB_PATH = os.path.join(DRUGDB_DIR, "chembl_extended.db")
DOWNLOADS = os.path.join(DRUGDB_DIR, "downloads")
DGIDB_VERSION = "5.0-2024"

print(f"Database path: {DB_PATH}")
print(f"Downloads path: {DOWNLOADS}")


# =====================================================================
# KNOWN DGIdb 5.0 COLUMN HEADERS (fallback when header is lost)
# =====================================================================
# DGIdb TSV downloads often have the TSV header on line 1, then the
# React SPA HTML injected from line 2, with data resuming after </html>.
# The old stripping logic (strip everything up to </html>) loses the header.
# These known headers are used as fallback when the header cannot be recovered.

DGIDB_KNOWN_HEADERS = {
    'dgidb_drugs.tsv': [
        'concept_id', 'drug_name', 'approved', 'immunotherapy',
        'anti_neoplastic', 'source_db_name', 'source_db_version'
    ],
    'dgidb_genes.tsv': [
        'gene_claim_name', 'gene_name', 'entrez_id',
        'source_db_name', 'source_db_version'
    ],
    'dgidb_interactions.tsv': [
        'entrez_id', 'gene_name', 'interaction_claim_source',
        'source_db_version', 'interaction_types', 'interaction_group_score',
        'drug_claim_name', 'drug_concept_id', 'drug_name',
        'approved', 'immunotherapy', 'anti_neoplastic'
    ],
    'dgidb_categories.tsv': [
        'gene_claim_name', 'gene_name', 'entrez_id',
        'category', 'source_db_name', 'source_db_version'
    ],
}

# Column names we recognize as valid DGIdb headers (not data values)
KNOWN_COL_NAMES = {
    'concept_id', 'drug_name', 'gene_name', 'gene_claim_name',
    'drug_claim_name', 'entrez_id', 'interaction_types',
    'interaction_claim_source', 'category', 'source_db_name',
    'approved', 'interaction_group_score', 'drug_concept_id',
    'source_db_version', 'immunotherapy', 'anti_neoplastic',
}

# =====================================================================
# UTILITY FUNCTIONS
# =====================================================================

def read_dgidb_tsv(filepath):
    """
    Read DGIdb TSV file, handling HTML contamination.

    DGIdb downloads via wget often produce files with this structure:
      Line 1:  TSV header (column names)
      Line 2+: <!doctype html>..React SPA...</html>
      After </html>: TSV data rows

    The old fix (strip everything up to </html>) LOSES the header on line 1.
    This version:
      1. Finds the HTML block boundaries (<!doctype to </html>)
      2. Keeps content BEFORE HTML (the header) and AFTER HTML (the data)
      3. If no header recovered, applies known DGIdb column names as fallback
    """
    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()

    basename = os.path.basename(filepath)
    content_lower = content.lower()

    if '</html>' in content_lower:
        # Find where the HTML block starts
        html_start = -1
        for marker in ['<!doctype', '<html']:
            pos = content_lower.find(marker)
            if pos >= 0:
                html_start = pos
                break

        # Find where the HTML block ends (use LAST </html> in case of nesting)
        html_end = content_lower.rfind('</html>') + len('</html>')

        if html_start > 0:
            # Header exists BEFORE the HTML block - recover it
            header = content[:html_start].strip()
            data = content[html_end:].strip()
            if header and data:
                content = header + '\n' + data
                print(f"  NOTE: Stripped HTML block, recovered header from {basename}")
            elif data:
                content = data
                print(f"  WARNING: No header before HTML in {basename}")
            # else: no data after HTML, use original content
        else:
            # HTML starts at beginning - header was NOT before the HTML
            data = content[html_end:].strip()
            content = data if data else content
            print(f"  NOTE: Stripped HTML from {basename} (no header before HTML)")

    # Parse as TSV
    df = pd.read_csv(io.StringIO(content), sep='\t', dtype=str)
    df.columns = [c.strip() for c in df.columns]

    # Check if "column names" are actually data values (header was lost)
    has_real_header = any(col.lower() in KNOWN_COL_NAMES for col in df.columns)

    if not has_real_header:
        known_headers = DGIDB_KNOWN_HEADERS.get(basename)
        if known_headers and len(df.columns) == len(known_headers):
            # Current "header" is actually the first data row - recover it
            first_row = pd.DataFrame([df.columns.tolist()], columns=known_headers)
            df.columns = known_headers
            df = pd.concat([first_row, df], ignore_index=True)
            print(f"  NOTE: Applied known headers ({len(known_headers)} cols) for {basename}")
        elif known_headers:
            print(f"  WARNING: Column count mismatch in {basename}: "
                  f"got {len(df.columns)}, expected {len(known_headers)}")
            print(f"    Current columns: {list(df.columns)}")
            print(f"    Expected headers: {known_headers}")
            print(f"    File may be severely corrupted or a different version.")
            print(f"    Downstream code will attempt best-effort or fallback parse.")
        else:
            print(f"  WARNING: No known headers for {basename}, columns may be wrong")

    return df


def find_column(df, candidates, required=False, context=""):
    """
    Find a column in a DataFrame by trying multiple candidate names (case-insensitive).
    Returns the actual column name found, or None.
    """
    col_map = {c.lower(): c for c in df.columns}
    for candidate in candidates:
        if candidate.lower() in col_map:
            return col_map[candidate.lower()]
    if required:
        print(f"  ERROR: Could not find column for {context}.")
        print(f"    Tried: {candidates}")
        print(f"    Available: {list(df.columns)}")
    return None


def normalize_drug_name(name):
    """
    Normalize drug name for fuzzy matching.
    Strips common salt forms, parenthetical qualifiers, and extra whitespace.
    """
    if not name:
        return ''
    name = str(name).lower().strip()

    # Remove common salt/ester suffixes
    for suffix in [
        ' hydrochloride', ' dihydrochloride', ' trihydrochloride',
        ' hcl', ' sodium', ' potassium', ' calcium', ' magnesium',
        ' mesylate', ' mesilate', ' besylate', ' besilate', ' tosylate',
        ' maleate', ' fumarate', ' tartrate', ' citrate', ' acetate',
        ' sulfate', ' sulphate', ' phosphate', ' succinate', ' lactate',
        ' bromide', ' chloride', ' iodide', ' nitrate',
        ' monohydrate', ' dihydrate', ' trihydrate', ' anhydrous',
        ' hemisulfate', ' hemifumarate', ' ditosylate', ' dimaleate',
        ' decanoate', ' enanthate', ' propionate', ' valerate',
    ]:
        if name.endswith(suffix):
            name = name[:-len(suffix)].strip()
            break  # Only strip one suffix

    # Remove parenthetical qualifiers: "(+)-", "(R)-", "(base)", etc.
    name = re.sub(r'\s*\([^)]*\)\s*', ' ', name).strip()

    # Normalize whitespace
    name = re.sub(r'\s+', ' ', name)

    return name


# =====================================================================
# MAPPING BUILDERS
# =====================================================================

def get_chembl_id_to_molregno(conn):
    """Build ChEMBL ID -> molregno mapping."""
    query = "SELECT chembl_id, molregno FROM molecule_dictionary WHERE chembl_id IS NOT NULL"
    df = pd.read_sql_query(query, conn)
    mapping = dict(zip(df['chembl_id'], df['molregno']))
    print(f"  ChEMBL ID -> molregno: {len(mapping)} entries")
    return mapping


def get_drug_name_to_molregno(conn):
    """
    Build drug name -> molregno mapping from ChEMBL.
    Includes pref_name, synonyms, and normalized forms of both.
    """
    # Primary: pref_name from molecule_dictionary
    query = """
        SELECT pref_name, molregno
        FROM molecule_dictionary
        WHERE pref_name IS NOT NULL
    """
    df = pd.read_sql_query(query, conn)
    name_map = {}

    # Add exact lowercase matches
    for _, row in df.iterrows():
        key = str(row['pref_name']).lower().strip()
        if key:
            name_map[key] = row['molregno']

    # Add normalized versions
    for _, row in df.iterrows():
        normalized = normalize_drug_name(str(row['pref_name']))
        if normalized and normalized not in name_map:
            name_map[normalized] = row['molregno']

    print(f"  ChEMBL pref_name entries (with normalized): {len(name_map)}")

    # Also include synonyms
    try:
        query_syn = """
            SELECT synonyms, molregno
            FROM molecule_synonyms
            WHERE synonyms IS NOT NULL
        """
        df_syn = pd.read_sql_query(query_syn, conn)
        syn_added = 0
        for _, row in df_syn.iterrows():
            key = str(row['synonyms']).lower().strip()
            if key and key not in name_map:
                name_map[key] = row['molregno']
                syn_added += 1
            normalized = normalize_drug_name(str(row['synonyms']))
            if normalized and normalized not in name_map:
                name_map[normalized] = row['molregno']
                syn_added += 1
        print(f"  ChEMBL synonym entries added (with normalized): {syn_added}")
    except Exception as e:
        print(f"  NOTE: molecule_synonyms not available ({e}), using pref_name only")

    print(f"  Total name -> molregno mappings: {len(name_map)}")
    return name_map


def get_gene_symbol_to_tid(conn):
    """
    Build gene symbol -> ChEMBL tid mapping.

    Strategy:
      1. Load gene_symbol -> UniProt accession from downloaded mapping file
      2. Load UniProt accession -> tid from ChEMBL component_sequences
      3. Combine: gene_symbol -> accession -> tid
    """
    # Step 1: accession -> tid from ChEMBL
    query = """
        SELECT DISTINCT cs.accession, td.tid
        FROM component_sequences cs
        JOIN target_components tc ON cs.component_id = tc.component_id
        JOIN target_dictionary td ON tc.tid = td.tid
        WHERE cs.accession IS NOT NULL
    """
    df = pd.read_sql_query(query, conn)
    acc_to_tid = dict(zip(df['accession'], df['tid']))
    print(f"  ChEMBL accession -> tid: {len(acc_to_tid)} mappings")

    # Step 2: gene_symbol -> accession from UniProt mapping file
    mapping_file = os.path.join(DOWNLOADS, "uniprot_gene_to_accession.tsv")
    if not os.path.exists(mapping_file):
        print("  WARNING: uniprot_gene_to_accession.tsv not found!")
        print("  Download it with:")
        print('    wget -O downloads/uniprot_gene_to_accession.tsv.gz \\')
        print('      "https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession%2Cgene_primary&query=%28organism_id%3A9606%29&compressed=true"')
        print("    gunzip downloads/uniprot_gene_to_accession.tsv.gz")
        return {}

    gene_to_acc = {}
    with open(mapping_file, 'r') as f:
        header = f.readline()  # Skip header
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                accession = parts[0].strip()    # e.g., P00533
                gene_symbol = parts[1].strip()  # e.g., EGFR
                if gene_symbol and accession:
                    if gene_symbol not in gene_to_acc:
                        gene_to_acc[gene_symbol] = accession
    print(f"  UniProt gene_symbol -> accession: {len(gene_to_acc)} mappings")

    # Step 3: Combine gene_symbol -> tid
    combined = {}
    mapped = 0
    for gene_symbol, accession in gene_to_acc.items():
        if accession in acc_to_tid:
            combined[gene_symbol] = acc_to_tid[accession]
            mapped += 1
    print(f"  Gene symbols resolved to tid: {mapped}")
    return combined


# =====================================================================
# DRUG MATCHING ENGINE
# =====================================================================

def match_drug_to_molregno(drug_name, drug_claim_name, chembl_id_map, name_map):
    """
    Try multiple strategies to map a DGIdb drug to a ChEMBL molregno.

    Returns: (molregno, match_method) or (None, None)

    Strategies (in order of reliability):
      1. ChEMBL ID extraction from drug_claim_name (e.g., "CHEMBL25")
      2. ChEMBL ID extraction from drug_name
      3. Exact drug_name match against ChEMBL pref_name + synonyms
      4. Exact drug_claim_name match against ChEMBL pref_name + synonyms
      5. Normalized drug_name match (strip salt forms, etc.)
      6. Normalized drug_claim_name match
    """
    # Strategy 1: ChEMBL ID in drug_claim_name
    if drug_claim_name and str(drug_claim_name).strip().upper().startswith('CHEMBL'):
        chembl_id = str(drug_claim_name).strip().upper()
        if chembl_id in chembl_id_map:
            return chembl_id_map[chembl_id], 'chembl_id_claim'

    # Strategy 2: ChEMBL ID in drug_name
    if drug_name and str(drug_name).strip().upper().startswith('CHEMBL'):
        chembl_id = str(drug_name).strip().upper()
        if chembl_id in chembl_id_map:
            return chembl_id_map[chembl_id], 'chembl_id_name'

    # Strategy 3: Exact drug_name match
    if drug_name and str(drug_name).strip():
        key = str(drug_name).strip().lower()
        if key in name_map:
            return name_map[key], 'drug_name_exact'

    # Strategy 4: Exact drug_claim_name match
    if drug_claim_name and str(drug_claim_name).strip():
        key = str(drug_claim_name).strip().lower()
        if key in name_map:
            return name_map[key], 'claim_name_exact'

    # Strategy 5: Normalized drug_name match
    if drug_name and str(drug_name).strip():
        normalized = normalize_drug_name(str(drug_name))
        if normalized and normalized in name_map:
            return name_map[normalized], 'drug_name_normalized'

    # Strategy 6: Normalized drug_claim_name match
    if drug_claim_name and str(drug_claim_name).strip():
        normalized = normalize_drug_name(str(drug_claim_name))
        if normalized and normalized in name_map:
            return name_map[normalized], 'claim_name_normalized'

    return None, None


# =====================================================================
# IMPORTERS
# =====================================================================

def import_dgidb_drugs(conn, chembl_id_map, name_map):
    """
    Import DGIdb drugs with multi-strategy ChEMBL mapping.

    CRITICAL FIX: Uses drug_name as the canonical ID for joining with interactions,
    NOT drug_claim_name (which differs between drugs.tsv and interactions.tsv).
    """
    df = read_dgidb_tsv(os.path.join(DOWNLOADS, "dgidb_drugs.tsv"))
    print(f"  Columns: {list(df.columns)}")
    print(f"  Total rows: {len(df)}")

    # Auto-detect column names
    drug_name_col = find_column(df, ['drug_name', 'name'], context="drug name")
    claim_name_col = find_column(df, ['drug_claim_name', 'claim_name'], context="drug claim name")
    concept_col = find_column(df, ['concept_id', 'drug_concept_id'], context="concept ID")
    approved_col = find_column(df, ['drug_approved', 'approved', 'approval_status'], context="approval status")

    print(f"  Detected columns: drug_name={drug_name_col}, claim_name={claim_name_col}, "
          f"concept={concept_col}, approved={approved_col}")

    cursor = conn.cursor()
    imported = 0
    method_counts = defaultdict(int)
    drug_id_registry = {}

    for _, row in df.iterrows():
        drug_name = str(row[drug_name_col]).strip() if drug_name_col and pd.notna(row.get(drug_name_col)) else ''
        claim_name = str(row[claim_name_col]).strip() if claim_name_col and pd.notna(row.get(claim_name_col)) else ''
        concept_id = str(row[concept_col]).strip() if concept_col and pd.notna(row.get(concept_col)) else None

        # Generate stable drug ID: prefer drug_name, fallback to claim_name
        dgidb_drug_id = drug_name if drug_name else claim_name
        if not dgidb_drug_id:
            dgidb_drug_id = f"DGIDB_DRUG_{imported}"

        # Try to map to ChEMBL
        molregno, method = match_drug_to_molregno(drug_name, claim_name, chembl_id_map, name_map)
        if method:
            method_counts[method] += 1
        else:
            method_counts['unmapped'] += 1

        cursor.execute("""
            INSERT OR IGNORE INTO dgidb_drugs
            (dgidb_drug_id, drug_name, chembl_id, concept_id, molregno,
             approval_status, import_version, import_date)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            dgidb_drug_id,
            drug_name if drug_name else None,
            None,
            concept_id,
            molregno,
            str(row[approved_col]).strip() if approved_col and pd.notna(row.get(approved_col)) else None,
            DGIDB_VERSION,
            date.today().isoformat()
        ))

        # Build registry for interaction linking
        if drug_name:
            drug_id_registry[drug_name.lower()] = dgidb_drug_id
        if claim_name:
            drug_id_registry[claim_name.lower()] = dgidb_drug_id

        imported += 1

    conn.commit()
    total_mapped = sum(v for k, v in method_counts.items() if k != 'unmapped')
    print(f"\n  Imported {imported} DGIdb drugs")
    print(f"  Mapped to ChEMBL: {total_mapped} ({100*total_mapped/max(imported,1):.1f}%)")
    print(f"  Mapping breakdown:")
    for method, count in sorted(method_counts.items(), key=lambda x: -x[1]):
        print(f"    {method}: {count}")

    return imported, drug_id_registry


def extract_genes_from_interactions():
    """
    Fallback: extract unique gene info from interactions.tsv when genes.tsv is corrupted.

    DGIdb genes.tsv can sometimes be severely corrupted (e.g., only 2 columns when
    5 are expected). interactions.tsv contains gene_name and entrez_id for every
    interaction, so we can derive the gene table from it.
    """
    print("  Building gene table from interactions.tsv as fallback...")
    idf = read_dgidb_tsv(os.path.join(DOWNLOADS, "dgidb_interactions.tsv"))

    gene_col = find_column(idf, ['gene_name', 'gene_claim_name', 'gene_symbol'], context="gene name (interactions)")
    entrez_col = find_column(idf, ['entrez_id', 'entrez_gene_id'], context="entrez ID (interactions)")

    if not gene_col:
        print("  ERROR: Cannot find gene column in interactions.tsv either!")
        return pd.DataFrame(columns=['gene_name', 'entrez_id'])

    rows = {}
    for _, row in idf.iterrows():
        gname = str(row[gene_col]).strip() if pd.notna(row.get(gene_col)) else ''
        if not gname:
            continue
        if gname not in rows:
            eid = None
            if entrez_col and pd.notna(row.get(entrez_col)):
                eid = str(row[entrez_col]).strip()
            rows[gname] = {'gene_name': gname, 'entrez_id': eid}

    result = pd.DataFrame(list(rows.values()))
    print(f"  Extracted {len(result)} unique genes from interactions.tsv")
    return result


def import_dgidb_genes(conn, gene_tid_map):
    """
    Import DGIdb genes WITH gene symbol -> tid mapping (was placeholder in v1).

    FALLBACK: If genes.tsv is too corrupted (e.g., wrong column count due to
    HTML corruption), extracts gene data from interactions.tsv instead.
    """
    df = read_dgidb_tsv(os.path.join(DOWNLOADS, "dgidb_genes.tsv"))
    print(f"  Columns: {list(df.columns)}")

    claim_col = find_column(df, ['gene_claim_name', 'claim_name'], context="gene claim name")
    symbol_col = find_column(df, ['gene_name', 'gene_symbol', 'symbol', 'name'], context="gene symbol")
    entrez_col = find_column(df, ['entrez_id', 'entrez_gene_id', 'ncbi_gene_id'], context="entrez ID")
    ensembl_col = find_column(df, ['ensembl_id', 'ensembl_gene_id'], context="ensembl ID")
    longname_col = find_column(df, ['gene_long_name', 'long_name', 'description'], context="gene long name")

    # FALLBACK: If genes.tsv is too corrupted, use interactions.tsv instead
    if not symbol_col and not claim_col:
        print(f"  WARNING: genes.tsv appears corrupted ({len(df.columns)} cols, "
              f"no recognized gene columns)")
        print(f"  Falling back to extracting gene data from interactions.tsv...")
        df = extract_genes_from_interactions()
        claim_col = None
        symbol_col = find_column(df, ['gene_name'], context="gene symbol (fallback)")
        entrez_col = find_column(df, ['entrez_id'], context="entrez ID (fallback)")
        ensembl_col = None
        longname_col = None

    print(f"  Detected columns: claim={claim_col}, symbol={symbol_col}, "
          f"entrez={entrez_col}, ensembl={ensembl_col}")

    cursor = conn.cursor()
    imported = 0
    mapped = 0
    gene_id_registry = {}

    for _, row in df.iterrows():
        claim_name = str(row[claim_col]).strip() if claim_col and pd.notna(row.get(claim_col)) else f"GENE_{imported}"
        gene_symbol = str(row[symbol_col]).strip() if symbol_col and pd.notna(row.get(symbol_col)) else None

        # Use gene_symbol as canonical ID (matches interactions.tsv)
        dgidb_gene_id = gene_symbol if gene_symbol else claim_name

        # Map gene symbol to ChEMBL tid
        tid = None
        if gene_symbol and gene_symbol in gene_tid_map:
            tid = gene_tid_map[gene_symbol]
            mapped += 1

        entrez_id = None
        if entrez_col and pd.notna(row.get(entrez_col)):
            try:
                entrez_id = int(float(str(row[entrez_col]).strip()))
            except (ValueError, TypeError):
                pass

        cursor.execute("""
            INSERT OR IGNORE INTO dgidb_genes
            (dgidb_gene_id, gene_symbol, entrez_id, ensembl_id, gene_name, tid,
             import_version, import_date)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            dgidb_gene_id,
            gene_symbol,
            entrez_id,
            str(row[ensembl_col]).strip() if ensembl_col and pd.notna(row.get(ensembl_col)) else None,
            str(row[longname_col]).strip() if longname_col and pd.notna(row.get(longname_col)) else None,
            tid,
            DGIDB_VERSION,
            date.today().isoformat()
        ))

        if gene_symbol:
            gene_id_registry[gene_symbol.lower()] = dgidb_gene_id
        gene_id_registry[claim_name.lower()] = dgidb_gene_id

        imported += 1

    conn.commit()
    print(f"  Imported {imported} DGIdb genes ({mapped} mapped to ChEMBL tid, "
          f"{100*mapped/max(imported,1):.1f}%)")
    return imported, gene_id_registry


def import_dgidb_interactions(conn, drug_id_registry, gene_id_registry):
    """
    Import DGIdb interactions with proper ID linkage and interaction types.

    CRITICAL FIX: Resolves drug/gene references from interactions.tsv to the
    canonical IDs used in dgidb_drugs/dgidb_genes tables.
    """
    df = read_dgidb_tsv(os.path.join(DOWNLOADS, "dgidb_interactions.tsv"))
    print(f"  Columns: {list(df.columns)}")

    gene_col = find_column(df, ['gene_name', 'gene_claim_name', 'gene_symbol'], context="gene name")
    gene_claim_col = find_column(df, ['gene_claim_name'], context="gene claim name")
    drug_col = find_column(df, ['drug_name', 'drug_claim_name'], context="drug name")
    drug_claim_col = find_column(df, ['drug_claim_name'], context="drug claim name")
    score_col = find_column(df, ['interaction_group_score', 'score', 'interaction_score'], context="score")
    source_col = find_column(df, ['interaction_claim_source', 'source', 'source_db'], context="source")
    types_col = find_column(df, ['interaction_types', 'interaction_type', 'types', 'type'], context="interaction types")
    pmid_col = find_column(df, ['PMIDs', 'pmids', 'pmid', 'pubmed_ids'], context="PMIDs")

    print(f"  Detected: gene={gene_col}, drug={drug_col}, types={types_col}, source={source_col}")

    cursor = conn.cursor()
    imported = 0
    types_imported = 0
    sources_imported = 0
    drug_resolved = 0
    gene_resolved = 0
    drug_missed = set()
    gene_missed = set()

    for _, row in df.iterrows():
        # Resolve drug ID via registry
        drug_name = str(row[drug_col]).strip() if drug_col and pd.notna(row.get(drug_col)) else ''
        drug_claim = str(row[drug_claim_col]).strip() if drug_claim_col and pd.notna(row.get(drug_claim_col)) else ''

        dgidb_drug_id = None
        for candidate in [drug_name, drug_claim]:
            if candidate and candidate.lower() in drug_id_registry:
                dgidb_drug_id = drug_id_registry[candidate.lower()]
                drug_resolved += 1
                break
        if dgidb_drug_id is None:
            dgidb_drug_id = drug_name if drug_name else drug_claim
            if dgidb_drug_id:
                drug_missed.add(dgidb_drug_id)

        # Resolve gene ID via registry
        gene_name = str(row[gene_col]).strip() if gene_col and pd.notna(row.get(gene_col)) else ''
        gene_claim = str(row[gene_claim_col]).strip() if gene_claim_col and pd.notna(row.get(gene_claim_col)) else ''

        dgidb_gene_id = None
        for candidate in [gene_name, gene_claim]:
            if candidate and candidate.lower() in gene_id_registry:
                dgidb_gene_id = gene_id_registry[candidate.lower()]
                gene_resolved += 1
                break
        if dgidb_gene_id is None:
            dgidb_gene_id = gene_name if gene_name else gene_claim
            if dgidb_gene_id:
                gene_missed.add(dgidb_gene_id)

        if not dgidb_drug_id or not dgidb_gene_id:
            continue

        score = None
        if score_col and pd.notna(row.get(score_col)):
            try:
                score = float(row[score_col])
            except (ValueError, TypeError):
                pass

        cursor.execute("""
            INSERT INTO dgidb_interactions
            (dgidb_gene_id, dgidb_drug_id, interaction_score, source_count,
             import_version, import_date)
            VALUES (?, ?, ?, ?, ?, ?)
        """, (
            dgidb_gene_id,
            dgidb_drug_id,
            score,
            1,
            DGIDB_VERSION,
            date.today().isoformat()
        ))

        interaction_id = cursor.lastrowid

        # Import interaction types (handles both comma and pipe separators)
        if types_col and pd.notna(row.get(types_col)):
            types_str = str(row[types_col]).strip()
            if types_str and types_str.lower() not in ('nan', 'none', ''):
                separator = '|' if '|' in types_str else ','
                for itype in types_str.split(separator):
                    itype = itype.strip()
                    if itype:
                        cursor.execute("""
                            INSERT OR IGNORE INTO dgidb_interaction_types
                            (interaction_id, interaction_type, directionality)
                            VALUES (?, ?, ?)
                        """, (interaction_id, itype, None))
                        types_imported += 1

        # Import source
        if source_col and pd.notna(row.get(source_col)):
            source_name = str(row[source_col]).strip()
            if source_name:
                pmids = str(row[pmid_col]).strip() if pmid_col and pd.notna(row.get(pmid_col)) else None
                cursor.execute("""
                    INSERT OR IGNORE INTO dgidb_interaction_sources
                    (interaction_id, source_db, source_trust_level, pmid)
                    VALUES (?, ?, ?, ?)
                """, (interaction_id, source_name, None, pmids))
                sources_imported += 1

        imported += 1
        if imported % 50000 == 0:
            print(f"    Processed {imported} interactions...")
            conn.commit()

    conn.commit()
    print(f"\n  Imported {imported} DGIdb interactions")
    print(f"  Drug IDs resolved: {drug_resolved} ({100*drug_resolved/max(imported,1):.1f}%)")
    print(f"  Gene IDs resolved: {gene_resolved} ({100*gene_resolved/max(imported,1):.1f}%)")
    print(f"  Interaction types imported: {types_imported}")
    print(f"  Interaction sources imported: {sources_imported}")
    if drug_missed:
        print(f"  Unresolved drug IDs (sample): {list(drug_missed)[:5]}")
    if gene_missed:
        print(f"  Unresolved gene IDs (sample): {list(gene_missed)[:5]}")
    return imported


def import_dgidb_categories(conn, gene_id_registry):
    """Import gene druggability categories with auto-detected column names."""
    df = read_dgidb_tsv(os.path.join(DOWNLOADS, "dgidb_categories.tsv"))
    print(f"  Columns: {list(df.columns)}")

    gene_col = find_column(df, ['gene_claim_name', 'gene_name', 'claim_name', 'name'], context="gene ID")
    cat_col = find_column(df, ['category', 'gene_category', 'drug_category', 'Category'], context="category")
    source_col = find_column(df, ['source_db_name', 'source', 'source_db', 'Source'], context="source")

    print(f"  Detected: gene={gene_col}, category={cat_col}, source={source_col}")

    if not cat_col:
        print("  ERROR: Cannot find category column. Skipping.")
        return 0

    cursor = conn.cursor()
    imported = 0
    non_empty = 0

    for _, row in df.iterrows():
        gene_name = str(row[gene_col]).strip() if gene_col and pd.notna(row.get(gene_col)) else None
        category = str(row[cat_col]).strip() if cat_col and pd.notna(row.get(cat_col)) else None
        source = str(row[source_col]).strip() if source_col and pd.notna(row.get(source_col)) else None

        if not gene_name:
            continue

        dgidb_gene_id = gene_id_registry.get(gene_name.lower(), gene_name)

        if category and category.lower() not in ('nan', 'none', ''):
            non_empty += 1
        else:
            category = None

        cursor.execute("""
            INSERT OR IGNORE INTO dgidb_gene_categories
            (dgidb_gene_id, category, source)
            VALUES (?, ?, ?)
        """, (dgidb_gene_id, category, source))
        imported += 1

    conn.commit()
    print(f"  Imported {imported} gene categories ({non_empty} with non-empty category)")
    return imported


# =====================================================================
# MAIN PIPELINE
# =====================================================================

def main():
    conn = sqlite3.connect(DB_PATH)

    print("=" * 60)
    print("DGIdb Import v2 (with mapping fixes)")
    print("=" * 60)

    print("\n--- Building ChEMBL mappings ---")
    chembl_id_map = get_chembl_id_to_molregno(conn)
    name_map = get_drug_name_to_molregno(conn)

    print("\n--- Building gene symbol -> tid mapping ---")
    gene_tid_map = get_gene_symbol_to_tid(conn)

    print("\n--- Importing DGIdb drugs ---")
    drugs, drug_id_registry = import_dgidb_drugs(conn, chembl_id_map, name_map)

    print("\n--- Importing DGIdb genes ---")
    genes, gene_id_registry = import_dgidb_genes(conn, gene_tid_map)

    print("\n--- Importing DGIdb interactions ---")
    interactions = import_dgidb_interactions(conn, drug_id_registry, gene_id_registry)

    print("\n--- Importing DGIdb gene categories ---")
    categories = import_dgidb_categories(conn, gene_id_registry)

    # Record import metadata
    cursor = conn.cursor()
    cursor.execute("""
        INSERT OR REPLACE INTO import_metadata
        (source_db, version, import_date, record_count, notes)
        VALUES (?, ?, ?, ?, ?)
    """, ('DGIdb', DGIDB_VERSION, date.today().isoformat(),
          interactions,
          f"v2 import. Drugs: {drugs}, Genes: {genes}, "
          f"Interactions: {interactions}, Categories: {categories}"))
    conn.commit()
    conn.close()

    print("\n" + "=" * 60)
    print("DGIdb v2 import complete!")
    print("=" * 60)


if __name__ == "__main__":
    main()
```


### 4.2 Create TTD Import Script

Create `~/bigdata/drug_discovery_db/scripts/import_ttd.py`:

```python
#!/usr/bin/env python3
"""
Import TTD data into ChEMBL extension tables.

Download from: https://ttd.idrblab.cn/full-data-download
Working URL pattern: https://ttd.idrblab.cn/files/download/FILENAME
(The old db.idrblab.net URLs return HTML from a JS SPA - do NOT use those)

TTD file format: 3-column tab-separated key-value pairs.
  Column 0: Record ID (e.g., T12345 for targets, D0ABC1 for drugs)
  Column 1: Field key (e.g., TARGNAME, DRUGINFO, UNIPROID)
  Column 2+: Field value(s)

IMPORTANT: P1-05 uses a DIFFERENT format (field-key-first, no record ID prefix).

IMPORTANT: TTD stores UniProt ENTRY NAMES (e.g., FGFR1_HUMAN) not accession IDs
(e.g., P11362). ChEMBL stores accessions. The bridge file 'uniprot_human_idmapping.tsv'
resolves entry names to accessions for target mapping.
"""

import sqlite3
import pandas as pd
from datetime import date
from collections import defaultdict
import os
import re

DRUGDB_DIR = os.environ.get('DRUGDB_DIR', os.path.expanduser("~/bigdata/drug_discovery_db"))
DB_PATH = os.path.join(DRUGDB_DIR, "chembl_extended.db")
DOWNLOADS = os.path.join(DRUGDB_DIR, "downloads")
TTD_VERSION = "2024"

print(f"Database path: {DB_PATH}")
print(f"Downloads path: {DOWNLOADS}")


# =====================================================================
# PARSERS
# =====================================================================

def parse_ttd_3col(filepath):
    """Parse TTD 3-column tab-separated key-value file into records."""
    records = defaultdict(lambda: defaultdict(list))

    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('//') \
               or line.startswith('---') or line.startswith('TTD -') \
               or line.startswith('Title') or line.startswith('Version') \
               or line.startswith('Provided') or line.startswith('Any question') \
               or line.startswith('Abbrevi') or line.startswith('Dr.') \
               or line.startswith('College') or line.startswith('Zhejiang') \
               or line.startswith('Department') or line.startswith('National') \
               or line.startswith('http'):
                continue

            parts = line.split('\t')
            if len(parts) < 3:
                continue

            record_id = parts[0].strip()
            field_key = parts[1].strip()
            field_value = '\t'.join(p.strip() for p in parts[2:]).strip()

            if not record_id or not field_key:
                continue

            records[record_id][field_key].append(field_value)

    result = {}
    for rec_id, fields in records.items():
        result[rec_id] = {}
        for key, values in fields.items():
            if len(values) == 1:
                result[rec_id][key] = values[0]
            else:
                result[rec_id][key] = values
    return result


def parse_ttd_flat(filepath):
    """
    Parse TTD flat-format file (P1-05-Drug_disease.txt).
    Field key is in column 0 (no record ID prefix).
    Records delimited by TTDDRUID lines.
    """
    records = defaultdict(lambda: defaultdict(list))
    current_id = None

    with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#') or line.startswith('//') \
               or line.startswith('---') or line.startswith('TTD -') \
               or line.startswith('Title') or line.startswith('Version') \
               or line.startswith('Provided') or line.startswith('Any question') \
               or line.startswith('Abbrevi') or line.startswith('Dr.') \
               or line.startswith('College') or line.startswith('Zhejiang') \
               or line.startswith('Department') or line.startswith('National') \
               or line.startswith('http'):
                continue

            parts = line.split('\t')
            if len(parts) < 2:
                continue

            field_key = parts[0].strip()
            field_value = '\t'.join(p.strip() for p in parts[1:]).strip()

            if field_key == 'TTDDRUID':
                current_id = field_value.strip()
                continue

            if current_id and field_key and field_value:
                records[current_id][field_key].append(field_value)

    result = {}
    for rec_id, fields in records.items():
        result[rec_id] = {}
        for key, values in fields.items():
            if len(values) == 1:
                result[rec_id][key] = values[0]
            else:
                result[rec_id][key] = values
    return result


# =====================================================================
# MAPPING BUILDERS
# =====================================================================

def load_uniprot_entry_to_accession_mapping():
    """Load UniProt entry name -> accession mapping from pre-downloaded file."""
    mapping_file = os.path.join(DOWNLOADS, "uniprot_human_idmapping.tsv")
    if not os.path.exists(mapping_file):
        print("  WARNING: uniprot_human_idmapping.tsv not found.")
        return {}

    mapping = {}
    with open(mapping_file, 'r') as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                accession = parts[0]
                entry_name = parts[1]
                mapping[entry_name] = accession
    print(f"  Loaded {len(mapping)} UniProt entry name -> accession mappings")
    return mapping


def get_uniprot_to_tid_mapping(conn):
    """Build UniProt to ChEMBL tid mapping, handling BOTH accessions AND entry names."""
    query = """
        SELECT DISTINCT cs.accession, td.tid
        FROM component_sequences cs
        JOIN target_components tc ON cs.component_id = tc.component_id
        JOIN target_dictionary td ON tc.tid = td.tid
        WHERE cs.accession IS NOT NULL
    """
    df = pd.read_sql_query(query, conn)
    acc_to_tid = dict(zip(df['accession'], df['tid']))
    print(f"  ChEMBL accession-to-tid: {len(acc_to_tid)} mappings")

    entry_to_acc = load_uniprot_entry_to_accession_mapping()

    combined = dict(acc_to_tid)
    entry_mapped = 0
    for entry_name, accession in entry_to_acc.items():
        if accession in acc_to_tid:
            combined[entry_name] = acc_to_tid[accession]
            entry_mapped += 1

    print(f"  Entry names resolved to tid: {entry_mapped}")
    print(f"  Combined mapping size: {len(combined)}")
    return combined


def get_inchikey_to_molregno(conn):
    """Build InChIKey to molregno mapping from ChEMBL."""
    query = """
        SELECT standard_inchi_key, molregno
        FROM compound_structures
        WHERE standard_inchi_key IS NOT NULL
    """
    df = pd.read_sql_query(query, conn)
    return dict(zip(df['standard_inchi_key'], df['molregno']))


def get_chebi_to_molregno(conn):
    """Build ChEBI ID to molregno mapping (auto-detects column name)."""
    cursor = conn.cursor()
    cursor.execute("PRAGMA table_info(molecule_dictionary)")
    columns = {row[1] for row in cursor.fetchall()}

    chebi_col = None
    for candidate in ('chebi_par_id', 'chebi_id'):
        if candidate in columns:
            chebi_col = candidate
            break

    if chebi_col is None:
        print("  NOTE: No ChEBI column in molecule_dictionary.")
        return {}

    query = f"SELECT {chebi_col}, molregno FROM molecule_dictionary WHERE {chebi_col} IS NOT NULL"
    df = pd.read_sql_query(query, conn)
    return dict(zip(df[chebi_col], df['molregno']))


def build_ttd_drug_to_molregno_mapping(conn):
    """Build TTD drug ID to ChEMBL molregno mapping via InChIKey and ChEBI."""
    mapping = {}

    inchikey_to_molregno = get_inchikey_to_molregno(conn)
    chebi_to_molregno = get_chebi_to_molregno(conn)
    print(f"  ChEMBL InChIKey index: {len(inchikey_to_molregno)} compounds")
    print(f"  ChEMBL ChEBI index: {len(chebi_to_molregno)} compounds")

    # Strategy 1: InChIKey matching from P1-02
    p02_file = os.path.join(DOWNLOADS, "P1-02-TTD_drug_download.txt")
    if os.path.exists(p02_file):
        p02_records = parse_ttd_3col(p02_file)
        inchikey_matches = 0
        for ttd_id, fields in p02_records.items():
            if not ttd_id.startswith('D'):
                continue
            inchikey = fields.get('DRUGINKE', '')
            if inchikey and inchikey in inchikey_to_molregno:
                mapping[ttd_id] = (inchikey_to_molregno[inchikey], 'inchikey')
                inchikey_matches += 1
        print(f"  Strategy 1 - InChIKey matches: {inchikey_matches}")

    # Strategy 2: ChEBI ID matching from P1-03
    p03_file = os.path.join(DOWNLOADS, "P1-03-TTD_crossmatching.txt")
    if os.path.exists(p03_file):
        p03_records = parse_ttd_3col(p03_file)
        chebi_matches = 0
        for ttd_id, fields in p03_records.items():
            if not ttd_id.startswith('D') or ttd_id in mapping:
                continue
            chebi_str = fields.get('CHEBI_ID', '')
            if chebi_str:
                chebi_match = re.search(r'(\d+)', chebi_str)
                if chebi_match:
                    chebi_num = int(chebi_match.group(1))
                    if chebi_num in chebi_to_molregno:
                        mapping[ttd_id] = (chebi_to_molregno[chebi_num], 'chebi')
                        chebi_matches += 1
        print(f"  Strategy 2 - ChEBI matches: {chebi_matches}")

    print(f"  Total TTD-to-ChEMBL drug mappings: {len(mapping)}")
    return mapping


# =====================================================================
# IMPORTERS
# =====================================================================

def import_ttd_targets(conn, uniprot_mapping):
    """Import TTD targets from P1-01, extracting drug-target pairs from DRUGINFO lines."""
    filepath = os.path.join(DOWNLOADS, "P1-01-TTD_target_download.txt")
    records = parse_ttd_3col(filepath)

    cursor = conn.cursor()
    imported = 0
    drug_target_pairs = []

    for ttd_id, fields in records.items():
        if not ttd_id.startswith('T'):
            continue

        target_name = fields.get('TARGNAME', fields.get('FORTEFAM', ''))
        target_type = fields.get('TARGTYPE', '')
        bio_class = fields.get('BIOCLASS', '')
        uniprot_id = fields.get('UNIPROID', '')
        if isinstance(uniprot_id, list):
            uniprot_id = uniprot_id[0]

        tid = uniprot_mapping.get(uniprot_id) if uniprot_id else None

        cursor.execute("""
            INSERT OR REPLACE INTO ttd_targets
            (ttd_target_id, target_name, target_type, biochemical_class,
             uniprot_id, tid, import_version, import_date)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        """, (ttd_id, target_name, target_type, bio_class, uniprot_id, tid,
              TTD_VERSION, date.today().isoformat()))

        if tid:
            cursor.execute("""
                INSERT OR IGNORE INTO target_xrefs (tid, source_db, source_id)
                VALUES (?, 'TTD', ?)
            """, (tid, ttd_id))

        druginfo = fields.get('DRUGINFO', [])
        if isinstance(druginfo, str):
            druginfo = [druginfo]
        for dinfo in druginfo:
            dparts = dinfo.split('\t')
            if dparts:
                drug_id = dparts[0].strip()
                if drug_id.startswith('D'):
                    drug_target_pairs.append((drug_id, ttd_id))

        imported += 1

    conn.commit()
    print(f"Imported {imported} TTD targets")
    print(f"Extracted {len(drug_target_pairs)} drug-target pairs from DRUGINFO lines")
    return imported, drug_target_pairs


def import_ttd_drugs(conn, drug_molregno_mapping):
    """Import TTD drugs from P1-02."""
    filepath = os.path.join(DOWNLOADS, "P1-02-TTD_drug_download.txt")
    records = parse_ttd_3col(filepath)

    pubchem_map = {}
    p03_file = os.path.join(DOWNLOADS, "P1-03-TTD_crossmatching.txt")
    if os.path.exists(p03_file):
        p03_records = parse_ttd_3col(p03_file)
        for ttd_id, fields in p03_records.items():
            cid = fields.get('PUBCHCID', '')
            if cid:
                try:
                    pubchem_map[ttd_id] = int(cid)
                except (ValueError, TypeError):
                    pass

    cursor = conn.cursor()
    imported = 0

    for ttd_id, fields in records.items():
        if not ttd_id.startswith('D'):
            continue

        drug_name = fields.get('DRUGNAME', fields.get('TRADNAME', ''))
        cas_number = fields.get('CASNUMBE', '')
        pubchem_cid = pubchem_map.get(ttd_id)

        molregno = None
        match_method = None
        if ttd_id in drug_molregno_mapping:
            molregno, match_method = drug_molregno_mapping[ttd_id]

        cursor.execute("""
            INSERT OR REPLACE INTO ttd_drugs
            (ttd_drug_id, drug_name, cas_number, pubchem_cid, molregno,
             highest_clinical_status, therapeutic_class, company, import_version, import_date)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (ttd_id, drug_name, cas_number, pubchem_cid, molregno,
              fields.get('HIGHSTAT', ''), fields.get('THERCLAS', ''),
              fields.get('DRUGCOMP', ''), TTD_VERSION, date.today().isoformat()))

        if molregno:
            cursor.execute("""
                INSERT OR IGNORE INTO compound_xrefs (molregno, source_db, source_id, confidence)
                VALUES (?, 'TTD', ?, ?)
            """, (molregno, ttd_id, match_method))

        imported += 1

    conn.commit()
    print(f"Imported {imported} TTD drugs")
    return imported


def import_ttd_drug_target_mapping(conn, drug_target_pairs):
    """Import drug-target relationships extracted from P1-01 DRUGINFO lines."""
    cursor = conn.cursor()
    imported = 0
    for drug_id, target_id in drug_target_pairs:
        cursor.execute("""
            INSERT OR IGNORE INTO ttd_drug_target_mapping
            (ttd_drug_id, ttd_target_id, mechanism_of_action, activity_type, activity_value)
            VALUES (?, ?, ?, ?, ?)
        """, (drug_id, target_id, None, None, None))
        imported += 1
    conn.commit()
    print(f"Imported {imported} drug-target mappings")
    return imported


def import_ttd_target_diseases(conn):
    """Import target-disease associations from P1-06 (3-col format)."""
    filepath = os.path.join(DOWNLOADS, "P1-06-Target_disease.txt")
    if not os.path.exists(filepath):
        print("WARNING: P1-06 not found. Skipping.")
        return 0

    records = parse_ttd_3col(filepath)
    cursor = conn.cursor()
    imported = 0

    for ttd_id, fields in records.items():
        if not ttd_id.startswith('T'):
            continue
        indications = fields.get('INDICATI', [])
        if isinstance(indications, str):
            indications = [indications]

        for indication in indications:
            icd11 = None
            disease_name = indication
            clinical_status = None

            icd_match = re.search(r'\[ICD[-_]?11:\s*([A-Z0-9._-]+)\]', indication)
            if icd_match:
                icd11 = icd_match.group(1)

            iparts = indication.split('\t')
            if len(iparts) >= 2:
                clinical_status = iparts[0].strip()
                disease_name = iparts[1].strip()

            cursor.execute("""
                INSERT INTO ttd_diseases (ttd_target_id, icd11_code, disease_name, therapeutic_area)
                VALUES (?, ?, ?, ?)
            """, (ttd_id, icd11, disease_name.strip(), clinical_status))
            imported += 1

    conn.commit()
    print(f"Imported {imported} target-disease associations from P1-06")
    return imported


def import_ttd_drug_diseases(conn):
    """Import drug-disease associations from P1-05 (FLAT format)."""
    filepath = os.path.join(DOWNLOADS, "P1-05-Drug_disease.txt")
    if not os.path.exists(filepath):
        print("WARNING: P1-05 not found. Skipping.")
        return 0

    records = parse_ttd_flat(filepath)
    cursor = conn.cursor()
    imported = 0

    for ttd_drug_id, fields in records.items():
        if not ttd_drug_id.startswith('D'):
            continue
        indications = fields.get('INDICATI', [])
        if isinstance(indications, str):
            indications = [indications]

        for indication in indications:
            icd11 = None
            disease_name = indication
            clinical_status = None

            iparts = indication.split('\t')
            if len(iparts) >= 3:
                disease_name = iparts[0].strip()
                icd_str = iparts[1].strip()
                clinical_status = iparts[2].strip()
                icd_match = re.search(r'ICD[-_]?11:\s*([A-Z0-9._-]+)', icd_str)
                if icd_match:
                    icd11 = icd_match.group(1)
            elif len(iparts) == 2:
                disease_name = iparts[0].strip()
                icd_match = re.search(r'ICD[-_]?11:\s*([A-Z0-9._-]+)', iparts[1])
                if icd_match:
                    icd11 = icd_match.group(1)
                else:
                    clinical_status = iparts[1].strip()

            cursor.execute("""
                INSERT INTO ttd_diseases (ttd_target_id, icd11_code, disease_name, therapeutic_area)
                VALUES (?, ?, ?, ?)
            """, (ttd_drug_id, icd11, disease_name.strip(), clinical_status))
            imported += 1

    conn.commit()
    print(f"Imported {imported} drug-disease associations from P1-05")
    return imported


def main():
    conn = sqlite3.connect(DB_PATH)

    print("Building mappings...")
    uniprot_mapping = get_uniprot_to_tid_mapping(conn)
    print(f"  UniProt-to-tid mappings: {len(uniprot_mapping)}")
    drug_molregno_mapping = build_ttd_drug_to_molregno_mapping(conn)

    print("\nImporting TTD data...")
    targets, drug_target_pairs = import_ttd_targets(conn, uniprot_mapping)
    drugs = import_ttd_drugs(conn, drug_molregno_mapping)
    mappings = import_ttd_drug_target_mapping(conn, drug_target_pairs)
    target_diseases = import_ttd_target_diseases(conn)
    drug_diseases = import_ttd_drug_diseases(conn)

    cursor = conn.cursor()
    cursor.execute("""
        INSERT OR REPLACE INTO import_metadata
        (source_db, version, import_date, record_count, notes)
        VALUES (?, ?, ?, ?, ?)
    """, ('TTD', TTD_VERSION, date.today().isoformat(), mappings,
          f"Targets: {targets}, Drugs: {drugs}, Drug-target pairs: {mappings}, "
          f"Target-diseases: {target_diseases}, Drug-diseases: {drug_diseases}"))
    conn.commit()
    conn.close()
    print("\nTTD import complete!")


if __name__ == "__main__":
    main()
```

### 4.3 Build Supplementary Compound Mappings (Optional)

Create `~/bigdata/drug_discovery_db/scripts/build_pubchem_mapping.py`:

```python
#!/usr/bin/env python3
"""Report TTD-to-ChEMBL compound mapping coverage."""

import sqlite3
import os

DRUGDB_DIR = os.environ.get('DRUGDB_DIR', os.path.expanduser("~/bigdata/drug_discovery_db"))
DB_PATH = os.path.join(DRUGDB_DIR, "chembl_extended.db")

def report_mapping_coverage(conn):
    cursor = conn.cursor()

    cursor.execute("SELECT COUNT(*) FROM ttd_drugs")
    total = cursor.fetchone()[0]
    cursor.execute("SELECT COUNT(*) FROM ttd_drugs WHERE molregno IS NOT NULL")
    mapped = cursor.fetchone()[0]
    if total > 0:
        print(f"\nTTD drug mapping coverage: {mapped}/{total} ({100*mapped/total:.1f}%)")

    cursor.execute("""
        SELECT confidence, COUNT(*) FROM compound_xrefs
        WHERE source_db = 'TTD' GROUP BY confidence
    """)
    for method, count in cursor.fetchall():
        print(f"  {method}: {count} compounds")

    cursor.execute("SELECT COUNT(*) FROM ttd_targets")
    total = cursor.fetchone()[0]
    cursor.execute("SELECT COUNT(*) FROM ttd_targets WHERE tid IS NOT NULL")
    mapped = cursor.fetchone()[0]
    if total > 0:
        print(f"\nTTD target mapping coverage: {mapped}/{total} ({100*mapped/total:.1f}%)")

def main():
    conn = sqlite3.connect(DB_PATH)
    report_mapping_coverage(conn)
    conn.close()

if __name__ == "__main__":
    main()
```


---

## Phase 5: Create Unified Views

### 5.1 Create Views SQL

Create `~/bigdata/drug_discovery_db/scripts/create_views.sql`:

```sql
-- ============================================
-- UNIFIED DRUG-TARGET VIEW
-- ============================================

DROP VIEW IF EXISTS unified_drug_targets;
CREATE VIEW IF NOT EXISTS unified_drug_targets AS

-- ChEMBL activities
SELECT
    md.chembl_id,
    md.pref_name AS drug_name,
    cs.canonical_smiles,
    td.pref_name AS target_name,
    cseq.accession AS uniprot,
    'ChEMBL' AS source,
    a.standard_type AS activity_type,
    a.standard_value AS activity_value,
    a.standard_units AS activity_unit,
    NULL AS interaction_score,
    a.pchembl_value
FROM molecule_dictionary md
JOIN compound_structures cs ON md.molregno = cs.molregno
JOIN activities a ON md.molregno = a.molregno
JOIN assays ass ON a.assay_id = ass.assay_id
JOIN target_dictionary td ON ass.tid = td.tid
JOIN target_components tc ON td.tid = tc.tid
JOIN component_sequences cseq ON tc.component_id = cseq.component_id
WHERE a.standard_value IS NOT NULL

UNION ALL

-- DGIdb interactions
SELECT
    md.chembl_id,
    dd.drug_name,
    cs.canonical_smiles,
    dg.gene_symbol AS target_name,
    NULL AS uniprot,
    'DGIdb' AS source,
    dit.interaction_type AS activity_type,
    NULL AS activity_value,
    NULL AS activity_unit,
    di.interaction_score,
    NULL AS pchembl_value
FROM dgidb_drugs dd
LEFT JOIN molecule_dictionary md ON dd.molregno = md.molregno
LEFT JOIN compound_structures cs ON md.molregno = cs.molregno
JOIN dgidb_interactions di ON dd.dgidb_drug_id = di.dgidb_drug_id
JOIN dgidb_genes dg ON di.dgidb_gene_id = dg.dgidb_gene_id
LEFT JOIN dgidb_interaction_types dit ON di.interaction_id = dit.interaction_id

UNION ALL

-- TTD drug-target mappings
SELECT
    md.chembl_id,
    tdr.drug_name,
    cs.canonical_smiles,
    tt.target_name,
    tt.uniprot_id AS uniprot,
    'TTD' AS source,
    dtm.mechanism_of_action AS activity_type,
    dtm.activity_value,
    NULL AS activity_unit,
    NULL AS interaction_score,
    NULL AS pchembl_value
FROM ttd_drugs tdr
LEFT JOIN molecule_dictionary md ON tdr.molregno = md.molregno
LEFT JOIN compound_structures cs ON md.molregno = cs.molregno
JOIN ttd_drug_target_mapping dtm ON tdr.ttd_drug_id = dtm.ttd_drug_id
JOIN ttd_targets tt ON dtm.ttd_target_id = tt.ttd_target_id;

-- ============================================
-- DRUGGABLE TARGETS VIEW
-- ============================================

DROP VIEW IF EXISTS druggable_targets;
CREATE VIEW IF NOT EXISTS druggable_targets AS
SELECT DISTINCT
    dg.gene_symbol,
    dg.entrez_id,
    td.pref_name AS chembl_target_name,
    td.tid,
    GROUP_CONCAT(DISTINCT dgc.category) AS druggability_categories,
    COUNT(DISTINCT di.interaction_id) AS interaction_count
FROM dgidb_genes dg
LEFT JOIN target_dictionary td ON dg.tid = td.tid
LEFT JOIN dgidb_gene_categories dgc ON dg.dgidb_gene_id = dgc.dgidb_gene_id
LEFT JOIN dgidb_interactions di ON dg.dgidb_gene_id = di.dgidb_gene_id
GROUP BY dg.gene_symbol, dg.entrez_id, td.pref_name, td.tid;

-- ============================================
-- COMPOUND SUMMARY VIEW
-- ============================================

DROP VIEW IF EXISTS compound_summary;
CREATE VIEW IF NOT EXISTS compound_summary AS
SELECT
    md.molregno,
    md.chembl_id,
    md.pref_name,
    cs.canonical_smiles,
    cs.standard_inchi_key,
    cp.full_mwt AS molecular_weight,
    cp.alogp,
    cp.hba,
    cp.hbd,
    cp.psa,
    md.max_phase,
    (SELECT COUNT(*) FROM activities a WHERE a.molregno = md.molregno) AS chembl_activity_count,
    (SELECT COUNT(*) FROM dgidb_interactions di
     JOIN dgidb_drugs dd ON di.dgidb_drug_id = dd.dgidb_drug_id
     WHERE dd.molregno = md.molregno) AS dgidb_interaction_count,
    (SELECT COUNT(*) FROM ttd_drug_target_mapping dtm
     JOIN ttd_drugs td ON dtm.ttd_drug_id = td.ttd_drug_id
     WHERE td.molregno = md.molregno) AS ttd_mapping_count
FROM molecule_dictionary md
LEFT JOIN compound_structures cs ON md.molregno = cs.molregno
LEFT JOIN compound_properties cp ON md.molregno = cp.molregno;

-- ============================================
-- TARGET DISEASE ASSOCIATIONS VIEW
-- ============================================

DROP VIEW IF EXISTS target_disease_associations;
CREATE VIEW IF NOT EXISTS target_disease_associations AS
SELECT
    td.tid,
    td.chembl_id AS target_chembl_id,
    td.pref_name AS target_name,
    cseq.accession AS uniprot,
    ttd.disease_name,
    ttd.icd11_code,
    ttd.therapeutic_area,
    tt.target_type AS ttd_target_status
FROM target_dictionary td
JOIN target_components tc ON td.tid = tc.tid
JOIN component_sequences cseq ON tc.component_id = cseq.component_id
JOIN ttd_targets tt ON tt.uniprot_id = cseq.accession
JOIN ttd_diseases ttd ON tt.ttd_target_id = ttd.ttd_target_id;
```

### 5.2 Execute View Creation

```bash
cd ~/bigdata/drug_discovery_db
sqlite3 chembl_extended.db < scripts/create_views.sql
```

---

## Phase 6: Run the Import Pipeline (HPC Job Submission)

### 6.1 Option A: Interactive Execution (for small tests)

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
cd ${DRUGDB_DIR}

echo "Creating extension tables..."
sqlite3 chembl_extended.db < scripts/create_extension_tables.sql

python3 scripts/import_dgidb.py
python3 scripts/build_pubchem_mapping.py
python3 scripts/import_ttd.py
sqlite3 chembl_extended.db < scripts/create_views.sql
```

### 6.2 Option B: SLURM Job Submission (Recommended for Skylark)

Create `${DRUGDB_DIR}/scripts/run_etl_pipeline.sh`:

```bash
#!/bin/bash
#SBATCH --job-name=drugdb_etl
#SBATCH --time=08:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4
#SBATCH --output=etl_pipeline_%j.log
#SBATCH --error=etl_pipeline_%j.err

module load anaconda/2021.11-py39_0
eval "$(conda shell.bash hook)"
conda activate drugdb

export DRUGDB_DIR=~/bigdata/drug_discovery_db
cd ${DRUGDB_DIR}

echo "=== Starting ETL Pipeline ==="
echo "Date: $(/bin/date)"

echo ""
echo "=== Step 1: Creating extension tables ==="
sqlite3 chembl_extended.db < scripts/create_extension_tables.sql
if [ $? -ne 0 ]; then echo "ERROR: Failed to create tables"; exit 1; fi

echo ""
echo "=== Step 2: Importing DGIdb ==="
python3 scripts/import_dgidb.py
if [ $? -ne 0 ]; then echo "ERROR: DGIdb import failed"; exit 1; fi

echo ""
echo "=== Step 3: Checking compound mappings ==="
python3 scripts/build_pubchem_mapping.py

echo ""
echo "=== Step 4: Importing TTD ==="
python3 scripts/import_ttd.py
if [ $? -ne 0 ]; then echo "ERROR: TTD import failed"; exit 1; fi

echo ""
echo "=== Step 5: Creating unified views ==="
sqlite3 chembl_extended.db < scripts/create_views.sql
if [ $? -ne 0 ]; then echo "ERROR: View creation failed"; exit 1; fi

echo ""
echo "=== Step 6: Running validation ==="
sqlite3 chembl_extended.db < scripts/validate_database.sql

echo ""
echo "=== ETL Pipeline Complete ==="
echo "Date: $(/bin/date)"
```

Submit: `cd ${DRUGDB_DIR} && sbatch scripts/run_etl_pipeline.sh`

### 6.3 Re-import DGIdb Only (If fixing existing database)

If you already have TTD imported and only need to fix DGIdb:

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
cd ${DRUGDB_DIR}

# Backup
cp chembl_extended.db chembl_extended.db.bak.$(/bin/date +%Y%m%d)

# Clear DGIdb tables only (preserves TTD + ChEMBL)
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

# Run fixed import
python3 scripts/import_dgidb.py

# Recreate views
sqlite3 chembl_extended.db < scripts/create_views.sql

# Validate
sqlite3 -header -column chembl_extended.db < scripts/validate_database.sql
```

Or as a SLURM job:

```bash
cat > ${DRUGDB_DIR}/scripts/run_dgidb_fix.sh << 'EOF'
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
EOF

sbatch ${DRUGDB_DIR}/scripts/run_dgidb_fix.sh
```

---

## Phase 7: Validation

### 7.1 Create Validation Script

Create `~/bigdata/drug_discovery_db/scripts/validate_database.sql`:

```sql
-- Check table counts
SELECT 'molecule_dictionary' AS table_name, COUNT(*) AS row_count FROM molecule_dictionary
UNION ALL SELECT 'target_dictionary', COUNT(*) FROM target_dictionary
UNION ALL SELECT 'activities', COUNT(*) FROM activities
UNION ALL SELECT 'dgidb_drugs', COUNT(*) FROM dgidb_drugs
UNION ALL SELECT 'dgidb_genes', COUNT(*) FROM dgidb_genes
UNION ALL SELECT 'dgidb_interactions', COUNT(*) FROM dgidb_interactions
UNION ALL SELECT 'dgidb_interaction_types', COUNT(*) FROM dgidb_interaction_types
UNION ALL SELECT 'dgidb_gene_categories', COUNT(*) FROM dgidb_gene_categories
UNION ALL SELECT 'ttd_drugs', COUNT(*) FROM ttd_drugs
UNION ALL SELECT 'ttd_targets', COUNT(*) FROM ttd_targets
UNION ALL SELECT 'ttd_drug_target_mapping', COUNT(*) FROM ttd_drug_target_mapping
UNION ALL SELECT 'compound_xrefs', COUNT(*) FROM compound_xrefs
UNION ALL SELECT 'target_xrefs', COUNT(*) FROM target_xrefs;

-- Check mapping success rates
SELECT
    'DGIdb drugs with molregno' AS metric,
    ROUND(100.0 * SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 2) AS percentage
FROM dgidb_drugs
UNION ALL
SELECT
    'DGIdb genes with tid',
    ROUND(100.0 * SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 2)
FROM dgidb_genes
UNION ALL
SELECT
    'TTD drugs with molregno',
    ROUND(100.0 * SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 2)
FROM ttd_drugs
UNION ALL
SELECT
    'TTD targets with tid',
    ROUND(100.0 * SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 2)
FROM ttd_targets;

-- Test unified view (should show all 3 sources)
SELECT source, COUNT(*) AS interactions FROM unified_drug_targets GROUP BY source;

-- Test known compounds
SELECT chembl_id, pref_name,
    (SELECT COUNT(*) FROM unified_drug_targets WHERE chembl_id = md.chembl_id) AS total_interactions
FROM molecule_dictionary md
WHERE chembl_id IN ('CHEMBL25', 'CHEMBL428', 'CHEMBL1201631')
ORDER BY chembl_id;

-- Check import metadata
SELECT * FROM import_metadata;
```

### 7.2 Run Validation

```bash
sqlite3 -header -column chembl_extended.db < scripts/validate_database.sql
```

### 7.3 Expected Healthy Ranges

| Metric | Expected Range | Notes |
|--------|---------------|-------|
| molecule_dictionary | ~2.4-2.9M rows | ChEMBL base |
| activities | ~20-24M rows | ChEMBL base |
| DGIdb drugs → ChEMBL | **20-40%** | Via ChEMBL ID extraction + name matching |
| DGIdb genes → ChEMBL | **30-50%** | Via UniProt gene symbol mapping |
| TTD drugs → ChEMBL | 30-50% | Via InChIKey + ChEBI |
| TTD targets → ChEMBL | 40-70% | Via UniProt entry name mapping |
| dgidb_interaction_types | **>100,000 rows** | Should be populated |
| dgidb_gene_categories (non-empty) | **>50,000** | Should have category values |
| Unified view sources | **All 3 present** | ChEMBL, DGIdb, TTD |
| Compounds in all 3 sources | 100-500 | Cross-database overlap |
| import_metadata | 2 rows | TTD, DGIdb |


---

## Phase 8: R Integration Test

### 8.1 Test with drugTargetInteractions

Create `~/bigdata/drug_discovery_db/scripts/test_integration.R`:

```r
library(RSQLite)
library(DBI)

drugdb_dir <- Sys.getenv("DRUGDB_DIR", unset = path.expand("~/bigdata/drug_discovery_db"))
db_path <- file.path(drugdb_dir, "chembl_extended.db")

cat("Database path:", db_path, "\n")
con <- dbConnect(SQLite(), db_path)

cat("Test 1: Query metformin across all sources\n")
result <- dbGetQuery(con, "
  SELECT source, target_name, activity_type, activity_value, interaction_score
  FROM unified_drug_targets
  WHERE chembl_id = 'CHEMBL1431'
  LIMIT 20
")
print(result)

cat("\nTest 2: Top druggable targets\n")
result <- dbGetQuery(con, "
  SELECT * FROM druggable_targets
  WHERE druggability_categories IS NOT NULL
  ORDER BY interaction_count DESC
  LIMIT 10
")
print(result)

cat("\nTest 3: Disease associations\n")
result <- dbGetQuery(con, "
  SELECT * FROM target_disease_associations
  WHERE uniprot = 'P31749'
  LIMIT 10
")
print(result)

cat("\nTest 4: Compound summary for rapamycin\n")
result <- dbGetQuery(con, "
  SELECT * FROM compound_summary
  WHERE chembl_id = 'CHEMBL1201631'
")
print(result)

dbDisconnect(con)
cat("\nAll tests complete!\n")
```

### 8.2 Run R Test

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
Rscript ${DRUGDB_DIR}/scripts/test_integration.R
```

---

## Phase 9: Schema Visualization

### 9.1 Install Dependencies

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
conda install -c conda-forge graphviz python-graphviz -y
```

### 9.2 Generate the Diagram

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
cd ${DRUGDB_DIR}

# Default: PNG output
python3 scripts/visualize_schema.py

# SVG (scalable)
python3 scripts/visualize_schema.py --format svg

# Compact mode: table names only
python3 scripts/visualize_schema.py --no-columns
```

---

## Phase 10: PubChem Cross-Reference and Tanimoto Validation

This phase validates all cross-database drug mappings using structural fingerprint
similarity (Morgan ECFP4 Tanimoto). It detects false positives introduced by
name-based matching (e.g., a DGIdb drug name matching the wrong ChEMBL compound).

**Why it matters:** Name matching is inherently ambiguous — drug names can be
synonyms, abbreviations, or salt form variants. Tanimoto ≥ 0.85 between the
DGIdb compound (from PubChem) and the ChEMBL compound confirms the match is
structurally sound. Scores < 0.40 flag likely false positives.

**Scope:**
- **DGIdb → ChEMBL name-matched pairs only** — scored with Tanimoto
- **TTD → ChEMBL InChIKey/ChEBI matches** — structurally exact by definition;
  Tanimoto is not computed (stored as `not_computed`)

### 10.1 Install RDKit

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh
conda install -c conda-forge rdkit -y

# Verify
python -c "from rdkit import Chem; from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator; print('RDKit OK')"
```

### 10.2 Run build_pubchem_xref.py

This script does three things in order:
1. Downloads the **UniChem** bulk ChEMBL↔PubChem CID mapping (~150 MB) and
   populates `compound_pubchem_xref` with ~2.8 M exact structural equivalences
2. Adds TTD P1-03 PubChem CIDs to `compound_pubchem_xref` for TTD-linked drugs
3. Populates `cross_dataset_drug_map` with all DGIdb and TTD drug→ChEMBL
   mappings, ready for Tanimoto scoring

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh

# Recommended: submit as SLURM job (PubChem API calls take ~30 min)
cat > ${DRUGDB_DIR}/scripts/run_pubchem_xref.sh << 'EOF'
#!/bin/bash
#SBATCH --job-name=pubchem_xref
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.err

source ~/bigdata/drug_discovery_db/setup_env.sh
cd ${DRUGDB_DIR}
python scripts/build_pubchem_xref.py
EOF

sbatch ${DRUGDB_DIR}/scripts/run_pubchem_xref.sh
squeue -u $USER

# Or run interactively (in a screen/tmux session):
# python ${DRUGDB_DIR}/scripts/build_pubchem_xref.py
```

**Flags:**
- `--skip-unichem` — skip UniChem download if `unichem_chembl_pubchem.txt.gz`
  is already cached in `downloads/`
- `--skip-api` — skip PubChem name API lookups (use when re-running)
- `--skip-expand` — skip updating `ttd_drugs`/`dgidb_drugs` with new PubChem CIDs

### 10.3 Run compute_tanimoto.py

This script fetches SMILES for each name-matched DGIdb drug from PubChem,
computes Morgan ECFP4 fingerprints for both the DGIdb and ChEMBL compounds,
and writes a Tanimoto score and verdict back to `cross_dataset_drug_map`.

```bash
source ~/bigdata/drug_discovery_db/setup_env.sh

# Recommended: submit as SLURM job (~45-90 min for ~9000 pairs)
cat > ${DRUGDB_DIR}/scripts/run_tanimoto.sh << 'EOF'
#!/bin/bash
#SBATCH --job-name=tanimoto
#SBATCH --time=02:00:00
#SBATCH --mem=8G
#SBATCH --output=%x_%j.log
#SBATCH --error=%x_%j.err

source ~/bigdata/drug_discovery_db/setup_env.sh
cd ${DRUGDB_DIR}
python scripts/compute_tanimoto.py
EOF

sbatch ${DRUGDB_DIR}/scripts/run_tanimoto.sh

# Test first with a dry run on 50 pairs
python ${DRUGDB_DIR}/scripts/compute_tanimoto.py --dry-run --limit=50
```

**Flags:**
- `--dry-run` — print results without writing to the database
- `--limit=N` — process only N pairs (for testing)
- `--batch-size=N` — commit frequency; default 100

### 10.4 Tanimoto Verdicts and Thresholds

| Verdict | Tanimoto Range | Meaning | Action |
|---------|---------------|---------|--------|
| `confirmed` | ≥ 0.85 | Same compound or very close analogue | Trust the mapping |
| `similar_warn` | 0.40 – 0.85 | Structurally related but not identical | Review manually; may be a salt form or analogue |
| `false_positive` | < 0.40 | Wrong match — unrelated compounds | Exclude from downstream analysis |
| `no_structure` | NULL | No SMILES available for either compound | Cannot score; treat as unverified |
| `not_computed` | NULL | InChIKey/ChEBI match (exact by definition) | No scoring needed |

**Fingerprint:** Morgan ECFP4 (radius=2, 2048 bits) — industry standard for
drug-likeness and scaffold similarity. Implemented via RDKit
`GetMorganGenerator(radius=2, fpSize=2048)`.

### 10.5 Querying Validation Results

```sql
-- Summary of all cross-dataset mappings and their Tanimoto verdicts
SELECT source_db, match_method, tanimoto_verdict, COUNT(*) AS n,
       ROUND(AVG(tanimoto), 3) AS avg_tanimoto
FROM cross_dataset_drug_map
GROUP BY source_db, match_method, tanimoto_verdict
ORDER BY source_db, n DESC;

-- List false positives (name matched but wrong compound)
SELECT cdm.source_drug_id, md.pref_name AS chembl_name,
       cdm.match_method, cdm.tanimoto
FROM cross_dataset_drug_map cdm
JOIN molecule_dictionary md ON cdm.molregno = md.molregno
WHERE cdm.tanimoto_verdict = 'false_positive'
ORDER BY cdm.tanimoto ASC;

-- Confirmed DGIdb→ChEMBL drug links (safe to use in analysis)
SELECT dd.drug_name, md.pref_name AS chembl_name, md.chembl_id,
       cdm.tanimoto, cdm.match_method
FROM cross_dataset_drug_map cdm
JOIN dgidb_drugs dd ON cdm.source_drug_id = dd.dgidb_drug_id
JOIN molecule_dictionary md ON cdm.molregno = md.molregno
WHERE cdm.source_db = 'DGIdb'
  AND cdm.tanimoto_verdict = 'confirmed'
LIMIT 20;

-- mapping_validation view (combines all mapping signals)
SELECT * FROM mapping_validation LIMIT 10;
```

### 10.6 Database Statistics Report (Actual Results)

The following statistics are from the live database as of 2026-03-06.

#### Overall Database Scale

| Component | Count / Size |
|-----------|-------------|
| Database file size | **27.9 GB** |
| ChEMBL 36 molecules | 2,878,135 |
| ChEMBL targets | 17,803 |
| ChEMBL assays | 1,890,749 |
| ChEMBL bioactivities | 24,267,312 |
| ChEMBL approved drugs (max_phase=4) | 4,005 |
| ChEMBL drug indications | 59,954 |
| ChEMBL mechanisms of action | 7,568 |

#### TTD Integration

| Metric | Value | Interpretation |
|--------|-------|----------------|
| TTD targets imported | 4,298 | Full TTD 2024 target set |
| TTD drugs imported | 42,938 | Full TTD 2024 drug catalog |
| TTD drug-target pairs | 45,219 | Mechanistic links (DRUGINFO lines from P1-01) |
| TTD diseases | 93,256 records (2,350 unique) | ICD-11 disease associations |
| **TTD drugs → ChEMBL match rate** | **20,311 / 42,938 = 47.3%** | Expected; TTD lacks ChEMBL IDs — matched via InChIKey and ChEBI |
| — InChIKey matches | 20,464 | High-confidence structural match |
| — PubChem CID matches | 95 | CID-bridged match via compound_pubchem_xref |
| **TTD targets → ChEMBL tid match rate** | **2,439 / 4,298 = 56.75%** | Via UniProt entry name → accession → ChEMBL component_sequences |
| TTD drug-target pairs (both sides matched) | **24,673** | Fully resolved mechanistic links usable in queries |

TTD target classification (imported as-is):

| Target Type | Count |
|-------------|-------|
| Literature-reported | 1,845 |
| Clinical trial | 1,327 |
| Successful | 802 |
| Patented-recorded | 184 |
| Discontinued | 83 |
| Preclinical | 57 |

The 47.3% TTD drug match rate reflects an inherent data gap: TTD's crossmatching
file (P1-03) provides PubChem and ChEBI IDs but **no ChEMBL IDs**. The unmatched
52.7% consists largely of investigative/patented compounds without published
InChIKeys or ChEBI annotations.

#### DGIdb Integration

| Metric | Value | Interpretation |
|--------|-------|----------------|
| DGIdb drugs imported | 31,649 | Unique after deduplication of 81,562 raw claims |
| DGIdb genes imported | 5,011 | Human gene targets |
| DGIdb interactions imported | 90,054 | Drug-gene interaction records |
| DGIdb interaction types recorded | 31,891 | Annotated with pharmacological direction |
| **DGIdb drugs → ChEMBL match rate** | **11,332 / 31,649 = 35.8%** | Via 6-strategy matching cascade (see Phase 4.1) |
| **DGIdb genes → ChEMBL tid match rate** | **3,067 / 5,011 = 61.2%** | Via gene symbol → UniProt → ChEMBL target_components |
| DGIdb interactions (both sides matched) | **48,116 / 81,306 = 59.2%** | Interactions with both drug and gene resolved to ChEMBL entities |

Top DGIdb interaction types:

| Type | Count |
|------|-------|
| inhibitor | 18,399 |
| agonist | 5,843 |
| blocker | 1,818 |
| modulator | 1,237 |
| positive modulator | 1,039 |

**Why DGIdb drug matching is 35.8% (not ~0%):** DGIdb 5.0 does not provide
ChEMBL IDs in its TSV exports. The v2 import script recovers matches through
a 6-strategy cascade: (1) extract "CHEMBL####" from `drug_claim_name`, (2) from
`drug_name`, (3–6) case-insensitive and normalized name matching against ChEMBL
`pref_name` and synonyms. Strategy 1 alone recovers the majority of matches.

#### Tanimoto Validation Results (DGIdb Name-Matched Pairs)

| Verdict | Count | % of Scoreable | Avg Tanimoto | Min | Max | Interpretation |
|---------|-------|---------------|-------------|-----|-----|----------------|
| **confirmed** | **8,326** | **91.3%** | 0.998 | 0.851 | 1.000 | Same compound — mapping is correct |
| **similar_warn** | **646** | **7.1%** | 0.662 | 0.400 | 0.849 | Structurally related; likely salt form or analogue — review before use |
| **false_positive** | **151** | **1.7%** | 0.249 | 0.000 | 0.397 | Wrong compound matched by name — exclude from analysis |
| no_structure | 2,209 | — | — | — | — | No SMILES available; cannot score |

Total name-matched DGIdb pairs scored: **9,123** (= confirmed + similar_warn + false_positive)
Pairs with no available SMILES: **2,209** (24.2% of 11,332 matched drugs)

**Key takeaway:** 91.3% of scoreable DGIdb→ChEMBL name matches are structurally
confirmed (avg Tanimoto = 0.998, near-perfect). Only 1.7% are outright false
positives. This validates the name-matching approach as reliable and flags a
small, identifiable set of incorrect mappings for exclusion.

TTD mappings (all `not_computed` since InChIKey/ChEBI are structurally exact):

| Source | Method | Count |
|--------|--------|-------|
| TTD | inchikey | 20,464 |
| TTD | pubchem_cid | 95 |

#### PubChem Cross-Reference Coverage

| Metric | Value |
|--------|-------|
| Total compound_pubchem_xref records | 2,791,352 |
| Unique ChEMBL molecules with PubChem CID | 2,758,928 / 2,878,135 = **95.9%** |
| Source: UniChem bulk mapping | 2,791,187 |
| Source: TTD P1-03 | 165 |

95.9% of all ChEMBL molecules are bridged to PubChem, enabling CID-based
compound lookup and verification across external resources.

#### Cross-Database Entity Coverage

| ChEMBL Entity | Linked to TTD | Linked to DGIdb | Coverage |
|---------------|--------------|-----------------|---------|
| Molecules (molregno) | 20,311 | 10,914 | Complementary sets |
| Targets (tid) | 1,898 | 2,469 | Substantial overlap with ChEMBL's 17,803 targets |

### 10.7 SLURM Job Dependency (Full Pipeline)

```bash
# Run after Phase 6 ETL completes:
JID1=$(sbatch --parsable scripts/run_pubchem_xref.sh)
JID2=$(sbatch --parsable --dependency=afterok:${JID1} scripts/run_tanimoto.sh)
echo "PubChem xref job: ${JID1}  |  Tanimoto job: ${JID2}"
squeue -u $USER
```

### 10.8 Validate Tanimoto Results

```bash
sqlite3 ${DRUGDB_DIR}/chembl_extended.db << 'EOF'
SELECT tanimoto_verdict, COUNT(*) AS n,
       ROUND(AVG(tanimoto),3) AS avg_tan
FROM cross_dataset_drug_map
WHERE source_db='DGIdb' AND tanimoto IS NOT NULL
GROUP BY tanimoto_verdict ORDER BY n DESC;
EOF
```

Expected output (matching actual results):

```
confirmed     8326   0.998
similar_warn   646   0.662
false_positive 151   0.249
```

---

## Phase 11: Enhanced Drug Matching (InChIKey) and Target Sequence Similarity

This phase adds two new validation and coverage layers:

1. **InChIKey-based DGIdb drug matching** — uses PubChem CIDs to fetch InChIKeys,
   then matches against ChEMBL's `compound_structures.standard_inchi_key` for
   structural identity (higher confidence than name matching).
2. **Protein sequence similarity for gene targets** — validates existing
   DGIdb/TTD → ChEMBL target mappings via pairwise protein sequence alignment,
   and recovers unmapped targets via sequence search.

### 11.1 Install BioPython

```bash
# BioPython is required for protein sequence alignment (BLOSUM62 + PairwiseAligner)
/rhome/bamba002/.conda/envs/drugdb/bin/pip install biopython

# Verify
/rhome/bamba002/.conda/envs/drugdb/bin/python -c "from Bio.Align import PairwiseAligner, substitution_matrices; substitution_matrices.load('BLOSUM62'); print('BioPython OK')"
```

### 11.2 Scripts

| Script | Purpose | Runtime |
|--------|---------|---------|
| `enhance_dgidb_matching.py` | PubChem CID → InChIKey → ChEMBL matching for unmapped DGIdb drugs | ~2-6h (PubChem API rate-limited) |
| `target_seq_similarity.py` | Protein sequence alignment for target mapping validation + recovery | ~2-12h (alignment-intensive) |

#### enhance_dgidb_matching.py

**Problem:** DGIdb TSV files contain **no structural identifiers** (no InChIKey, SMILES,
or PubChem CID). The Phase 4 import uses name-based matching only (35.8% match rate).

**Approach:** Two-hop structural matching for unmapped DGIdb drugs:
1. **Collect PubChem CIDs** — from prior `build_pubchem_xref.py` name lookups, or
   fetch new ones via PubChem name API
2. **Fetch InChIKeys** from PubChem batch API (`/compound/cid/{CID1,CID2,...}/property/InChIKey/JSON`,
   up to 100 CIDs per request)
3. **Match InChIKey** against `compound_structures.standard_inchi_key` in ChEMBL
4. **CID bridge fallback** — for drugs without InChIKey match, try `compound_pubchem_xref`
   CID → molregno bridge

Updates `dgidb_drugs.molregno` and `cross_dataset_drug_map` with match methods
`'pubchem_inchikey'` or `'pubchem_cid'`.

**Flags:**
- `--skip-api` — skip PubChem name lookups for new CIDs (use existing CIDs only)
- `--batch-size N` — PubChem batch size for InChIKey lookups (default: 100)

**Note on InChIKey for DGIdb:** Since DGIdb has zero structural identifiers, InChIKey
matching requires a name → PubChem CID → InChIKey two-hop. The InChIKey match itself is
structurally exact, but the name → CID step introduces the same ambiguity as direct name
matching. The value is that when the chain succeeds, you get structural certainty
(Tanimoto ≡ 1.0 by definition).

#### target_seq_similarity.py

**Problem:** The 3,067 DGIdb gene and 2,439 TTD target mappings to ChEMBL are based
on identifier chains (gene symbol → UniProt accession → ChEMBL tid) with no validation.
Additionally, ~1,944 DGIdb genes and ~1,859 TTD targets remain unmapped. ChEMBL has
12,785 protein sequences in `component_sequences` (99.4% coverage).

**Phase A — Validate existing mappings:**
For each mapped DGIdb/TTD target:
1. Resolve source UniProt accession (gene symbol → accession or entry name → accession)
2. Compare against ChEMBL's accession for that tid
3. If same accession → `confirmed` (identity = 1.0)
4. If different accessions → fetch sequences from UniProt API, compute pairwise
   alignment using BioPython's `PairwiseAligner` with BLOSUM62 scoring matrix

**Phase B — Recover unmapped targets:**
1. Resolve UniProt accession for unmapped DGIdb/TTD targets
2. Check if accession already exists in ChEMBL (direct recovery)
3. For remaining: fetch sequence from UniProt, search against ChEMBL sequences
   (length-filtered, up to 200 candidates per query)

**Sequence cleaning:** Non-standard amino acids are handled before alignment:
`U` (selenocysteine) → `C`, `O` (pyrrolysine) → `K`, and `B/Z/X/J` are stripped.
This prevents `ValueError` from BLOSUM62 alphabet mismatches.

**Verdicts** (stored in `cross_dataset_target_map.sequence_verdict`):

| Verdict | Identity Range | Meaning |
|---------|---------------|---------|
| `confirmed` | ≥ 90% | Same or near-identical protein |
| `homolog_warn` | 40–90% | Related protein family; may be valid |
| `mismatch` | < 40% | Likely wrong mapping |
| `no_sequence` | NULL | Sequence not available |

**Flags:**
- `--skip-api` — skip UniProt API sequence fetches (use only DB sequences)
- `--skip-recovery` — skip Phase B (validation only, much faster)
- `--max-recovery N` — limit number of unmapped targets to search
- `--identity-only` — only check accession identity, skip alignments

### 11.3 New Table: cross_dataset_target_map

```sql
CREATE TABLE IF NOT EXISTS cross_dataset_target_map (
    map_id INTEGER PRIMARY KEY AUTOINCREMENT,
    source_db TEXT NOT NULL,              -- 'DGIdb' or 'TTD'
    source_target_id TEXT NOT NULL,       -- dgidb_gene_id or ttd_target_id
    tid INTEGER NOT NULL,                 -- ChEMBL target
    match_method TEXT NOT NULL,           -- 'gene_symbol', 'uniprot_accession', 'sequence_similarity'
    source_accession TEXT,                -- UniProt accession from source
    chembl_accession TEXT,                -- UniProt accession in ChEMBL
    sequence_identity REAL,              -- fraction identity from alignment (0.0-1.0)
    alignment_score REAL,                -- raw BLOSUM62 alignment score
    sequence_verdict TEXT,               -- 'confirmed', 'homolog_warn', 'mismatch', 'no_sequence'
    UNIQUE (source_db, source_target_id)
);
```

### 11.4 SLURM Submission

```bash
cd ~/bigdata/drug_discovery_db

# Submit all jobs (jobs 1 & 2 run in parallel, job 3 depends on job 1):
bash scripts/submit_enhanced_matching.sh

# Or submit individually:
sbatch scripts/run_dgidb_inchikey.sh              # Job 1: InChIKey matching (6h, 8G)
sbatch scripts/run_target_similarity.sh            # Job 2: Sequence similarity (12h, 16G)
sbatch --dependency=afterok:JOB1 scripts/run_tanimoto.sh  # Job 3: Tanimoto re-score
```

| Job | Script | Time | Memory | Dependency |
|-----|--------|------|--------|------------|
| 1. `dgidb_inchikey` | `enhance_dgidb_matching.py` | 6h | 8G | none |
| 2. `target_sim` | `target_seq_similarity.py` | 12h | 16G | none |
| 3. `tanimoto` | `compute_tanimoto.py` | 4h | 8G | after Job 1 |

**Flags forwarded by `submit_enhanced_matching.sh`:**
- `--skip-api` — skip all PubChem/UniProt API calls (fast re-run with existing data)
- `--skip-recovery` — skip target recovery Phase B
- `--no-tanimoto` — skip Tanimoto re-run (Job 3)

### 11.5 Querying Target Validation Results

```sql
-- Summary of target mapping validation by source and verdict
SELECT source_db, sequence_verdict, COUNT(*) AS n,
       ROUND(AVG(sequence_identity), 3) AS avg_identity
FROM cross_dataset_target_map
GROUP BY source_db, sequence_verdict
ORDER BY source_db, n DESC;

-- List mismatched targets (likely wrong mappings)
SELECT ctm.source_db, ctm.source_target_id, ctm.source_accession,
       ctm.chembl_accession, ctm.sequence_identity,
       td.pref_name AS chembl_target_name
FROM cross_dataset_target_map ctm
JOIN target_dictionary td ON ctm.tid = td.tid
WHERE ctm.sequence_verdict = 'mismatch'
ORDER BY ctm.sequence_identity ASC;

-- Recovered targets (newly mapped via sequence similarity)
SELECT ctm.source_db, ctm.source_target_id, ctm.sequence_identity,
       td.pref_name AS chembl_target_name
FROM cross_dataset_target_map ctm
JOIN target_dictionary td ON ctm.tid = td.tid
WHERE ctm.match_method = 'sequence_similarity'
ORDER BY ctm.sequence_identity DESC;

-- Updated DGIdb drug matching summary (after InChIKey enhancement)
SELECT match_method, COUNT(*) AS n, pubchem_verdict
FROM cross_dataset_drug_map
WHERE source_db = 'DGIdb'
GROUP BY match_method, pubchem_verdict
ORDER BY n DESC;
```

---

## Summary Checklist (Skylark HPC Workflow)

| Step | Command | Status |
|------|---------|--------|
| **Setup** | | |
| Check disk space | `df -h ~/bigdata/` | [ ] |
| Load anaconda module | `module load anaconda/2021.11-py39_0` | [ ] |
| Create conda environment | `conda create -n drugdb python=3.11 sqlite pandas requests tqdm -c conda-forge -y` | [ ] |
| Test conda env | `conda activate drugdb && which sqlite3` | [ ] |
| Create directories | `mkdir -p ~/bigdata/drug_discovery_db/{downloads,scripts,logs}` | [ ] |
| Create setup_env.sh | See Phase 1.4 | [ ] |
| **Downloads** | | |
| Download ChEMBL 36 (~25GB) | `sbatch scripts/download_chembl.sh` or `wget` in screen | [ ] |
| Extract ChEMBL | `sbatch scripts/extract_chembl.sh` | [ ] |
| Verify ChEMBL | `sqlite3 chembl_extended.db "SELECT COUNT(*) FROM molecule_dictionary;"` | [ ] |
| Download DGIdb | `wget` TSV files (small, direct download OK) | [ ] |
| Download TTD | `wget` P1-01 through P1-06 from `ttd.idrblab.cn/files/download/` | [ ] |
| Download UniProt entry name mapping | `wget` uniprot_human_idmapping.tsv (for TTD) | [ ] |
| **Download UniProt gene symbol mapping** | **`wget` uniprot_gene_to_accession.tsv (for DGIdb gene mapping)** | [ ] |
| **Create Scripts** | | |
| create_extension_tables.sql | Copy from Phase 3.1 to `scripts/` | [ ] |
| import_dgidb.py | **Copy from Phase 4.1 (v2 - fixed) to `scripts/`** | [ ] |
| import_ttd.py | Copy from Phase 4.2 to `scripts/` | [ ] |
| build_pubchem_mapping.py | Copy from Phase 4.3 to `scripts/` (optional) | [ ] |
| build_pubchem_xref.py | Copy from Phase 10.2 to `scripts/` | [ ] |
| compute_tanimoto.py | Copy from Phase 10.3 to `scripts/` | [ ] |
| enhance_dgidb_matching.py | Copy from Phase 11.2 to `scripts/` | [ ] |
| target_seq_similarity.py | Copy from Phase 11.2 to `scripts/` | [ ] |
| create_views.sql | Copy from Phase 5.1 to `scripts/` | [ ] |
| validate_database.sql | Copy from Phase 7.1 to `scripts/` | [ ] |
| test_integration.R | Copy from Phase 8.1 to `scripts/` (optional) | [ ] |
| run_etl_pipeline.sh | Copy from Phase 6.2 to `scripts/` | [ ] |
| **Execute** | | |
| Submit ETL job | `cd ~/bigdata/drug_discovery_db && sbatch scripts/run_etl_pipeline.sh` | [ ] |
| Monitor job | `squeue -u $USER` | [ ] |
| Check logs | `tail -f ~/bigdata/drug_discovery_db/etl_pipeline_*.log` | [ ] |
| **Validate** | | |
| Check table counts | `sqlite3 chembl_extended.db < scripts/validate_database.sql` | [ ] |
| **Verify DGIdb mapping >20%** | **Check drug + gene mapping percentages** | [ ] |
| **Verify 3 sources in unified view** | **Should show ChEMBL, DGIdb, TTD** | [ ] |
| Test R integration | `Rscript scripts/test_integration.R` (optional) | [ ] |
| **PubChem + Tanimoto** | | |
| Install RDKit | `conda install -c conda-forge rdkit -y` | [ ] |
| Run PubChem xref | `sbatch scripts/run_pubchem_xref.sh` | [ ] |
| Run Tanimoto scoring | `sbatch scripts/run_tanimoto.sh` (after pubchem_xref) | [ ] |
| **Verify Tanimoto results** | **`confirmed` ≥ 90%, `false_positive` < 5% of scoreable pairs** | [ ] |
| **Enhanced Matching + Target Similarity** | | |
| Install BioPython | `pip install biopython` (in drugdb env) | [ ] |
| Run full pipeline | `bash scripts/submit_enhanced_matching.sh` | [ ] |
| Verify InChIKey matches | Query `cross_dataset_drug_map WHERE match_method='pubchem_inchikey'` | [ ] |
| Verify target validation | Query `cross_dataset_target_map` for verdict distribution | [ ] |
| **Check target mismatches** | **Inspect `sequence_verdict='mismatch'` entries** | [ ] |

---

## Troubleshooting Notes

### DGIdb-Specific Issues

1. **DGIdb drugs → ChEMBL mapping is 0%**: The v1 import script only tried matching `drug_name` against ChEMBL `pref_name`. This fails because:
   - Many DGIdb `drug_name` values are empty (data primarily in `drug_claim_name`)
   - DGIdb sources like ChEMBL itself use ChEMBL IDs as `drug_claim_name` (e.g., "CHEMBL25")
   - Salt forms differ between databases
   **Fix**: Use the v2 script (Phase 4.1) which has 6-strategy matching including ChEMBL ID extraction.

2. **DGIdb missing from unified view (0 rows)**: The v1 script used `drug_claim_name` as the join key between `dgidb_drugs` and `dgidb_interactions`. But `drug_claim_name` values differ between `drugs.tsv` and `interactions.tsv` (they come from different source claims).
   **Fix**: The v2 script uses `drug_name` as the canonical ID and builds a registry to resolve cross-file references.

3. **dgidb_interaction_types has 0 rows**: Column name mismatch. DGIdb versions may use `interaction_types` (plural) or `interaction_type` (singular), and values may use `,` or `|` as separators.
   **Fix**: The v2 script auto-detects column names and handles both separators.

4. **dgidb_gene_categories all empty**: Column names for `category` and `source_db_name` may differ across DGIdb versions.
   **Fix**: The v2 script auto-detects column names with multiple fallback candidates.

5. **DGIdb genes → ChEMBL mapping is 0%**: The v1 script had `tid = None` as a placeholder.
   **Fix**: The v2 script maps gene symbols to ChEMBL tids via: gene_symbol → UniProt accession → ChEMBL tid. Requires `uniprot_gene_to_accession.tsv` (see Phase 2.3).

6. **DGIdb TSV format changes**: DGIdb 5.0 does **NOT** have a `drug_chembl_id` column. Check column names with `head -1 dgidb_drugs.tsv | tr '\t' '\n'`.

7. **DGIdb HTML contamination**: Downloads sometimes have HTML prepended. The `read_dgidb_tsv()` function handles this automatically. If files are completely HTML (no TSV data), re-download from `https://dgidb.org/downloads`.

### TTD-Specific Issues

8. **TTD download URLs**: The old `db.idrblab.net` URLs return HTML. Always use `https://ttd.idrblab.cn/files/download/FILENAME`. Verify with `head -5 P1-01-TTD_target_download.txt`.

9. **TTD P1-05 parsing returns 0 records**: P1-05 uses FLAT format (field key in column 0, no record ID). The header filter must use `line.startswith('TTD -')` (NOT `line.startswith('TTD')`) to avoid skipping `TTDDRUID` record delimiters.

10. **TTD UniProt entry names vs accessions**: TTD stores entry names (e.g., `FGFR1_HUMAN`), ChEMBL stores accessions (e.g., `P11362`). Requires `uniprot_human_idmapping.tsv` (see Phase 2.4). If target mapping is 0%, verify the file exists.

11. **TTD-to-ChEMBL drug mapping**: P1-03 does **NOT** contain ChEMBL IDs. Uses InChIKey (P1-02) and ChEBI (P1-03) matching. Expected rate: ~40-50%.

12. **ChEMBL chebi_par_id column**: Some ChEMBL versions lack this column. The script auto-detects via PRAGMA.

### HPC-Specific Issues

13. **SLURM conda activation**: Non-interactive shells require `eval "$(conda shell.bash hook)"` before `conda activate`.

14. **`date: command not found` in SLURM jobs**: The conda environment can shadow system commands like `date`. Use `/bin/date` instead of `date` in SLURM scripts.

14. **Disk quota exceeded**: Check with `quota -s` and `df -h ~/bigdata/`.

15. **SQLite locking errors**: SQLite supports one writer at a time. Run import jobs sequentially. Consider `PRAGMA journal_mode=WAL;` for better concurrency.

16. **Memory usage**: Ensure at least 8GB RAM when running queries on the ~30GB database.

---

## Estimated Database Size

| Component | Estimated Size |
|-----------|---------------|
| ChEMBL 36 base | ~25 GB |
| TTD extension | ~500 MB |
| DGIdb extension | ~500 MB |
| Aging annotations | ~100 MB |
| Indexes | ~3 GB |
| **Total** | **~30 GB** |

---

## Data Sources and Downloads

| Database | URL | Format | License |
|----------|-----|--------|---------|
| ChEMBL 36 (July 2025) | ftp://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/ | SQLite | CC BY-SA 3.0 |
| TTD | https://ttd.idrblab.cn/full-data-download | 3-col TSV (+ flat for P1-05) | Academic free |
| DGIdb 5.0 | https://dgidb.org/downloads | TSV, GraphQL API | Open (MIT) |
| GenAge | https://genomics.senescence.info/genes/download.html | CSV | Academic free |
| DrugAge | https://genomics.senescence.info/drugs/download.html | CSV | Academic free |
| UniProt (entry names) | REST API (see Phase 2.4) | TSV | CC BY 4.0 |
| UniProt (gene symbols) | REST API (see Phase 2.3) | TSV | CC BY 4.0 |

### TTD File Reference

**Download URL pattern:** `https://ttd.idrblab.cn/files/download/FILENAME`

| File | Format | Content | Used By |
|------|--------|---------|---------|
| P1-01 | 3-col | Targets + drug-target links (DRUGINFO) | `import_ttd.py` |
| P1-02 | 3-col | Drug records with InChIKey (DRUGINKE) | `import_ttd.py` |
| P1-03 | 3-col | External DB IDs (NO ChEMBL IDs) | `import_ttd.py` |
| P1-04 | 3-col | Drug synonyms | Optional |
| P1-05 | **Flat** | Drug-disease associations (ICD-11) | `import_ttd.py` |
| P1-06 | 3-col | Target-disease associations | `import_ttd.py` |

### DGIdb Import v2 - Mapping Strategy Summary

| Strategy | Source | Method | Expected Impact |
|----------|--------|--------|-----------------|
| 1. ChEMBL ID from claim_name | drugs.tsv `drug_claim_name` | Extract "CHEMBL####" prefix | **Highest** (many sources use ChEMBL IDs) |
| 2. ChEMBL ID from drug_name | drugs.tsv `drug_name` | Extract "CHEMBL####" prefix | Low |
| 3. Exact drug_name match | drugs.tsv `drug_name` | Case-insensitive match vs ChEMBL pref_name + synonyms | Moderate |
| 4. Exact claim_name match | drugs.tsv `drug_claim_name` | Case-insensitive match vs ChEMBL pref_name + synonyms | Low-moderate |
| 5. Normalized drug_name | drugs.tsv `drug_name` | Strip salt forms, parentheticals | Low |
| 6. Normalized claim_name | drugs.tsv `drug_claim_name` | Strip salt forms, parentheticals | Low |

