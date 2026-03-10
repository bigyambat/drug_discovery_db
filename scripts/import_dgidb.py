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
