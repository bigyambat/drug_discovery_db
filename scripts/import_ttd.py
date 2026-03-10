#!/usr/bin/env python3
"""
Import TTD data into ChEMBL extension tables.

Download from: https://ttd.idrblab.cn/full-data-download
Working URL pattern: https://ttd.idrblab.cn/files/download/FILENAME
(The old db.idrblab.net URLs return HTML from a JS SPA - do NOT use those)

TTD file format: 3-column tab-separated key-value pairs.
  Column 0: Record ID (e.g., T12345 for targets, D0ABC1 for drugs)
  Column 1: Field key (e.g., TARGNAME, DRUGINFO, UNIPROID)
  Column 2+: Field value(s) (may span additional tab-separated columns)

Records are delimited by the appearance of a new ID in column 0.
Drug-target relationships are embedded in P1-01 via DRUGINFO lines.

IMPORTANT: P1-05 uses a DIFFERENT format (field-key-first, no record ID prefix):
  Column 0: Field key (TTDDRUID, DRUGNAME, INDICATI)
  Column 1+: Values

Files used:
  P1-01-TTD_target_download.txt  - Targets + drug-target links (DRUGINFO lines)
  P1-02-TTD_drug_download.txt    - Drug records (includes InChIKey via DRUGINKE)
  P1-03-TTD_crossmatching.txt    - External DB IDs (ChEBI, PubChem - NO ChEMBL IDs)
  P1-05-Drug_disease.txt         - Drug-disease associations (flat format)
  P1-06-Target_disease.txt       - Target-disease associations (3-col format)

P1-02 field keys: DRUG__ID, TRADNAME, DRUGCOMP, THERCLAS, DRUGTYPE,
                   DRUGINCH (InChI), DRUGINKE (InChIKey), DRUGSMIL (SMILES),
                   HIGHSTAT (Highest clinical status)
P1-03 field keys: TTDDRUID, DRUGNAME, D_FOMULA, PUBCHCID, PUBCHSID,
                   CASNUMBE, CHEBI_ID, SUPDRATC, SUPDRCAS
                   (NOTE: P1-03 does NOT contain ChEMBL IDs)
P1-01 field keys: TARGETID, FORMERID, UNIPROID, TARGNAME, GENENAME,
                   TARGTYPE, SYNONYMS, FUNCTION, PDBSTRUC, BIOCLASS,
                   ECNUMBER, SEQUENCE, DRUGINFO
  DRUGINFO format:  TTD Drug ID | Drug Name | Clinical Status
P1-06 field keys: TARGETID, TARGNAME, INDICATI
  INDICATI format:  Clinical Status | Disease Entry | [ICD-11: CODE]
P1-05 field keys: TTDDRUID, DRUGNAME, INDICATI
  INDICATI format:  Disease Name | ICD-11: CODE | Clinical Status

IMPORTANT: TTD stores UniProt ENTRY NAMES (e.g., FGFR1_HUMAN) not accession IDs
(e.g., P11362). ChEMBL stores accessions. The bridge file 'uniprot_human_idmapping.tsv'
(downloaded in Phase 2.4) resolves entry names to accessions for target mapping.
"""

import sqlite3
import pandas as pd
from datetime import date
from collections import defaultdict
import os
import re

# Use environment variable if set, otherwise fall back to home directory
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
    """
    Parse TTD 3-column tab-separated key-value file into records.
    Used for: P1-01, P1-02, P1-03, P1-06

    Format per line: RECORD_ID<tab>FIELD_KEY<tab>VALUE [<tab>VALUE2 ...]
    Records are grouped by the ID in column 0.
    Some fields (e.g., DRUGINFO) may appear multiple times per record,
    so values are collected into lists.

    Extra columns beyond column 2 are joined with tab (preserving structure
    for fields like DRUGINFO and INDICATI that embed multiple values).
    """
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
            # Join all value columns with tab to preserve multi-value structure
            field_value = '\t'.join(p.strip() for p in parts[2:]).strip()

            if not record_id or not field_key:
                continue

            records[record_id][field_key].append(field_value)

    # Convert single-element lists to plain strings for convenience
    result = {}
    for rec_id, fields in records.items():
        result[rec_id] = {}
        for key, values in fields.items():
            if len(values) == 1:
                result[rec_id][key] = values[0]
            else:
                result[rec_id][key] = values  # Keep as list for multi-value fields
    return result


def parse_ttd_flat(filepath):
    """
    Parse TTD flat-format file where field key is in column 0 (no record ID prefix).
    Used for: P1-05-Drug_disease.txt

    Format:
      TTDDRUID<tab>DrugID
      DRUGNAME<tab>DrugName
      INDICATI<tab>Disease<tab>ICD-11: CODE<tab>ClinicalStatus
      (blank line between records)

    Records are delimited by TTDDRUID lines (start of a new drug record).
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

            # Detect new record via TTDDRUID
            if field_key == 'TTDDRUID':
                current_id = field_value.strip()
                continue

            if current_id and field_key and field_value:
                records[current_id][field_key].append(field_value)

    # Convert single-element lists to plain strings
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
    """
    Load UniProt entry name -> accession mapping from pre-downloaded file.

    IMPORTANT: TTD stores UniProt ENTRY NAMES (e.g., FGFR1_HUMAN) but
    ChEMBL stores ACCESSION IDs (e.g., P11362). This mapping bridges the gap.

    The file is downloaded in Phase 2.4 from UniProt REST API:
      wget -O uniprot_human_idmapping.tsv.gz \\
        "https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession%2Cid&query=%28organism_id%3A9606%29&compressed=true"
    """
    mapping_file = os.path.join(DOWNLOADS, "uniprot_human_idmapping.tsv")
    if not os.path.exists(mapping_file):
        print("  WARNING: uniprot_human_idmapping.tsv not found in downloads/.")
        print("  TTD target mapping will fail (entry names won't resolve to accessions).")
        print("  Download it with:")
        print('    wget -O downloads/uniprot_human_idmapping.tsv.gz \\')
        print('      "https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession%2Cid&query=%28organism_id%3A9606%29&compressed=true"')
        print("    gunzip downloads/uniprot_human_idmapping.tsv.gz")
        return {}

    mapping = {}
    with open(mapping_file, 'r') as f:
        header = f.readline()  # Skip header (Entry\tEntry Name)
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                accession = parts[0]    # e.g., P11362
                entry_name = parts[1]   # e.g., FGFR1_HUMAN
                mapping[entry_name] = accession
    print(f"  Loaded {len(mapping)} UniProt entry name -> accession mappings")
    return mapping


def get_uniprot_to_tid_mapping(conn):
    """
    Build UniProt to ChEMBL tid mapping, handling BOTH accession IDs AND entry names.

    IMPORTANT: TTD stores UniProt ENTRY NAMES (e.g., FGFR1_HUMAN) not
    accession IDs (e.g., P11362). ChEMBL stores accessions. This function:
      1. Builds accession -> tid from ChEMBL component_sequences
      2. Loads entry_name -> accession from UniProt mapping file
      3. Returns combined dict supporting both ID formats as keys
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
    print(f"  ChEMBL accession-to-tid: {len(acc_to_tid)} mappings")

    # Step 2: entry_name -> accession from UniProt mapping file
    entry_to_acc = load_uniprot_entry_to_accession_mapping()

    # Step 3: Build combined mapping {accession_or_entry_name: tid}
    combined = dict(acc_to_tid)  # Start with accession mappings
    entry_mapped = 0
    for entry_name, accession in entry_to_acc.items():
        if accession in acc_to_tid:
            combined[entry_name] = acc_to_tid[accession]
            entry_mapped += 1

    print(f"  Entry names resolved to tid: {entry_mapped}")
    print(f"  Combined mapping size: {len(combined)}")
    return combined


def get_inchikey_to_molregno(conn):
    """Build InChIKey to molregno mapping from ChEMBL compound_structures."""
    query = """
        SELECT standard_inchi_key, molregno
        FROM compound_structures
        WHERE standard_inchi_key IS NOT NULL
    """
    df = pd.read_sql_query(query, conn)
    return dict(zip(df['standard_inchi_key'], df['molregno']))


def get_chebi_to_molregno(conn):
    """
    Build ChEBI ID to molregno mapping from ChEMBL.

    NOTE: The chebi_par_id column does NOT exist in all ChEMBL versions.
    This function auto-detects the column name and returns empty dict if absent.
    """
    cursor = conn.cursor()
    cursor.execute("PRAGMA table_info(molecule_dictionary)")
    columns = {row[1] for row in cursor.fetchall()}

    # Try known column names across ChEMBL versions
    chebi_col = None
    for candidate in ('chebi_par_id', 'chebi_id'):
        if candidate in columns:
            chebi_col = candidate
            break

    if chebi_col is None:
        print("  NOTE: No ChEBI column in molecule_dictionary (normal for some ChEMBL versions).")
        print("        InChIKey matching (strategy 1) will be used as the primary mapping method.")
        return {}

    query = f"SELECT {chebi_col}, molregno FROM molecule_dictionary WHERE {chebi_col} IS NOT NULL"
    df = pd.read_sql_query(query, conn)
    return dict(zip(df[chebi_col], df['molregno']))


def build_ttd_drug_to_molregno_mapping(conn):
    """
    Build TTD drug ID to ChEMBL molregno mapping using multiple strategies.

    IMPORTANT: P1-03-TTD_crossmatching.txt does NOT contain ChEMBL IDs.
    Available identifiers in P1-03: PubChem CID/SID, CAS, ChEBI ID, SuperDrug ATC.
    Available identifiers in P1-02: InChIKey (DRUGINKE), InChI, SMILES.

    Strategy (in order of reliability):
      1. InChIKey matching: P1-02 DRUGINKE -> ChEMBL compound_structures.standard_inchi_key
      2. ChEBI ID matching: P1-03 CHEBI_ID -> ChEMBL molecule_dictionary.chebi_par_id
    """
    mapping = {}  # ttd_drug_id -> (molregno, match_method)

    # Build ChEMBL lookup indices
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
        print(f"  Strategy 1 - InChIKey matches (P1-02): {inchikey_matches}")
    else:
        print("  WARNING: P1-02 not found, skipping InChIKey matching.")

    # Strategy 2: ChEBI ID matching from P1-03
    p03_file = os.path.join(DOWNLOADS, "P1-03-TTD_crossmatching.txt")
    if os.path.exists(p03_file):
        p03_records = parse_ttd_3col(p03_file)
        chebi_matches = 0
        for ttd_id, fields in p03_records.items():
            if not ttd_id.startswith('D'):
                continue
            if ttd_id in mapping:
                continue  # Already matched by InChIKey (higher confidence)

            chebi_str = fields.get('CHEBI_ID', '')
            if chebi_str:
                # TTD stores as "CHEBI:12345" - extract number
                chebi_match = re.search(r'(\d+)', chebi_str)
                if chebi_match:
                    chebi_num = int(chebi_match.group(1))
                    if chebi_num in chebi_to_molregno:
                        mapping[ttd_id] = (chebi_to_molregno[chebi_num], 'chebi')
                        chebi_matches += 1
        print(f"  Strategy 2 - ChEBI matches (P1-03): {chebi_matches}")
    else:
        print("  WARNING: P1-03 not found, skipping ChEBI matching.")

    print(f"  Total TTD-to-ChEMBL drug mappings: {len(mapping)}")
    return mapping


# =====================================================================
# IMPORTERS
# =====================================================================

def import_ttd_targets(conn, uniprot_mapping):
    """
    Import TTD targets from P1-01.

    Also extracts drug-target pairs from DRUGINFO lines embedded in the target
    records. Each DRUGINFO line links a drug to the current target.

    P1-01 DRUGINFO format (tab-separated within value):
      DrugID<tab>DrugName<tab>ClinicalStatus
    """
    filepath = os.path.join(DOWNLOADS, "P1-01-TTD_target_download.txt")
    records = parse_ttd_3col(filepath)

    cursor = conn.cursor()
    imported = 0
    drug_target_pairs = []  # Collect drug-target relationships from DRUGINFO lines

    for ttd_id, fields in records.items():
        if not ttd_id.startswith('T'):
            continue

        target_name = fields.get('TARGNAME', fields.get('FORTEFAM', ''))
        target_type = fields.get('TARGTYPE', '')
        bio_class = fields.get('BIOCLASS', '')

        # UniProt ID - may be a single value or list
        uniprot_id = fields.get('UNIPROID', '')
        if isinstance(uniprot_id, list):
            uniprot_id = uniprot_id[0]  # Take first UniProt ID

        tid = uniprot_mapping.get(uniprot_id) if uniprot_id else None

        cursor.execute("""
            INSERT OR REPLACE INTO ttd_targets
            (ttd_target_id, target_name, target_type, biochemical_class,
             uniprot_id, tid, import_version, import_date)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            ttd_id,
            target_name,
            target_type,
            bio_class,
            uniprot_id,
            tid,
            TTD_VERSION,
            date.today().isoformat()
        ))

        # Add to target_xrefs if mapped to ChEMBL
        if tid:
            cursor.execute("""
                INSERT OR IGNORE INTO target_xrefs (tid, source_db, source_id)
                VALUES (?, 'TTD', ?)
            """, (tid, ttd_id))

        # Extract drug-target relationships from DRUGINFO lines
        # DRUGINFO value: "DrugID\tDrugName\tClinicalStatus" (tab within value)
        druginfo = fields.get('DRUGINFO', [])
        if isinstance(druginfo, str):
            druginfo = [druginfo]
        for dinfo in druginfo:
            # Value was joined with tab; first token is the drug ID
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
    """
    Import TTD drugs from P1-02.

    P1-02 field keys: DRUG__ID, TRADNAME, DRUGCOMP, THERCLAS, DRUGTYPE,
      DRUGINCH, DRUGINKE, DRUGSMIL, HIGHSTAT
    """
    filepath = os.path.join(DOWNLOADS, "P1-02-TTD_drug_download.txt")
    records = parse_ttd_3col(filepath)

    # Also load PubChem CIDs from P1-03 (P1-02 doesn't have them)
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

        # PubChem CID from P1-03
        pubchem_cid = pubchem_map.get(ttd_id)

        # molregno from InChIKey/ChEBI matching
        molregno = None
        match_method = None
        if ttd_id in drug_molregno_mapping:
            molregno, match_method = drug_molregno_mapping[ttd_id]

        highest_status = fields.get('HIGHSTAT', '')
        therapeutic_class = fields.get('THERCLAS', '')
        company = fields.get('DRUGCOMP', '')

        cursor.execute("""
            INSERT OR REPLACE INTO ttd_drugs
            (ttd_drug_id, drug_name, cas_number, pubchem_cid, molregno,
             highest_clinical_status, therapeutic_class, company, import_version, import_date)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (
            ttd_id,
            drug_name,
            cas_number,
            pubchem_cid,
            molregno,
            highest_status,
            therapeutic_class,
            company,
            TTD_VERSION,
            date.today().isoformat()
        ))

        # Add to compound_xrefs if mapped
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
    """
    Import drug-target relationships extracted from P1-01 DRUGINFO lines.
    """
    cursor = conn.cursor()
    imported = 0

    for drug_id, target_id in drug_target_pairs:
        cursor.execute("""
            INSERT OR IGNORE INTO ttd_drug_target_mapping
            (ttd_drug_id, ttd_target_id, mechanism_of_action, activity_type, activity_value)
            VALUES (?, ?, ?, ?, ?)
        """, (
            drug_id,
            target_id,
            None,  # MOA not available in this format
            None,
            None
        ))
        imported += 1

    conn.commit()
    print(f"Imported {imported} drug-target mappings")
    return imported


def import_ttd_target_diseases(conn):
    """
    Import target-disease associations from P1-06-Target_disease.txt.

    Uses 3-column format. INDICATI value structure (tab-separated):
      ClinicalStatus<tab>DiseaseName<tab>[ICD-11: CODE]
    """
    filepath = os.path.join(DOWNLOADS, "P1-06-Target_disease.txt")
    if not os.path.exists(filepath):
        print("WARNING: P1-06-Target_disease.txt not found. Skipping target-disease import.")
        return 0

    records = parse_ttd_3col(filepath)

    cursor = conn.cursor()
    imported = 0

    for ttd_id, fields in records.items():
        if not ttd_id.startswith('T'):
            continue

        # INDICATI lines: "Phase 2\tDisease Name\t[ICD-11: CODE]"
        indications = fields.get('INDICATI', [])
        if isinstance(indications, str):
            indications = [indications]

        for indication in indications:
            icd11 = None
            disease_name = indication
            clinical_status = None

            # Extract ICD-11 code in brackets: [ICD-11: GB61]
            icd_match = re.search(r'\[ICD[-_]?11:\s*([A-Z0-9._-]+)\]', indication)
            if icd_match:
                icd11 = icd_match.group(1)

            # Split tab-separated value: "ClinicalStatus\tDisease\t[ICD-11:...]"
            iparts = indication.split('\t')
            if len(iparts) >= 2:
                clinical_status = iparts[0].strip()
                disease_name = iparts[1].strip()
            elif len(iparts) == 1:
                disease_name = iparts[0].strip()

            cursor.execute("""
                INSERT INTO ttd_diseases
                (ttd_target_id, icd11_code, disease_name, therapeutic_area)
                VALUES (?, ?, ?, ?)
            """, (
                ttd_id,
                icd11,
                disease_name.strip(),
                clinical_status
            ))
            imported += 1

    conn.commit()
    print(f"Imported {imported} target-disease associations from P1-06")
    return imported


def import_ttd_drug_diseases(conn):
    """
    Import drug-disease associations from P1-05-Drug_disease.txt.

    IMPORTANT: P1-05 uses FLAT FORMAT (field key in column 0, no record ID prefix).
    This is different from P1-01/P1-02/P1-03/P1-06 which use 3-column format.

    INDICATI value structure (tab-separated):
      DiseaseName<tab>ICD-11: CODE<tab>ClinicalStatus
    """
    filepath = os.path.join(DOWNLOADS, "P1-05-Drug_disease.txt")
    if not os.path.exists(filepath):
        print("WARNING: P1-05-Drug_disease.txt not found. Skipping drug-disease import.")
        return 0

    # P1-05 uses flat format - NOT 3-column format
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

            # Split tab-separated: "Disease Name\tICD-11: CODE\tClinical Status"
            iparts = indication.split('\t')
            if len(iparts) >= 3:
                disease_name = iparts[0].strip()
                icd_str = iparts[1].strip()
                clinical_status = iparts[2].strip()
                # Extract code from "ICD-11: EC90"
                icd_match = re.search(r'ICD[-_]?11:\s*([A-Z0-9._-]+)', icd_str)
                if icd_match:
                    icd11 = icd_match.group(1)
            elif len(iparts) == 2:
                disease_name = iparts[0].strip()
                # Second part could be ICD-11 or status
                icd_match = re.search(r'ICD[-_]?11:\s*([A-Z0-9._-]+)', iparts[1])
                if icd_match:
                    icd11 = icd_match.group(1)
                else:
                    clinical_status = iparts[1].strip()

            # Store in ttd_diseases table (drug ID stored in ttd_target_id column)
            # Note: for a cleaner schema, consider a separate ttd_drug_diseases table
            cursor.execute("""
                INSERT INTO ttd_diseases
                (ttd_target_id, icd11_code, disease_name, therapeutic_area)
                VALUES (?, ?, ?, ?)
            """, (
                ttd_drug_id,
                icd11,
                disease_name.strip(),
                clinical_status
            ))
            imported += 1

    conn.commit()
    print(f"Imported {imported} drug-disease associations from P1-05")
    return imported


# =====================================================================
# MAIN PIPELINE
# =====================================================================

def main():
    conn = sqlite3.connect(DB_PATH)

    print("Building mappings...")
    uniprot_mapping = get_uniprot_to_tid_mapping(conn)
    print(f"  UniProt-to-tid mappings: {len(uniprot_mapping)}")

    # Build drug mapping using InChIKey (P1-02) and ChEBI (P1-03)
    # NOTE: P1-03 does NOT contain ChEMBL IDs - we use ChEBI + InChIKey instead
    drug_molregno_mapping = build_ttd_drug_to_molregno_mapping(conn)

    print("\nImporting TTD data...")

    # Step 1: Import targets (also extracts drug-target pairs from DRUGINFO lines)
    targets, drug_target_pairs = import_ttd_targets(conn, uniprot_mapping)

    # Step 2: Import drugs (uses InChIKey/ChEBI mapping for ChEMBL linkage)
    drugs = import_ttd_drugs(conn, drug_molregno_mapping)

    # Step 3: Import drug-target mappings (from DRUGINFO lines in P1-01)
    mappings = import_ttd_drug_target_mapping(conn, drug_target_pairs)

    # Step 4: Import target-disease associations (P1-06, 3-col format)
    target_diseases = import_ttd_target_diseases(conn)

    # Step 5: Import drug-disease associations (P1-05, FLAT format)
    drug_diseases = import_ttd_drug_diseases(conn)

    # Record import metadata
    cursor = conn.cursor()
    cursor.execute("""
        INSERT OR REPLACE INTO import_metadata
        (source_db, version, import_date, record_count, notes)
        VALUES (?, ?, ?, ?, ?)
    """, ('TTD', TTD_VERSION, date.today().isoformat(),
          mappings,
          f"Targets: {targets}, Drugs: {drugs}, Drug-target pairs: {mappings}, "
          f"Target-diseases: {target_diseases}, Drug-diseases: {drug_diseases}"))
    conn.commit()

    conn.close()
    print("\nTTD import complete!")


if __name__ == "__main__":
    main()
