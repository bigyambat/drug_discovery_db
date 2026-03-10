#!/usr/bin/env python3
"""
Report and optionally extend TTD-to-ChEMBL compound mappings.

The primary mapping strategies (used by import_ttd.py):
  1. InChIKey matching: P1-02 DRUGINKE -> ChEMBL compound_structures.standard_inchi_key
  2. ChEBI ID matching: P1-03 CHEBI_ID -> ChEMBL molecule_dictionary.chebi_par_id

Additional strategies (implemented here if needed):
  3. PubChem CID matching via UniChem bulk download
  4. SMILES/InChI structural matching
"""

import sqlite3
import os

DRUGDB_DIR = os.environ.get('DRUGDB_DIR', os.path.expanduser("~/bigdata/drug_discovery_db"))
DB_PATH = os.path.join(DRUGDB_DIR, "chembl_extended.db")
DOWNLOADS = os.path.join(DRUGDB_DIR, "downloads")

print(f"Database path: {DB_PATH}")
print(f"Downloads path: {DOWNLOADS}")

def report_mapping_coverage(conn):
    """Report current TTD-to-ChEMBL mapping coverage."""
    cursor = conn.cursor()

    # TTD drugs with molregno
    cursor.execute("SELECT COUNT(*) FROM ttd_drugs")
    total = cursor.fetchone()[0]
    cursor.execute("SELECT COUNT(*) FROM ttd_drugs WHERE molregno IS NOT NULL")
    mapped = cursor.fetchone()[0]
    if total > 0:
        print(f"\nTTD drug mapping coverage: {mapped}/{total} ({100*mapped/total:.1f}%)")
    else:
        print("\nNo TTD drugs imported yet. Run import_ttd.py first.")
        return

    # Breakdown by match method
    cursor.execute("""
        SELECT confidence, COUNT(*) FROM compound_xrefs
        WHERE source_db = 'TTD'
        GROUP BY confidence
    """)
    for method, count in cursor.fetchall():
        print(f"  {method}: {count} compounds")

    # TTD targets with tid
    cursor.execute("SELECT COUNT(*) FROM ttd_targets")
    total = cursor.fetchone()[0]
    cursor.execute("SELECT COUNT(*) FROM ttd_targets WHERE tid IS NOT NULL")
    mapped = cursor.fetchone()[0]
    if total > 0:
        print(f"\nTTD target mapping coverage: {mapped}/{total} ({100*mapped/total:.1f}%)")

    # ChEMBL structural data available
    cursor.execute("SELECT COUNT(*) FROM compound_structures WHERE standard_inchi_key IS NOT NULL")
    print(f"\nChEMBL compounds with InChIKey: {cursor.fetchone()[0]}")

    # Auto-detect ChEBI column (may not exist in all ChEMBL versions)
    cursor.execute("PRAGMA table_info(molecule_dictionary)")
    columns = {row[1] for row in cursor.fetchall()}
    chebi_col = next((c for c in ('chebi_par_id', 'chebi_id') if c in columns), None)
    if chebi_col:
        cursor.execute(f"SELECT COUNT(*) FROM molecule_dictionary WHERE {chebi_col} IS NOT NULL")
        print(f"ChEMBL compounds with ChEBI ID ({chebi_col}): {cursor.fetchone()[0]}")
    else:
        print("ChEMBL compounds with ChEBI ID: N/A (no chebi column in this ChEMBL version)")

def main():
    conn = sqlite3.connect(DB_PATH)
    report_mapping_coverage(conn)
    conn.close()
    print("\nTo improve mapping coverage, consider:")
    print("  - Download UniChem bulk data for PubChem CID -> ChEMBL mapping")
    print("  - Use UniProt ID mapping service for gene-level cross-references")

if __name__ == "__main__":
    main()
