#!/usr/bin/env python3
"""
Build PubChem CID cross-references and populate cross_dataset_drug_map.

Two goals:
  1. Expand coverage: use PubChem CID as a new matching strategy for
     TTD/DGIdb drugs that were not matched by InChIKey/ChEBI/name.
  2. Verify mappings: populate cross_dataset_drug_map with all existing
     mappings so compute_tanimoto.py can score them.

Population strategy for compound_pubchem_xref (in order of reliability):
  1. UniChem bulk file: ChEMBL <-> PubChem (src1=ChEMBL, src22=PubChem)
     ~1.5M entries, exact structural matches
  2. TTD P1-03: ttd_drugs.pubchem_cid -> molregno (via existing TTD mapping)
  3. PubChem REST API: drug name -> CID for unmapped DGIdb drugs
     (low confidence, rate-limited to 5 req/s)

Cross-dataset match methods (stored in cross_dataset_drug_map.match_method):
  TTD:   'inchikey', 'chebi', 'pubchem_cid'
  DGIdb: 'chembl_id_claim', 'chembl_id_name', 'drug_name_exact',
         'claim_name_exact', 'drug_name_normalized', 'claim_name_normalized',
         'pubchem_cid'

Usage:
  python build_pubchem_xref.py [--skip-unichem] [--skip-api] [--skip-expand]

  --skip-unichem  Skip UniChem bulk download (use if file already cached)
  --skip-api      Skip PubChem name API lookups for DGIdb drugs
  --skip-expand   Skip updating ttd_drugs/dgidb_drugs with new PubChem matches
"""

import sqlite3
import os
import sys
import gzip
import time
import urllib.request
import urllib.parse
import urllib.error
from datetime import date

DRUGDB_DIR = os.environ.get('DRUGDB_DIR', os.path.expanduser("~/bigdata/drug_discovery_db"))
DB_PATH = os.path.join(DRUGDB_DIR, "chembl_extended.db")
DOWNLOADS = os.path.join(DRUGDB_DIR, "downloads")
UNICHEM_CACHE = os.path.join(DOWNLOADS, "unichem_chembl_pubchem.txt.gz")

UNICHEM_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/"
    "data/wholeSourceMapping/src_id1/src1src22.txt.gz"
)
PUBCHEM_API = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
PUBCHEM_RATE_LIMIT_SLEEP = 0.21  # ~4.7 req/s, well under 5 req/s limit

# Tanimoto verdict thresholds
TANIMOTO_CONFIRMED = 0.85
TANIMOTO_WARN = 0.40

# Name-based match methods from DGIdb (highest false-positive risk)
NAME_MATCH_METHODS = {
    'drug_name_exact', 'claim_name_exact',
    'drug_name_normalized', 'claim_name_normalized',
}


# =============================================================================
# UNICHEM BULK DOWNLOAD
# =============================================================================

def download_unichem(force=False):
    """Download UniChem ChEMBL<->PubChem bulk mapping file if not cached."""
    if os.path.exists(UNICHEM_CACHE) and not force:
        print(f"  UniChem cache found: {UNICHEM_CACHE}")
        return
    print(f"  Downloading UniChem bulk file from:\n  {UNICHEM_URL}")
    print("  (This is ~100-200MB, may take several minutes...)")
    try:
        urllib.request.urlretrieve(UNICHEM_URL, UNICHEM_CACHE)
        print(f"  Saved to: {UNICHEM_CACHE}")
    except Exception as e:
        print(f"  ERROR downloading UniChem: {e}")
        print("  Skipping UniChem step.")
        return


def load_unichem_into_db(conn):
    """
    Parse UniChem bulk file and populate compound_pubchem_xref.

    File format (tab-separated, gzipped):
      Column 0: ChEMBL ID (e.g., CHEMBL25)
      Column 1: PubChem CID (integer)
    """
    if not os.path.exists(UNICHEM_CACHE):
        print("  UniChem cache not found, skipping.")
        return 0

    cursor = conn.cursor()

    # Build ChEMBL ID -> molregno lookup
    print("  Building ChEMBL ID -> molregno index...")
    cursor.execute("SELECT chembl_id, molregno FROM molecule_dictionary WHERE chembl_id IS NOT NULL")
    chembl_to_molregno = {row[0]: row[1] for row in cursor.fetchall()}
    print(f"  ChEMBL compounds indexed: {len(chembl_to_molregno)}")

    print("  Parsing UniChem bulk file...")
    inserted = 0
    skipped = 0
    batch = []
    BATCH_SIZE = 10000

    with gzip.open(UNICHEM_CACHE, 'rt', encoding='utf-8') as fh:
        for line_num, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            chembl_id = parts[0].strip()
            try:
                pubchem_cid = int(parts[1].strip())
            except ValueError:
                continue

            molregno = chembl_to_molregno.get(chembl_id)
            if molregno is None:
                skipped += 1
                continue

            batch.append((molregno, pubchem_cid, 'unichem', 'exact'))
            if len(batch) >= BATCH_SIZE:
                cursor.executemany(
                    "INSERT OR IGNORE INTO compound_pubchem_xref "
                    "(molregno, pubchem_cid, source, confidence) VALUES (?,?,?,?)",
                    batch
                )
                inserted += len(batch)
                batch = []
                if inserted % 100000 == 0:
                    print(f"    {inserted} UniChem entries inserted...")

    if batch:
        cursor.executemany(
            "INSERT OR IGNORE INTO compound_pubchem_xref "
            "(molregno, pubchem_cid, source, confidence) VALUES (?,?,?,?)",
            batch
        )
        inserted += len(batch)

    conn.commit()
    print(f"  UniChem: inserted {inserted} entries (skipped {skipped} unknown ChEMBL IDs)")
    return inserted


# =============================================================================
# TTD P1-03 PUBCHEM CID MIGRATION
# =============================================================================

def load_ttd_pubchem_into_db(conn):
    """
    Migrate TTD PubChem CIDs (already in ttd_drugs.pubchem_cid) into
    compound_pubchem_xref for drugs that have a molregno.
    """
    cursor = conn.cursor()
    cursor.execute("""
        SELECT molregno, pubchem_cid FROM ttd_drugs
        WHERE molregno IS NOT NULL AND pubchem_cid IS NOT NULL
    """)
    rows = cursor.fetchall()
    if not rows:
        print("  No TTD drugs with both molregno and pubchem_cid found.")
        return 0

    cursor.executemany(
        "INSERT OR IGNORE INTO compound_pubchem_xref "
        "(molregno, pubchem_cid, source, confidence) VALUES (?,?,'ttd_p103','exact')",
        rows
    )
    conn.commit()
    print(f"  TTD P1-03: inserted {len(rows)} PubChem CID entries")
    return len(rows)


# =============================================================================
# PUBCHEM REST API HELPERS
# =============================================================================

def pubchem_name_to_cid(drug_name):
    """
    Query PubChem by drug name. Returns first CID or None.
    Respects rate limit via sleep.
    """
    encoded = urllib.parse.quote(drug_name)
    url = f"{PUBCHEM_API}/name/{encoded}/cids/TXT"
    try:
        time.sleep(PUBCHEM_RATE_LIMIT_SLEEP)
        with urllib.request.urlopen(url, timeout=10) as resp:
            body = resp.read().decode('utf-8').strip()
            # Response is one CID per line; take the first
            lines = [l.strip() for l in body.splitlines() if l.strip().isdigit()]
            return int(lines[0]) if lines else None
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None  # Drug not found in PubChem
        print(f"    PubChem API HTTPError {e.code} for '{drug_name}'")
        return None
    except Exception:
        return None


def pubchem_cid_to_smiles(cid):
    """Fetch canonical SMILES for a PubChem CID."""
    url = f"{PUBCHEM_API}/cid/{cid}/property/CanonicalSMILES/TXT"
    try:
        time.sleep(PUBCHEM_RATE_LIMIT_SLEEP)
        with urllib.request.urlopen(url, timeout=10) as resp:
            body = resp.read().decode('utf-8').strip()
            lines = [l.strip() for l in body.splitlines() if l.strip()]
            return lines[0] if lines else None
    except Exception:
        return None


# =============================================================================
# DGIDB PUBCHEM CID LOOKUP
# =============================================================================

def fetch_dgidb_pubchem_cids(conn, skip_api=False):
    """
    For DGIdb drugs without a molregno, attempt PubChem name API lookup.
    Stores results into compound_pubchem_xref (keyed on a temporary
    placeholder molregno=-1 to track the name->CID mapping, stored
    separately in a helper dict).

    Returns: dict of dgidb_drug_id -> pubchem_cid
    """
    cursor = conn.cursor()
    cursor.execute("""
        SELECT dgidb_drug_id, drug_name FROM dgidb_drugs
        WHERE molregno IS NULL AND drug_name IS NOT NULL
        ORDER BY dgidb_drug_id
    """)
    unmapped_drugs = cursor.fetchall()

    if not unmapped_drugs:
        print("  No unmapped DGIdb drugs to look up.")
        return {}

    print(f"  DGIdb unmapped drugs: {len(unmapped_drugs)}")

    if skip_api:
        print("  --skip-api set: skipping PubChem name lookups.")
        return {}

    print(f"  Looking up PubChem CIDs (rate-limited, ~{len(unmapped_drugs)/4.7:.0f}s estimated)...")
    dgidb_to_cid = {}
    found = 0
    for i, (dgidb_id, drug_name) in enumerate(unmapped_drugs):
        cid = pubchem_name_to_cid(drug_name)
        if cid:
            dgidb_to_cid[dgidb_id] = cid
            found += 1
        if (i + 1) % 100 == 0:
            print(f"    {i+1}/{len(unmapped_drugs)} looked up, {found} CIDs found...")

    print(f"  PubChem name lookup: {found}/{len(unmapped_drugs)} DGIdb drugs found")
    return dgidb_to_cid


# =============================================================================
# EXPAND COVERAGE: NEW PUBCHEM-CID-BASED MATCHES
# =============================================================================

def expand_coverage_via_pubchem(conn, dgidb_to_cid, skip_expand=False):
    """
    For TTD drugs with pubchem_cid but no molregno, and DGIdb drugs with
    a newly found PubChem CID, attempt to find a ChEMBL molregno via
    compound_pubchem_xref, then update the source tables.

    Returns: (ttd_new, dgidb_new) count of new matches
    """
    if skip_expand:
        print("  --skip-expand set: skipping coverage expansion.")
        return 0, 0

    cursor = conn.cursor()

    # --- TTD: pubchem_cid exists but molregno is NULL ---
    cursor.execute("""
        SELECT ttd_drug_id, pubchem_cid FROM ttd_drugs
        WHERE molregno IS NULL AND pubchem_cid IS NOT NULL
    """)
    ttd_unmapped = cursor.fetchall()

    ttd_new = 0
    for ttd_id, cid in ttd_unmapped:
        cursor.execute(
            "SELECT molregno FROM compound_pubchem_xref WHERE pubchem_cid = ? LIMIT 1",
            (cid,)
        )
        row = cursor.fetchone()
        if row:
            cursor.execute(
                "UPDATE ttd_drugs SET molregno = ? WHERE ttd_drug_id = ?",
                (row[0], ttd_id)
            )
            # Add xref entry
            cursor.execute(
                "INSERT OR IGNORE INTO compound_xrefs (molregno, source_db, source_id, confidence) "
                "VALUES (?, 'TTD', ?, 'pubchem_cid')",
                (row[0], ttd_id)
            )
            ttd_new += 1

    conn.commit()
    print(f"  TTD new matches via PubChem CID: {ttd_new}/{len(ttd_unmapped)} unmapped drugs")

    # --- DGIdb: newly found PubChem CIDs from name lookup ---
    dgidb_new = 0
    if dgidb_to_cid:
        for dgidb_id, cid in dgidb_to_cid.items():
            cursor.execute(
                "SELECT molregno FROM compound_pubchem_xref WHERE pubchem_cid = ? LIMIT 1",
                (cid,)
            )
            row = cursor.fetchone()
            if row:
                cursor.execute(
                    "UPDATE dgidb_drugs SET molregno = ? WHERE dgidb_drug_id = ?",
                    (row[0], dgidb_id)
                )
                dgidb_new += 1

        conn.commit()
        print(f"  DGIdb new matches via PubChem CID: {dgidb_new}/{len(dgidb_to_cid)} looked-up drugs")

    return ttd_new, dgidb_new


# =============================================================================
# POPULATE cross_dataset_drug_map
# =============================================================================

def infer_dgidb_match_method(dgidb_drug_id, drug_name):
    """
    Infer the original DGIdb match method from available info.
    - ChEMBL ID strategies: drug_name/dgidb_drug_id starts with 'CHEMBL'
    - Everything else: name match (exact or normalized)
    """
    id_upper = str(dgidb_drug_id).strip().upper()
    name_upper = str(drug_name or '').strip().upper()
    if id_upper.startswith('CHEMBL') or name_upper.startswith('CHEMBL'):
        return 'chembl_id_name'
    return 'drug_name_exact'  # Conservative: assume exact (most common path)


def populate_cross_dataset_map(conn, dgidb_to_cid):
    """
    Build cross_dataset_drug_map from:
    - ttd_drugs (molregno IS NOT NULL) + compound_xrefs for match method
    - dgidb_drugs (molregno IS NOT NULL) with inferred match method

    Also fills in pubchem_cid_source and pubchem_cid_chembl, computes
    pubchem_verdict.
    """
    cursor = conn.cursor()

    # Build molregno -> pubchem_cid lookup (best available CID per molregno)
    cursor.execute("""
        SELECT molregno, pubchem_cid FROM compound_pubchem_xref
        ORDER BY CASE source WHEN 'unichem' THEN 1 WHEN 'ttd_p103' THEN 2 ELSE 3 END
    """)
    molregno_to_cid = {}
    for molregno, cid in cursor.fetchall():
        if molregno not in molregno_to_cid:
            molregno_to_cid[molregno] = cid

    # Build dgidb_drug_id -> pubchem_cid from API lookup results
    # (for drugs that just got a molregno via PubChem expansion)
    cursor.execute("SELECT dgidb_drug_id, drug_name FROM dgidb_drugs WHERE molregno IS NOT NULL")
    dgidb_rows = cursor.fetchall()

    # --- TTD entries ---
    print("  Populating TTD entries into cross_dataset_drug_map...")
    cursor.execute("""
        SELECT td.ttd_drug_id, td.molregno, td.pubchem_cid,
               COALESCE(cx.confidence, 'pubchem_cid') AS match_method
        FROM ttd_drugs td
        LEFT JOIN compound_xrefs cx
            ON td.molregno = cx.molregno AND cx.source_db = 'TTD' AND cx.source_id = td.ttd_drug_id
        WHERE td.molregno IS NOT NULL
    """)
    ttd_mapped = cursor.fetchall()

    ttd_inserted = 0
    for ttd_id, molregno, pubchem_src, match_method in ttd_mapped:
        pubchem_chembl = molregno_to_cid.get(molregno)
        if pubchem_src and pubchem_chembl:
            if pubchem_src == pubchem_chembl:
                pubchem_verdict = 'confirmed'
            else:
                pubchem_verdict = 'mismatch'
        elif pubchem_chembl is None:
            pubchem_verdict = 'unverified'
        else:
            pubchem_verdict = 'unverified'

        # Tanimoto not needed for inchikey/chebi matches (structurally exact)
        tanimoto_verdict = 'not_computed'

        cursor.execute("""
            INSERT OR REPLACE INTO cross_dataset_drug_map
            (source_db, source_drug_id, molregno, match_method,
             pubchem_cid_source, pubchem_cid_chembl, pubchem_verdict,
             tanimoto, tanimoto_fp_type, tanimoto_verdict)
            VALUES ('TTD', ?, ?, ?, ?, ?, ?, NULL, NULL, ?)
        """, (ttd_id, molregno, match_method,
              pubchem_src, pubchem_chembl, pubchem_verdict, tanimoto_verdict))
        ttd_inserted += 1

    conn.commit()
    print(f"  TTD: {ttd_inserted} entries added")

    # --- DGIdb entries ---
    print("  Populating DGIdb entries into cross_dataset_drug_map...")
    dgidb_inserted = 0
    for dgidb_id, drug_name in dgidb_rows:
        cursor.execute(
            "SELECT molregno FROM dgidb_drugs WHERE dgidb_drug_id = ?", (dgidb_id,)
        )
        row = cursor.fetchone()
        if not row:
            continue
        molregno = row[0]

        match_method = infer_dgidb_match_method(dgidb_id, drug_name)

        # PubChem CID from API lookup (if available)
        pubchem_src = dgidb_to_cid.get(dgidb_id)
        pubchem_chembl = molregno_to_cid.get(molregno)

        if pubchem_src and pubchem_chembl:
            pubchem_verdict = 'confirmed' if pubchem_src == pubchem_chembl else 'mismatch'
        else:
            pubchem_verdict = 'unverified'

        # Flag name-matched pairs for Tanimoto computation
        tanimoto_verdict = 'not_computed' if match_method in NAME_MATCH_METHODS else 'not_computed'

        cursor.execute("""
            INSERT OR REPLACE INTO cross_dataset_drug_map
            (source_db, source_drug_id, molregno, match_method,
             pubchem_cid_source, pubchem_cid_chembl, pubchem_verdict,
             tanimoto, tanimoto_fp_type, tanimoto_verdict)
            VALUES ('DGIdb', ?, ?, ?, ?, ?, ?, NULL, NULL, ?)
        """, (dgidb_id, molregno, match_method,
              pubchem_src, pubchem_chembl, pubchem_verdict, tanimoto_verdict))
        dgidb_inserted += 1

    conn.commit()
    print(f"  DGIdb: {dgidb_inserted} entries added")
    return ttd_inserted, dgidb_inserted


# =============================================================================
# SUMMARY
# =============================================================================

def print_summary(conn):
    cursor = conn.cursor()

    print("\n=== compound_pubchem_xref coverage ===")
    cursor.execute("""
        SELECT source, confidence, COUNT(*) FROM compound_pubchem_xref
        GROUP BY source, confidence ORDER BY COUNT(*) DESC
    """)
    for src, conf, cnt in cursor.fetchall():
        print(f"  {src} ({conf}): {cnt}")

    print("\n=== cross_dataset_drug_map summary ===")
    cursor.execute("""
        SELECT source_db, match_method, pubchem_verdict, COUNT(*)
        FROM cross_dataset_drug_map
        GROUP BY source_db, match_method, pubchem_verdict
        ORDER BY source_db, COUNT(*) DESC
    """)
    for db, method, verdict, cnt in cursor.fetchall():
        print(f"  {db} | {method} | pubchem={verdict}: {cnt}")

    print("\n=== Name-matched pairs pending Tanimoto ===")
    cursor.execute("""
        SELECT COUNT(*) FROM cross_dataset_drug_map
        WHERE match_method IN ('drug_name_exact','claim_name_exact',
                               'drug_name_normalized','claim_name_normalized')
        AND tanimoto IS NULL
    """)
    print(f"  {cursor.fetchone()[0]} pairs need Tanimoto computation (run compute_tanimoto.py)")


# =============================================================================
# MAIN
# =============================================================================

def main():
    skip_unichem = '--skip-unichem' in sys.argv
    skip_api = '--skip-api' in sys.argv
    skip_expand = '--skip-expand' in sys.argv

    print(f"Database: {DB_PATH}")
    print(f"Downloads: {DOWNLOADS}")
    print(f"Flags: skip_unichem={skip_unichem}, skip_api={skip_api}, skip_expand={skip_expand}\n")

    conn = sqlite3.connect(DB_PATH)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")

    # Phase 1: Build compound_pubchem_xref
    print("=== Phase 1: Build compound_pubchem_xref ===")

    print("\n[1a] UniChem bulk ChEMBL <-> PubChem mapping")
    if not skip_unichem:
        download_unichem()
    load_unichem_into_db(conn)

    print("\n[1b] TTD P1-03 PubChem CIDs")
    load_ttd_pubchem_into_db(conn)

    # Phase 2: DGIdb PubChem name lookups (for unmapped drugs)
    print("\n=== Phase 2: DGIdb PubChem name API lookups ===")
    dgidb_to_cid = fetch_dgidb_pubchem_cids(conn, skip_api=skip_api)

    # Phase 3: Expand coverage - new matches via PubChem CID
    print("\n=== Phase 3: Expand coverage via PubChem CID ===")
    expand_coverage_via_pubchem(conn, dgidb_to_cid, skip_expand=skip_expand)

    # Phase 4: Populate cross_dataset_drug_map
    print("\n=== Phase 4: Populate cross_dataset_drug_map ===")
    populate_cross_dataset_map(conn, dgidb_to_cid)

    # Summary
    print_summary(conn)

    conn.close()
    print("\nDone. Next step: run compute_tanimoto.py for name-matched pair verification.")


if __name__ == "__main__":
    main()
