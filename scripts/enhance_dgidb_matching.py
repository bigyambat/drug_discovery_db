#!/usr/bin/env python3
"""
Enhance DGIdb drug matching with InChIKey-based structural matching.

DGIdb files contain no structural identifiers. This script adds a higher-priority
matching layer by:
  1. Taking DGIdb drugs that already have PubChem CIDs (from build_pubchem_xref.py
     name lookup or from cross_dataset_drug_map.pubchem_cid_source)
  2. Fetching InChIKeys from PubChem batch API for those CIDs
  3. Matching InChIKeys against ChEMBL compound_structures.standard_inchi_key
  4. Updating dgidb_drugs.molregno and cross_dataset_drug_map

This also handles currently unmapped DGIdb drugs by:
  - Looking up PubChem CIDs by drug name (for drugs not yet looked up)
  - Using PubChem CID → molregno bridge via compound_pubchem_xref

Priority cascade (highest confidence first):
  1. InChIKey exact match (this script)
  2. PubChem CID bridge (this script + build_pubchem_xref.py)
  3. ChEMBL ID extraction (import_dgidb.py strategies 1-2)
  4. Name matching (import_dgidb.py strategies 3-6)

Usage:
  python enhance_dgidb_matching.py [--skip-api] [--batch-size N]

  --skip-api     Skip PubChem API calls (use only existing CIDs)
  --batch-size N  PubChem batch size for InChIKey lookups (default: 100)
"""

import sqlite3
import os
import sys
import json
import time
import urllib.request
import urllib.parse
import urllib.error
from datetime import date

DRUGDB_DIR = os.environ.get('DRUGDB_DIR', os.path.expanduser("~/bigdata/drug_discovery_db"))
DB_PATH = os.path.join(DRUGDB_DIR, "chembl_extended.db")
DOWNLOADS = os.path.join(DRUGDB_DIR, "downloads")

PUBCHEM_API = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
PUBCHEM_RATE_LIMIT_SLEEP = 0.21  # ~4.7 req/s


# =============================================================================
# PUBCHEM API HELPERS
# =============================================================================

def pubchem_cids_to_inchikeys(cids, batch_size=100):
    """
    Fetch InChIKeys for a list of PubChem CIDs using the batch property API.

    PubChem allows up to 100 CIDs per request via comma-separated list.
    Returns: dict of cid (int) -> inchikey (str)
    """
    result = {}
    for i in range(0, len(cids), batch_size):
        batch = cids[i:i + batch_size]
        cid_str = ",".join(str(c) for c in batch)
        url = f"{PUBCHEM_API}/cid/{cid_str}/property/InChIKey/JSON"
        try:
            time.sleep(PUBCHEM_RATE_LIMIT_SLEEP)
            req = urllib.request.Request(url)
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read().decode('utf-8'))
                for prop in data.get('PropertyTable', {}).get('Properties', []):
                    cid = prop.get('CID')
                    inchikey = prop.get('InChIKey')
                    if cid and inchikey:
                        result[int(cid)] = inchikey
        except urllib.error.HTTPError as e:
            if e.code == 404:
                pass  # None of the CIDs found
            else:
                print(f"    PubChem batch API error {e.code} for batch starting at index {i}")
        except Exception as e:
            print(f"    PubChem batch API exception for batch starting at index {i}: {e}")

        if (i + batch_size) % 1000 == 0 and i > 0:
            print(f"    Fetched InChIKeys for {min(i + batch_size, len(cids))}/{len(cids)} CIDs...")

    return result


def pubchem_name_to_cid(drug_name):
    """Query PubChem by drug name. Returns first CID or None."""
    encoded = urllib.parse.quote(drug_name)
    url = f"{PUBCHEM_API}/name/{encoded}/cids/TXT"
    try:
        time.sleep(PUBCHEM_RATE_LIMIT_SLEEP)
        with urllib.request.urlopen(url, timeout=10) as resp:
            body = resp.read().decode('utf-8').strip()
            lines = [l.strip() for l in body.splitlines() if l.strip().isdigit()]
            return int(lines[0]) if lines else None
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        return None
    except Exception:
        return None


# =============================================================================
# PHASE 1: COLLECT EXISTING PUBCHEM CIDS FOR UNMAPPED DGIDB DRUGS
# =============================================================================

def collect_existing_cids(conn):
    """
    Gather PubChem CIDs already known for DGIdb drugs that are still unmapped.

    Sources:
    - cross_dataset_drug_map.pubchem_cid_source (from previous build_pubchem_xref.py run)
    - compound_pubchem_xref via any existing molregno (shouldn't exist for unmapped, but check)
    """
    cursor = conn.cursor()

    # DGIdb drugs that have a CID in cross_dataset_drug_map but no molregno in dgidb_drugs
    cursor.execute("""
        SELECT dd.dgidb_drug_id, dd.drug_name, cdm.pubchem_cid_source
        FROM dgidb_drugs dd
        JOIN cross_dataset_drug_map cdm
            ON cdm.source_db = 'DGIdb' AND cdm.source_drug_id = dd.dgidb_drug_id
        WHERE dd.molregno IS NULL
        AND cdm.pubchem_cid_source IS NOT NULL
    """)
    from_cdmap = {row[0]: (row[1], row[2]) for row in cursor.fetchall()}

    print(f"  Unmapped DGIdb drugs with existing PubChem CID: {len(from_cdmap)}")
    return from_cdmap


# =============================================================================
# PHASE 2: FETCH NEW PUBCHEM CIDS FOR DRUGS WITHOUT ONE
# =============================================================================

def fetch_new_cids(conn, skip_api=False):
    """
    For unmapped DGIdb drugs WITHOUT a PubChem CID, try PubChem name lookup.
    Returns: dict of dgidb_drug_id -> (drug_name, pubchem_cid)
    """
    if skip_api:
        print("  --skip-api: skipping PubChem name lookups for new CIDs")
        return {}

    cursor = conn.cursor()

    # Find unmapped drugs with no CID anywhere
    cursor.execute("""
        SELECT dd.dgidb_drug_id, dd.drug_name
        FROM dgidb_drugs dd
        WHERE dd.molregno IS NULL
        AND dd.drug_name IS NOT NULL
        AND dd.dgidb_drug_id NOT IN (
            SELECT source_drug_id FROM cross_dataset_drug_map
            WHERE source_db = 'DGIdb' AND pubchem_cid_source IS NOT NULL
        )
    """)
    unmapped = cursor.fetchall()

    if not unmapped:
        print("  No additional unmapped DGIdb drugs to look up.")
        return {}

    print(f"  Looking up PubChem CIDs for {len(unmapped)} unmapped DGIdb drugs...")
    print(f"  Estimated time: ~{len(unmapped) * 0.21 / 60:.0f} minutes")

    new_cids = {}
    found = 0
    for i, (dgidb_id, drug_name) in enumerate(unmapped):
        cid = pubchem_name_to_cid(drug_name)
        if cid:
            new_cids[dgidb_id] = (drug_name, cid)
            found += 1
        if (i + 1) % 200 == 0:
            print(f"    {i + 1}/{len(unmapped)} looked up, {found} CIDs found...")

    print(f"  New PubChem CIDs found: {found}/{len(unmapped)}")
    return new_cids


# =============================================================================
# PHASE 3: INCHIKEY MATCHING
# =============================================================================

def match_via_inchikey(conn, dgidb_cid_map, batch_size=100):
    """
    For DGIdb drugs with PubChem CIDs, fetch InChIKeys and match to ChEMBL.

    dgidb_cid_map: dict of dgidb_drug_id -> (drug_name, pubchem_cid)
    Returns: dict of dgidb_drug_id -> (molregno, inchikey, pubchem_cid)
    """
    if not dgidb_cid_map:
        print("  No DGIdb drugs with PubChem CIDs to process.")
        return {}

    # Build InChIKey -> molregno index from ChEMBL
    cursor = conn.cursor()
    print("  Building InChIKey -> molregno index from ChEMBL...")
    cursor.execute("""
        SELECT standard_inchi_key, molregno FROM compound_structures
        WHERE standard_inchi_key IS NOT NULL
    """)
    inchikey_to_molregno = {row[0]: row[1] for row in cursor.fetchall()}
    print(f"  ChEMBL InChIKeys indexed: {len(inchikey_to_molregno)}")

    # Collect unique CIDs to look up
    cid_to_dgidb = {}  # cid -> list of dgidb_drug_ids
    for dgidb_id, (drug_name, cid) in dgidb_cid_map.items():
        cid_to_dgidb.setdefault(cid, []).append(dgidb_id)

    unique_cids = list(cid_to_dgidb.keys())
    print(f"  Unique PubChem CIDs to look up: {len(unique_cids)}")

    # Fetch InChIKeys in batches
    print(f"  Fetching InChIKeys from PubChem (batch size {batch_size})...")
    cid_to_inchikey = pubchem_cids_to_inchikeys(unique_cids, batch_size=batch_size)
    print(f"  InChIKeys retrieved: {len(cid_to_inchikey)}/{len(unique_cids)}")

    # Match InChIKeys to ChEMBL
    matches = {}
    matched = 0
    no_inchikey = 0
    no_chembl_match = 0

    for dgidb_id, (drug_name, cid) in dgidb_cid_map.items():
        inchikey = cid_to_inchikey.get(cid)
        if not inchikey:
            no_inchikey += 1
            continue

        molregno = inchikey_to_molregno.get(inchikey)
        if molregno:
            matches[dgidb_id] = (molregno, inchikey, cid)
            matched += 1
        else:
            no_chembl_match += 1

    print(f"  InChIKey matches to ChEMBL: {matched}")
    print(f"  No InChIKey from PubChem: {no_inchikey}")
    print(f"  InChIKey not in ChEMBL: {no_chembl_match}")
    return matches


# =============================================================================
# PHASE 4: PUBCHEM CID BRIDGE (for drugs without InChIKey match)
# =============================================================================

def match_via_cid_bridge(conn, dgidb_cid_map, already_matched):
    """
    For DGIdb drugs with PubChem CIDs that didn't match via InChIKey,
    try the CID bridge via compound_pubchem_xref.

    Returns: dict of dgidb_drug_id -> (molregno, pubchem_cid)
    """
    remaining = {k: v for k, v in dgidb_cid_map.items() if k not in already_matched}
    if not remaining:
        print("  No remaining drugs for CID bridge matching.")
        return {}

    cursor = conn.cursor()
    matches = {}
    for dgidb_id, (drug_name, cid) in remaining.items():
        cursor.execute(
            "SELECT molregno FROM compound_pubchem_xref WHERE pubchem_cid = ? LIMIT 1",
            (cid,)
        )
        row = cursor.fetchone()
        if row:
            matches[dgidb_id] = (row[0], cid)

    print(f"  CID bridge matches: {len(matches)}/{len(remaining)} remaining drugs")
    return matches


# =============================================================================
# PHASE 5: UPDATE DATABASE
# =============================================================================

def update_database(conn, inchikey_matches, cid_bridge_matches, dgidb_cid_map):
    """
    Update dgidb_drugs.molregno and cross_dataset_drug_map with new matches.
    """
    cursor = conn.cursor()

    # Build molregno -> pubchem_cid lookup
    cursor.execute("""
        SELECT molregno, pubchem_cid FROM compound_pubchem_xref
        ORDER BY CASE source WHEN 'unichem' THEN 1 WHEN 'ttd_p103' THEN 2 ELSE 3 END
    """)
    molregno_to_cid = {}
    for molregno, cid in cursor.fetchall():
        if molregno not in molregno_to_cid:
            molregno_to_cid[molregno] = cid

    # --- InChIKey matches ---
    inchikey_updated = 0
    for dgidb_id, (molregno, inchikey, pubchem_cid) in inchikey_matches.items():
        # Update dgidb_drugs
        cursor.execute(
            "UPDATE dgidb_drugs SET molregno = ? WHERE dgidb_drug_id = ? AND molregno IS NULL",
            (molregno, dgidb_id)
        )

        # Determine PubChem verdict
        pubchem_chembl = molregno_to_cid.get(molregno)
        if pubchem_cid and pubchem_chembl:
            pubchem_verdict = 'confirmed' if pubchem_cid == pubchem_chembl else 'mismatch'
        else:
            pubchem_verdict = 'unverified'

        # Update or insert into cross_dataset_drug_map
        cursor.execute("""
            INSERT OR REPLACE INTO cross_dataset_drug_map
            (source_db, source_drug_id, molregno, match_method,
             pubchem_cid_source, pubchem_cid_chembl, pubchem_verdict,
             tanimoto, tanimoto_fp_type, tanimoto_verdict)
            VALUES ('DGIdb', ?, ?, 'pubchem_inchikey', ?, ?, ?, NULL, NULL, 'not_computed')
        """, (dgidb_id, molregno, pubchem_cid, pubchem_chembl, pubchem_verdict))
        inchikey_updated += 1

    conn.commit()
    print(f"  InChIKey matches applied: {inchikey_updated}")

    # --- CID bridge matches ---
    cid_updated = 0
    for dgidb_id, (molregno, pubchem_cid) in cid_bridge_matches.items():
        cursor.execute(
            "UPDATE dgidb_drugs SET molregno = ? WHERE dgidb_drug_id = ? AND molregno IS NULL",
            (molregno, dgidb_id)
        )

        pubchem_chembl = molregno_to_cid.get(molregno)
        if pubchem_cid and pubchem_chembl:
            pubchem_verdict = 'confirmed' if pubchem_cid == pubchem_chembl else 'mismatch'
        else:
            pubchem_verdict = 'unverified'

        cursor.execute("""
            INSERT OR REPLACE INTO cross_dataset_drug_map
            (source_db, source_drug_id, molregno, match_method,
             pubchem_cid_source, pubchem_cid_chembl, pubchem_verdict,
             tanimoto, tanimoto_fp_type, tanimoto_verdict)
            VALUES ('DGIdb', ?, ?, 'pubchem_cid', ?, ?, ?, NULL, NULL, 'not_computed')
        """, (dgidb_id, molregno, pubchem_cid, pubchem_chembl, pubchem_verdict))
        cid_updated += 1

    conn.commit()
    print(f"  CID bridge matches applied: {cid_updated}")

    return inchikey_updated, cid_updated


# =============================================================================
# SUMMARY
# =============================================================================

def print_summary(conn):
    cursor = conn.cursor()

    print("\n=== DGIdb Drug Matching Summary ===")

    cursor.execute("SELECT COUNT(*) FROM dgidb_drugs")
    total = cursor.fetchone()[0]
    cursor.execute("SELECT COUNT(*) FROM dgidb_drugs WHERE molregno IS NOT NULL")
    matched = cursor.fetchone()[0]
    print(f"  Total DGIdb drugs: {total}")
    print(f"  Matched to ChEMBL: {matched} ({100 * matched / total:.1f}%)")
    print(f"  Unmapped: {total - matched}")

    print("\n  Match method breakdown (cross_dataset_drug_map):")
    cursor.execute("""
        SELECT match_method, COUNT(*), pubchem_verdict
        FROM cross_dataset_drug_map
        WHERE source_db = 'DGIdb'
        GROUP BY match_method, pubchem_verdict
        ORDER BY COUNT(*) DESC
    """)
    for method, cnt, verdict in cursor.fetchall():
        print(f"    {method} | pubchem={verdict}: {cnt}")

    print("\n  Tanimoto verdict breakdown:")
    cursor.execute("""
        SELECT tanimoto_verdict, COUNT(*)
        FROM cross_dataset_drug_map
        WHERE source_db = 'DGIdb'
        GROUP BY tanimoto_verdict
        ORDER BY COUNT(*) DESC
    """)
    for verdict, cnt in cursor.fetchall():
        print(f"    {verdict}: {cnt}")


# =============================================================================
# MAIN
# =============================================================================

def main():
    skip_api = '--skip-api' in sys.argv
    batch_size = 100
    for i, arg in enumerate(sys.argv):
        if arg == '--batch-size' and i + 1 < len(sys.argv):
            batch_size = int(sys.argv[i + 1])

    print(f"Database: {DB_PATH}")
    print(f"Flags: skip_api={skip_api}, batch_size={batch_size}\n")

    if not os.path.exists(DB_PATH):
        print(f"ERROR: Database not found: {DB_PATH}")
        sys.exit(1)

    conn = sqlite3.connect(DB_PATH)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")

    # Phase 1: Collect existing CIDs for unmapped drugs
    print("=== Phase 1: Collect existing PubChem CIDs ===")
    existing_cids = collect_existing_cids(conn)

    # Phase 2: Fetch new CIDs for drugs without one
    print("\n=== Phase 2: Fetch new PubChem CIDs via name API ===")
    new_cids = fetch_new_cids(conn, skip_api=skip_api)

    # Merge all CID sources
    all_cids = {}
    for dgidb_id, (drug_name, cid) in existing_cids.items():
        all_cids[dgidb_id] = (drug_name, cid)
    for dgidb_id, (drug_name, cid) in new_cids.items():
        all_cids[dgidb_id] = (drug_name, cid)
    print(f"\n  Total DGIdb drugs with PubChem CIDs: {len(all_cids)}")

    # Phase 3: InChIKey matching
    print("\n=== Phase 3: InChIKey-based matching ===")
    inchikey_matches = match_via_inchikey(conn, all_cids, batch_size=batch_size)

    # Phase 4: CID bridge for remaining
    print("\n=== Phase 4: PubChem CID bridge matching ===")
    cid_bridge_matches = match_via_cid_bridge(conn, all_cids, inchikey_matches)

    # Phase 5: Update database
    print("\n=== Phase 5: Update database ===")
    ik_count, cid_count = update_database(conn, inchikey_matches, cid_bridge_matches, all_cids)

    # Summary
    print_summary(conn)

    conn.close()
    print(f"\nDone. New matches: {ik_count} (InChIKey) + {cid_count} (CID bridge) = {ik_count + cid_count} total")


if __name__ == '__main__':
    main()
