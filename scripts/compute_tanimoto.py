#!/usr/bin/env python3
"""
Compute Tanimoto similarity for cross-dataset drug mappings to detect false positives.

Scope: name-matched DGIdb->ChEMBL pairs only.
  - InChIKey and ChEBI matches are structurally exact (Tanimoto = 1.0 by definition).
  - Name-matched pairs (drug_name_exact, claim_name_exact, *_normalized) carry
    the highest false-positive risk and are where Tanimoto adds real signal.

Fingerprint: Morgan ECFP4 (radius=2, 2048 bits) -- industry standard for drug-likeness.

Tanimoto verdicts:
  >= 0.85  -> 'confirmed'      (same or very closely related compound)
  0.40-0.85 -> 'similar_warn'  (structurally related but not identical, review)
  < 0.40   -> 'false_positive' (likely wrong name match)
  NULL SMILES -> 'no_structure'

SMILES sources:
  - ChEMBL side: compound_structures.canonical_smiles (already in DB)
  - DGIdb side: PubChem REST API by drug name (fetched on demand, cached in
                cross_dataset_drug_map.pubchem_cid_source + separate SMILES cache)

Usage:
  python compute_tanimoto.py [--dry-run] [--limit N] [--batch-size N]

  --dry-run     Print results without updating the database
  --limit N     Only process N pairs (useful for testing)
  --batch-size  DB commit frequency (default: 100)

Requirements:
  conda install -c conda-forge rdkit
  (requests is stdlib-compatible via urllib, no extra install needed)
"""

import sqlite3
import os
import sys
import time
import urllib.request
import urllib.parse
import urllib.error
from datetime import date

DRUGDB_DIR = os.environ.get('DRUGDB_DIR', os.path.expanduser("~/bigdata/drug_discovery_db"))
DB_PATH = os.path.join(DRUGDB_DIR, "chembl_extended.db")

PUBCHEM_API = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
PUBCHEM_RATE_LIMIT_SLEEP = 0.21  # ~4.7 req/s

TANIMOTO_CONFIRMED = 0.85
TANIMOTO_WARN = 0.40
FP_TYPE = 'morgan_r2_2048'

NAME_MATCH_METHODS = {
    'drug_name_exact', 'claim_name_exact',
    'drug_name_normalized', 'claim_name_normalized',
}


# =============================================================================
# RDKIT FINGERPRINTS
# =============================================================================

def load_rdkit():
    """Import RDKit lazily to give a clean error message if not installed."""
    try:
        import rdkit
        from rdkit import Chem
        from rdkit.Chem import DataStructs
        from rdkit.Chem.rdFingerprintGenerator import GetMorganGenerator
        # Suppress RDKit deprecation warnings
        from rdkit import RDLogger
        RDLogger.DisableLog('rdApp.*')
        return Chem, GetMorganGenerator, DataStructs
    except ImportError:
        print("ERROR: RDKit is not installed.")
        print("  Install with: conda install -c conda-forge rdkit")
        sys.exit(1)


def smiles_to_morgan_fp(smiles, Chem, GetMorganGenerator, radius=2, nbits=2048):
    """Convert SMILES to Morgan fingerprint. Returns None if SMILES is invalid."""
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    gen = GetMorganGenerator(radius=radius, fpSize=nbits)
    return gen.GetFingerprint(mol)


def tanimoto(fp_a, fp_b, DataStructs):
    """Compute Tanimoto similarity between two Morgan fingerprints."""
    if fp_a is None or fp_b is None:
        return None
    return DataStructs.TanimotoSimilarity(fp_a, fp_b)


def tanimoto_verdict(score):
    """Translate Tanimoto score to a verdict string."""
    if score is None:
        return 'no_structure'
    if score >= TANIMOTO_CONFIRMED:
        return 'confirmed'
    if score >= TANIMOTO_WARN:
        return 'similar_warn'
    return 'false_positive'


# =============================================================================
# PUBCHEM SMILES LOOKUP
# =============================================================================

def pubchem_name_to_smiles(drug_name):
    """
    Fetch canonical SMILES from PubChem by drug name.
    Returns SMILES string or None.
    """
    encoded = urllib.parse.quote(drug_name)
    url = f"{PUBCHEM_API}/name/{encoded}/property/CanonicalSMILES/TXT"
    try:
        time.sleep(PUBCHEM_RATE_LIMIT_SLEEP)
        with urllib.request.urlopen(url, timeout=10) as resp:
            body = resp.read().decode('utf-8').strip()
            lines = [l.strip() for l in body.splitlines() if l.strip()]
            return lines[0] if lines else None
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None
        return None
    except Exception:
        return None


def pubchem_cid_to_smiles(cid):
    """Fetch canonical SMILES from PubChem by CID. Returns SMILES or None."""
    url = f"{PUBCHEM_API}/cid/{cid}/property/CanonicalSMILES/TXT"
    try:
        time.sleep(PUBCHEM_RATE_LIMIT_SLEEP)
        with urllib.request.urlopen(url, timeout=10) as resp:
            body = resp.read().decode('utf-8').strip()
            lines = [l.strip() for l in body.splitlines() if l.strip()]
            return lines[0] if lines else None
    except Exception:
        return None


def get_source_smiles(dgidb_id, drug_name, pubchem_cid_source, smiles_cache):
    """
    Get SMILES for the DGIdb drug (the left-hand side of the match).
    Strategy:
      1. If we already have pubchem_cid_source, use CID -> SMILES
      2. Otherwise, use drug name -> SMILES
      3. Cache results to avoid redundant API calls
    """
    if dgidb_id in smiles_cache:
        return smiles_cache[dgidb_id]

    smiles = None
    if pubchem_cid_source:
        smiles = pubchem_cid_to_smiles(pubchem_cid_source)
    if not smiles and drug_name:
        smiles = pubchem_name_to_smiles(drug_name)

    smiles_cache[dgidb_id] = smiles
    return smiles


# =============================================================================
# MAIN COMPUTATION LOOP
# =============================================================================

def compute_tanimoto_for_name_matches(conn, dry_run=False, limit=None, batch_size=100):
    """
    Query cross_dataset_drug_map for name-matched DGIdb pairs,
    fetch source SMILES from PubChem, compute Morgan Tanimoto vs ChEMBL SMILES,
    update tanimoto + tanimoto_verdict.
    """
    Chem, GetMorganGenerator, DataStructs = load_rdkit()

    cursor = conn.cursor()

    # Fetch name-matched DGIdb pairs that haven't been computed yet
    methods_placeholder = ','.join('?' * len(NAME_MATCH_METHODS))
    query = f"""
        SELECT cdm.map_id, cdm.source_drug_id, cdm.molregno,
               cdm.match_method, cdm.pubchem_cid_source,
               dd.drug_name,
               cs.canonical_smiles AS chembl_smiles
        FROM cross_dataset_drug_map cdm
        JOIN dgidb_drugs dd ON cdm.source_drug_id = dd.dgidb_drug_id
        LEFT JOIN compound_structures cs ON cdm.molregno = cs.molregno
        WHERE cdm.source_db = 'DGIdb'
          AND cdm.match_method IN ({methods_placeholder})
          AND cdm.tanimoto IS NULL
        ORDER BY cdm.map_id
    """
    params = list(NAME_MATCH_METHODS)
    if limit:
        query += f" LIMIT {int(limit)}"

    cursor.execute(query, params)
    pairs = cursor.fetchall()
    print(f"Name-matched pairs to process: {len(pairs)}")

    if not pairs:
        print("No name-matched pairs found. Run build_pubchem_xref.py first.")
        return

    smiles_cache = {}
    results = []
    no_chembl_smiles = 0
    no_source_smiles = 0
    computed = 0

    for i, (map_id, dgidb_id, molregno, method, pubchem_src, drug_name, chembl_smiles) in enumerate(pairs):
        if not chembl_smiles:
            no_chembl_smiles += 1
            score = None
            verdict = 'no_structure'
        else:
            source_smiles = get_source_smiles(dgidb_id, drug_name, pubchem_src, smiles_cache)
            if not source_smiles:
                no_source_smiles += 1
                score = None
                verdict = 'no_structure'
            else:
                fp_chembl = smiles_to_morgan_fp(chembl_smiles, Chem, GetMorganGenerator)
                fp_source = smiles_to_morgan_fp(source_smiles, Chem, GetMorganGenerator)
                score = tanimoto(fp_chembl, fp_source, DataStructs)
                verdict = tanimoto_verdict(score)
                computed += 1

        results.append((score, FP_TYPE if score is not None else None, verdict, map_id))

        if (i + 1) % batch_size == 0:
            if not dry_run:
                cursor.executemany(
                    "UPDATE cross_dataset_drug_map SET tanimoto=?, tanimoto_fp_type=?, "
                    "tanimoto_verdict=? WHERE map_id=?",
                    results
                )
                conn.commit()
            else:
                _print_dry_run_batch(results, pairs, i, batch_size)
            results = []
            print(f"  Progress: {i+1}/{len(pairs)} processed "
                  f"({computed} scored, {no_source_smiles} no source SMILES, "
                  f"{no_chembl_smiles} no ChEMBL SMILES)")

    # Final batch
    if results:
        if not dry_run:
            cursor.executemany(
                "UPDATE cross_dataset_drug_map SET tanimoto=?, tanimoto_fp_type=?, "
                "tanimoto_verdict=? WHERE map_id=?",
                results
            )
            conn.commit()

    print(f"\n=== Tanimoto computation complete ===")
    print(f"  Total pairs:         {len(pairs)}")
    print(f"  Scores computed:     {computed}")
    print(f"  No ChEMBL SMILES:    {no_chembl_smiles}")
    print(f"  No source SMILES:    {no_source_smiles}")

    if not dry_run:
        print_verdict_distribution(conn)


def _print_dry_run_batch(results, pairs, end_idx, batch_size):
    start_idx = end_idx - batch_size + 1
    print(f"\n  [DRY RUN] Batch {start_idx}-{end_idx}:")
    for score, fp_type, verdict, map_id in results[:5]:
        print(f"    map_id={map_id} tanimoto={score:.4f if score else 'None'} verdict={verdict}")
    if len(results) > 5:
        print(f"    ... ({len(results)-5} more)")


def print_verdict_distribution(conn):
    cursor = conn.cursor()
    print("\n=== Tanimoto verdict distribution (name-matched DGIdb pairs) ===")
    cursor.execute("""
        SELECT tanimoto_verdict, COUNT(*),
               ROUND(AVG(tanimoto), 3) AS avg_tanimoto,
               ROUND(MIN(tanimoto), 3) AS min_tanimoto,
               ROUND(MAX(tanimoto), 3) AS max_tanimoto
        FROM cross_dataset_drug_map
        WHERE source_db = 'DGIdb'
          AND match_method IN ('drug_name_exact','claim_name_exact',
                               'drug_name_normalized','claim_name_normalized')
        GROUP BY tanimoto_verdict
        ORDER BY COUNT(*) DESC
    """)
    print(f"  {'Verdict':<20} {'Count':>6} {'Avg':>7} {'Min':>7} {'Max':>7}")
    print(f"  {'-'*51}")
    for verdict, cnt, avg, mn, mx in cursor.fetchall():
        avg_s = f"{avg:.3f}" if avg else "   N/A"
        min_s = f"{mn:.3f}" if mn else "   N/A"
        max_s = f"{mx:.3f}" if mx else "   N/A"
        print(f"  {verdict or 'NULL':<20} {cnt:>6} {avg_s:>7} {min_s:>7} {max_s:>7}")

    print("\n=== False positive examples (Tanimoto < 0.40) ===")
    cursor.execute("""
        SELECT cdm.source_drug_id, md.pref_name, cdm.match_method,
               cdm.tanimoto, cdm.pubchem_verdict
        FROM cross_dataset_drug_map cdm
        JOIN molecule_dictionary md ON cdm.molregno = md.molregno
        WHERE cdm.tanimoto_verdict = 'false_positive'
        ORDER BY cdm.tanimoto ASC
        LIMIT 10
    """)
    rows = cursor.fetchall()
    if rows:
        print(f"  {'DGIdb drug':<30} {'ChEMBL name':<30} {'method':<25} {'Tanimoto':>9}")
        print(f"  {'-'*99}")
        for dgidb_id, chembl_name, method, tan, pc_verdict in rows:
            print(f"  {str(dgidb_id):<30} {str(chembl_name):<30} {method:<25} {tan:>9.4f}")
    else:
        print("  None found yet.")


# =============================================================================
# MAIN
# =============================================================================

def main():
    dry_run = '--dry-run' in sys.argv
    limit = None
    batch_size = 100

    for arg in sys.argv[1:]:
        if arg.startswith('--limit='):
            limit = int(arg.split('=')[1])
        elif arg.startswith('--batch-size='):
            batch_size = int(arg.split('=')[1])

    print(f"Database: {DB_PATH}")
    print(f"Dry run: {dry_run}")
    if limit:
        print(f"Limit: {limit} pairs")
    print()

    conn = sqlite3.connect(DB_PATH)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")

    compute_tanimoto_for_name_matches(conn, dry_run=dry_run, limit=limit, batch_size=batch_size)

    conn.close()


if __name__ == "__main__":
    main()
