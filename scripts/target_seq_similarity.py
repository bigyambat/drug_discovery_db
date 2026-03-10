#!/usr/bin/env python3
"""
Compute protein sequence similarity for gene target mapping validation.

Two phases:
  A. Validate existing DGIdb/TTD -> ChEMBL target mappings by comparing
     protein sequences (same UniProt accession = identity, otherwise align).
  B. Recover unmapped targets by searching against ChEMBL's protein
     sequences using pairwise alignment.

Sequence sources:
  - ChEMBL: component_sequences.sequence (already in DB, 12,785 proteins)
  - DGIdb/TTD: UniProt REST API (fetched by accession)
  - Accession resolution:
      DGIdb: gene_symbol -> accession via uniprot_gene_to_accession.tsv
      TTD:   entry_name -> accession via uniprot_human_idmapping.tsv

Verdicts (stored in cross_dataset_target_map.sequence_verdict):
  - 'confirmed'     : >=90% sequence identity (same or near-identical protein)
  - 'homolog_warn'  : 40-90% identity (related protein, may be valid)
  - 'mismatch'      : <40% identity (likely wrong mapping)
  - 'no_sequence'   : sequence not available for alignment

Dependencies: BioPython (conda install -c conda-forge biopython)

Usage:
  conda run -n drugdb python compute_target_similarity.py [OPTIONS]

  --skip-api          Skip UniProt API sequence fetches (use only DB sequences)
  --skip-recovery     Skip Phase B (unmapped target recovery)
  --max-recovery N    Max unmapped targets to attempt recovery for (default: all)
  --identity-only     Only check accession identity, skip alignments
"""

import sqlite3
import os
import sys
import json
import time
import urllib.request
import urllib.error
from datetime import date

DRUGDB_DIR = os.environ.get('DRUGDB_DIR', os.path.expanduser("~/bigdata/drug_discovery_db"))
DB_PATH = os.path.join(DRUGDB_DIR, "chembl_extended.db")
DOWNLOADS = os.path.join(DRUGDB_DIR, "downloads")

UNIPROT_API = "https://rest.uniprot.org/uniprotkb"
UNIPROT_RATE_LIMIT = 0.1  # 10 req/s

# Sequence identity thresholds
IDENTITY_CONFIRMED = 0.90
IDENTITY_WARN = 0.40


# =============================================================================
# SEQUENCE ALIGNMENT
# =============================================================================

# Standard amino acids in BLOSUM62
_BLOSUM62_ALPHABET = set('ACDEFGHIKLMNPQRSTVWY')


def _clean_sequence(seq):
    """
    Remove non-standard amino acid characters not in BLOSUM62.
    Maps: U->C (selenocysteine->cysteine), O->K (pyrrolysine->lysine),
    strips B, Z, X, J, and any other non-standard characters.
    """
    seq = seq.upper().replace('U', 'C').replace('O', 'K')
    return ''.join(c for c in seq if c in _BLOSUM62_ALPHABET)


def compute_sequence_identity(seq1, seq2):
    """
    Compute global sequence identity between two protein sequences.

    Uses BioPython's PairwiseAligner with BLOSUM62 scoring matrix.
    Returns: (identity_fraction, alignment_score)
    """
    from Bio.Align import PairwiseAligner, substitution_matrices

    if not seq1 or not seq2:
        return None, None

    # For very long sequences, use a length-ratio pre-filter
    len_ratio = min(len(seq1), len(seq2)) / max(len(seq1), len(seq2))
    if len_ratio < 0.3:
        return 0.0, 0.0

    MAX_LEN = 5000
    s1 = _clean_sequence(seq1[:MAX_LEN])
    s2 = _clean_sequence(seq2[:MAX_LEN])

    if not s1 or not s2:
        return None, None

    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aligner.mode = 'global'

    try:
        score = aligner.score(s1, s2)
    except ValueError:
        return None, None

    try:
        self_score = aligner.score(s1, s1)
    except ValueError:
        return None, None
    if self_score == 0:
        return 0.0, score

    identity = score / self_score
    identity = max(0.0, min(1.0, identity))

    return identity, score


def quick_identity(seq1, seq2):
    """Fast exact character-by-character identity."""
    if seq1 == seq2:
        return 1.0
    min_len = min(len(seq1), len(seq2))
    max_len = max(len(seq1), len(seq2))
    if min_len == 0:
        return 0.0
    matches = sum(1 for a, b in zip(seq1, seq2) if a == b)
    return matches / max_len


# =============================================================================
# UNIPROT SEQUENCE FETCHING
# =============================================================================

def fetch_uniprot_sequence(accession):
    """Fetch protein sequence from UniProt REST API by accession."""
    url = f"{UNIPROT_API}/{accession}.fasta"
    try:
        time.sleep(UNIPROT_RATE_LIMIT)
        with urllib.request.urlopen(url, timeout=15) as resp:
            body = resp.read().decode('utf-8').strip()
            lines = body.split('\n')
            seq_lines = [l.strip() for l in lines if not l.startswith('>')]
            return ''.join(seq_lines)
    except urllib.error.HTTPError:
        return None
    except Exception:
        return None


def batch_fetch_uniprot_sequences(accessions, cache=None):
    """Fetch sequences for a list of UniProt accessions."""
    if cache is None:
        cache = {}

    to_fetch = [a for a in accessions if a not in cache and a]
    if not to_fetch:
        return cache

    print(f"  Fetching {len(to_fetch)} sequences from UniProt...")
    fetched = 0
    for i, acc in enumerate(to_fetch):
        seq = fetch_uniprot_sequence(acc)
        if seq:
            cache[acc] = seq
            fetched += 1
        if (i + 1) % 100 == 0:
            print(f"    {i + 1}/{len(to_fetch)} fetched, {fetched} sequences found...")

    print(f"  UniProt sequences fetched: {fetched}/{len(to_fetch)}")
    return cache


# =============================================================================
# MAPPING FILE LOADERS
# =============================================================================

def load_gene_to_accession():
    """Load gene_symbol -> UniProt accession from downloaded TSV."""
    path = os.path.join(DOWNLOADS, "uniprot_gene_to_accession.tsv")
    if not os.path.exists(path):
        print(f"  WARNING: {path} not found")
        return {}
    gene_to_acc = {}
    with open(path, 'r') as f:
        f.readline()
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                acc, gene = parts[0].strip(), parts[1].strip()
                if gene and acc and gene not in gene_to_acc:
                    gene_to_acc[gene] = acc
    print(f"  Gene->accession mappings: {len(gene_to_acc)}")
    return gene_to_acc


def load_entryname_to_accession():
    """Load UniProt entry_name -> accession from downloaded TSV."""
    path = os.path.join(DOWNLOADS, "uniprot_human_idmapping.tsv")
    if not os.path.exists(path):
        print(f"  WARNING: {path} not found")
        return {}
    entry_to_acc = {}
    with open(path, 'r') as f:
        f.readline()
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                acc, entry_name = parts[0].strip(), parts[1].strip()
                if entry_name and acc:
                    entry_to_acc[entry_name] = acc
    print(f"  Entry name->accession mappings: {len(entry_to_acc)}")
    return entry_to_acc


# =============================================================================
# LOAD CHEMBL SEQUENCES
# =============================================================================

def load_chembl_sequences(conn):
    """Load all ChEMBL protein sequences indexed by tid and accession."""
    cursor = conn.cursor()
    cursor.execute("""
        SELECT td.tid, cs.accession, cs.sequence
        FROM target_dictionary td
        JOIN target_components tc ON td.tid = tc.tid
        JOIN component_sequences cs ON tc.component_id = cs.component_id
        WHERE cs.sequence IS NOT NULL AND cs.component_type = 'PROTEIN'
    """)
    tid_to_seq = {}
    tid_to_acc = {}
    acc_to_seq = {}
    acc_to_tid = {}

    for tid, acc, seq in cursor.fetchall():
        if tid not in tid_to_seq:
            tid_to_seq[tid] = seq
            tid_to_acc[tid] = acc
        if acc and acc not in acc_to_seq:
            acc_to_seq[acc] = seq
            acc_to_tid[acc] = tid

    print(f"  ChEMBL targets with sequences: {len(tid_to_seq)}")
    print(f"  ChEMBL accessions with sequences: {len(acc_to_seq)}")
    return tid_to_seq, tid_to_acc, acc_to_seq, acc_to_tid


# =============================================================================
# SCHEMA SETUP
# =============================================================================

def create_target_map_table(conn):
    """Create cross_dataset_target_map table if not exists."""
    conn.execute("""
        CREATE TABLE IF NOT EXISTS cross_dataset_target_map (
            map_id INTEGER PRIMARY KEY AUTOINCREMENT,
            source_db TEXT NOT NULL,
            source_target_id TEXT NOT NULL,
            tid INTEGER NOT NULL,
            match_method TEXT NOT NULL,
            source_accession TEXT,
            chembl_accession TEXT,
            sequence_identity REAL,
            alignment_score REAL,
            sequence_verdict TEXT,
            UNIQUE (source_db, source_target_id)
        )
    """)
    conn.execute("CREATE INDEX IF NOT EXISTS idx_ctmap_tid ON cross_dataset_target_map(tid)")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_ctmap_source ON cross_dataset_target_map(source_db, source_target_id)")
    conn.execute("CREATE INDEX IF NOT EXISTS idx_ctmap_verdict ON cross_dataset_target_map(sequence_verdict)")
    conn.commit()


# =============================================================================
# PHASE A: VALIDATE EXISTING MAPPINGS
# =============================================================================

def validate_existing_mappings(conn, tid_to_seq, tid_to_acc, acc_to_seq,
                               gene_to_acc, entry_to_acc, skip_api=False,
                               identity_only=False):
    """Validate existing DGIdb and TTD target mappings via sequence comparison."""
    cursor = conn.cursor()
    seq_cache = dict(acc_to_seq)

    # --- DGIdb genes ---
    print("\n  Validating DGIdb gene mappings...")
    cursor.execute("SELECT dgidb_gene_id, gene_symbol, tid FROM dgidb_genes WHERE tid IS NOT NULL")
    dgidb_mapped = cursor.fetchall()
    print(f"  DGIdb mapped genes: {len(dgidb_mapped)}")

    dgidb_results = []
    accessions_needed = set()

    for dgidb_id, gene_symbol, tid in dgidb_mapped:
        source_acc = gene_to_acc.get(gene_symbol)
        chembl_acc = tid_to_acc.get(tid)

        if source_acc and chembl_acc and source_acc == chembl_acc:
            dgidb_results.append(('DGIdb', dgidb_id, tid, 'gene_symbol',
                                  source_acc, chembl_acc, 1.0, None, 'confirmed'))
        elif source_acc and chembl_acc:
            if not identity_only:
                accessions_needed.add(source_acc)
                dgidb_results.append(('DGIdb', dgidb_id, tid, 'gene_symbol',
                                      source_acc, chembl_acc, None, None, 'pending_alignment'))
            else:
                dgidb_results.append(('DGIdb', dgidb_id, tid, 'gene_symbol',
                                      source_acc, chembl_acc, None, None, 'no_sequence'))
        elif not source_acc:
            dgidb_results.append(('DGIdb', dgidb_id, tid, 'gene_symbol',
                                  None, chembl_acc, None, None, 'no_sequence'))
        else:
            dgidb_results.append(('DGIdb', dgidb_id, tid, 'gene_symbol',
                                  source_acc, None, None, None, 'no_sequence'))

    # --- TTD targets ---
    print("  Validating TTD target mappings...")
    cursor.execute("SELECT ttd_target_id, uniprot_id, tid FROM ttd_targets WHERE tid IS NOT NULL")
    ttd_mapped = cursor.fetchall()
    print(f"  TTD mapped targets: {len(ttd_mapped)}")

    ttd_results = []

    for ttd_id, uniprot_entry, tid in ttd_mapped:
        source_acc = entry_to_acc.get(uniprot_entry)
        chembl_acc = tid_to_acc.get(tid)

        if source_acc and chembl_acc and source_acc == chembl_acc:
            ttd_results.append(('TTD', ttd_id, tid, 'uniprot_accession',
                                source_acc, chembl_acc, 1.0, None, 'confirmed'))
        elif source_acc and chembl_acc:
            if not identity_only:
                accessions_needed.add(source_acc)
                ttd_results.append(('TTD', ttd_id, tid, 'uniprot_accession',
                                    source_acc, chembl_acc, None, None, 'pending_alignment'))
            else:
                ttd_results.append(('TTD', ttd_id, tid, 'uniprot_accession',
                                    source_acc, chembl_acc, None, None, 'no_sequence'))
        elif not source_acc:
            ttd_results.append(('TTD', ttd_id, tid, 'uniprot_accession',
                                None, chembl_acc, None, None, 'no_sequence'))
        else:
            ttd_results.append(('TTD', ttd_id, tid, 'uniprot_accession',
                                source_acc, None, None, None, 'no_sequence'))

    # Fetch sequences for pending alignments
    if not skip_api and accessions_needed:
        in_chembl = accessions_needed & set(acc_to_seq.keys())
        to_fetch = accessions_needed - in_chembl
        print(f"  Accessions needing alignment: {len(accessions_needed)}")
        print(f"  Already in ChEMBL: {len(in_chembl)}")
        print(f"  Need UniProt fetch: {len(to_fetch)}")
        if to_fetch:
            seq_cache = batch_fetch_uniprot_sequences(list(to_fetch), cache=seq_cache)

    # Run alignments for pending entries
    if not identity_only:
        print("  Running sequence alignments...")
        all_results = dgidb_results + ttd_results
        pending = [(i, r) for i, r in enumerate(all_results) if r[8] == 'pending_alignment']
        print(f"  Alignments to compute: {len(pending)}")

        for idx, (i, r) in enumerate(pending):
            source_acc = r[4]
            chembl_acc = r[5]
            source_seq = seq_cache.get(source_acc)
            chembl_seq = acc_to_seq.get(chembl_acc) or seq_cache.get(chembl_acc)

            if source_seq and chembl_seq:
                identity, score = compute_sequence_identity(source_seq, chembl_seq)
                if identity is not None:
                    if identity >= IDENTITY_CONFIRMED:
                        verdict = 'confirmed'
                    elif identity >= IDENTITY_WARN:
                        verdict = 'homolog_warn'
                    else:
                        verdict = 'mismatch'
                    all_results[i] = r[:6] + (identity, score, verdict)
                else:
                    all_results[i] = r[:6] + (None, None, 'no_sequence')
            else:
                all_results[i] = r[:6] + (None, None, 'no_sequence')

            if (idx + 1) % 100 == 0:
                print(f"    Aligned {idx + 1}/{len(pending)}...")

        dgidb_results = all_results[:len(dgidb_results)]
        ttd_results = all_results[len(dgidb_results):]

    return dgidb_results, ttd_results


# =============================================================================
# PHASE B: RECOVER UNMAPPED TARGETS
# =============================================================================

def recover_unmapped_targets(conn, tid_to_seq, tid_to_acc, acc_to_seq, acc_to_tid,
                             gene_to_acc, entry_to_acc, skip_api=False,
                             max_recovery=None):
    """Attempt to find ChEMBL targets for unmapped DGIdb/TTD targets."""
    cursor = conn.cursor()
    seq_cache = dict(acc_to_seq)
    recovery_results = []

    # --- DGIdb unmapped genes ---
    print("\n  Recovering unmapped DGIdb genes...")
    cursor.execute("SELECT dgidb_gene_id, gene_symbol FROM dgidb_genes WHERE tid IS NULL AND gene_symbol IS NOT NULL")
    dgidb_unmapped = cursor.fetchall()
    print(f"  Unmapped DGIdb genes: {len(dgidb_unmapped)}")

    dgidb_with_acc = []
    for dgidb_id, gene_symbol in dgidb_unmapped:
        acc = gene_to_acc.get(gene_symbol)
        if acc:
            dgidb_with_acc.append((dgidb_id, gene_symbol, acc))

    print(f"  With UniProt accession: {len(dgidb_with_acc)}")

    direct_matched = 0
    need_alignment = []
    for dgidb_id, gene_symbol, acc in dgidb_with_acc:
        if acc in acc_to_tid:
            tid = acc_to_tid[acc]
            recovery_results.append(('DGIdb', dgidb_id, tid, 'sequence_similarity',
                                     acc, acc, 1.0, None, 'confirmed'))
            direct_matched += 1
        else:
            need_alignment.append((dgidb_id, gene_symbol, acc))

    print(f"  Direct accession matches (missed by original mapping): {direct_matched}")
    print(f"  Need sequence search: {len(need_alignment)}")

    # --- TTD unmapped targets ---
    print("\n  Recovering unmapped TTD targets...")
    cursor.execute("SELECT ttd_target_id, uniprot_id FROM ttd_targets WHERE tid IS NULL AND uniprot_id IS NOT NULL")
    ttd_unmapped = cursor.fetchall()
    print(f"  Unmapped TTD targets: {len(ttd_unmapped)}")

    ttd_with_acc = []
    for ttd_id, entry_name in ttd_unmapped:
        acc = entry_to_acc.get(entry_name)
        if acc:
            ttd_with_acc.append((ttd_id, entry_name, acc))

    print(f"  With UniProt accession: {len(ttd_with_acc)}")

    ttd_direct = 0
    ttd_need_alignment = []
    for ttd_id, entry_name, acc in ttd_with_acc:
        if acc in acc_to_tid:
            tid = acc_to_tid[acc]
            recovery_results.append(('TTD', ttd_id, tid, 'sequence_similarity',
                                     acc, acc, 1.0, None, 'confirmed'))
            ttd_direct += 1
        else:
            ttd_need_alignment.append((ttd_id, entry_name, acc))

    print(f"  Direct accession matches: {ttd_direct}")
    print(f"  Need sequence search: {len(ttd_need_alignment)}")

    # Combine all targets needing sequence search
    all_need_search = (
        [('DGIdb', did, gs, acc) for did, gs, acc in need_alignment] +
        [('TTD', tid, en, acc) for tid, en, acc in ttd_need_alignment]
    )

    if max_recovery is not None:
        all_need_search = all_need_search[:max_recovery]

    if all_need_search and not skip_api:
        print(f"\n  Sequence search for {len(all_need_search)} targets...")

        search_accs = list(set(r[3] for r in all_need_search))
        seq_cache = batch_fetch_uniprot_sequences(search_accs, cache=seq_cache)

        chembl_seqs_by_len = {}
        for acc, seq in acc_to_seq.items():
            bucket = len(seq) // 100
            chembl_seqs_by_len.setdefault(bucket, []).append((acc, seq))

        searched = 0
        found = 0
        for source_db, source_id, name, source_acc in all_need_search:
            source_seq = seq_cache.get(source_acc)
            if not source_seq:
                recovery_results.append((source_db, source_id, None, 'sequence_similarity',
                                         source_acc, None, None, None, 'no_sequence'))
                continue

            source_len = len(source_seq)
            best_identity = 0.0
            best_acc = None
            best_score = None

            min_bucket = max(0, (source_len // 2) // 100)
            max_bucket = (source_len * 2) // 100

            candidates = []
            for b in range(min_bucket, max_bucket + 1):
                candidates.extend(chembl_seqs_by_len.get(b, []))

            MAX_CANDIDATES = 200
            if len(candidates) > MAX_CANDIDATES:
                candidates.sort(key=lambda x: abs(len(x[1]) - source_len))
                candidates = candidates[:MAX_CANDIDATES]

            for chembl_acc, chembl_seq in candidates:
                identity, score = compute_sequence_identity(source_seq, chembl_seq)
                if identity and identity > best_identity:
                    best_identity = identity
                    best_acc = chembl_acc
                    best_score = score
                    if identity >= 0.99:
                        break

            if best_acc and best_identity >= IDENTITY_WARN:
                tid = acc_to_tid.get(best_acc)
                if tid:
                    if best_identity >= IDENTITY_CONFIRMED:
                        verdict = 'confirmed'
                    else:
                        verdict = 'homolog_warn'
                    recovery_results.append((source_db, source_id, tid, 'sequence_similarity',
                                             source_acc, best_acc, best_identity, best_score, verdict))
                    found += 1

            searched += 1
            if searched % 50 == 0:
                print(f"    Searched {searched}/{len(all_need_search)}, found {found} matches...")

        print(f"  Sequence search complete: {found}/{searched} targets matched")

    total_recovered = len([r for r in recovery_results if r[2] is not None])
    print(f"\n  Total recoverable targets: {total_recovered}")

    return recovery_results


# =============================================================================
# STORE RESULTS
# =============================================================================

def store_results(conn, validation_results, recovery_results):
    """Store all results into cross_dataset_target_map."""
    cursor = conn.cursor()

    all_results = validation_results + [r for r in recovery_results if r[2] is not None]

    inserted = 0
    for r in all_results:
        source_db, source_id, tid, method, src_acc, chembl_acc, identity, score, verdict = r
        cursor.execute("""
            INSERT OR REPLACE INTO cross_dataset_target_map
            (source_db, source_target_id, tid, match_method,
             source_accession, chembl_accession, sequence_identity,
             alignment_score, sequence_verdict)
            VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
        """, (source_db, source_id, tid, method,
              src_acc, chembl_acc, identity, score, verdict))
        inserted += 1

    conn.commit()
    print(f"  Stored {inserted} entries in cross_dataset_target_map")

    recovered_dgidb = 0
    recovered_ttd = 0
    for r in recovery_results:
        source_db, source_id, tid, method, *_ = r
        if tid is None:
            continue
        if source_db == 'DGIdb':
            cursor.execute("UPDATE dgidb_genes SET tid = ? WHERE dgidb_gene_id = ? AND tid IS NULL",
                           (tid, source_id))
            if cursor.rowcount > 0:
                recovered_dgidb += 1
                cursor.execute("INSERT OR IGNORE INTO target_xrefs (tid, source_db, source_id) VALUES (?, 'DGIdb', ?)",
                               (tid, source_id))
        elif source_db == 'TTD':
            cursor.execute("UPDATE ttd_targets SET tid = ? WHERE ttd_target_id = ? AND tid IS NULL",
                           (tid, source_id))
            if cursor.rowcount > 0:
                recovered_ttd += 1
                cursor.execute("INSERT OR IGNORE INTO target_xrefs (tid, source_db, source_id) VALUES (?, 'TTD', ?)",
                               (tid, source_id))

    conn.commit()
    if recovered_dgidb or recovered_ttd:
        print(f"  Recovered targets: DGIdb={recovered_dgidb}, TTD={recovered_ttd}")

    return inserted


# =============================================================================
# SUMMARY
# =============================================================================

def print_summary(conn):
    cursor = conn.cursor()

    print("\n=== Target Mapping Validation Summary ===")

    cursor.execute("""
        SELECT source_db, sequence_verdict, COUNT(*)
        FROM cross_dataset_target_map
        GROUP BY source_db, sequence_verdict
        ORDER BY source_db, COUNT(*) DESC
    """)
    results = cursor.fetchall()

    current_db = None
    for db, verdict, cnt in results:
        if db != current_db:
            print(f"\n  {db}:")
            current_db = db
        print(f"    {verdict}: {cnt}")

    print("\n  Match method breakdown:")
    cursor.execute("""
        SELECT source_db, match_method, COUNT(*)
        FROM cross_dataset_target_map
        GROUP BY source_db, match_method
        ORDER BY source_db, COUNT(*) DESC
    """)
    for db, method, cnt in cursor.fetchall():
        print(f"    {db} | {method}: {cnt}")

    print("\n  Overall target mapping rates:")
    for table, id_col, label in [
        ('dgidb_genes', 'dgidb_gene_id', 'DGIdb genes'),
        ('ttd_targets', 'ttd_target_id', 'TTD targets')
    ]:
        cursor.execute(f"SELECT COUNT(*) FROM {table}")
        total = cursor.fetchone()[0]
        cursor.execute(f"SELECT COUNT(*) FROM {table} WHERE tid IS NOT NULL")
        mapped = cursor.fetchone()[0]
        pct = 100 * mapped / total if total > 0 else 0
        print(f"    {label}: {mapped}/{total} ({pct:.1f}%)")

    cursor.execute("""
        SELECT AVG(sequence_identity), MIN(sequence_identity), MAX(sequence_identity)
        FROM cross_dataset_target_map
        WHERE sequence_identity IS NOT NULL
    """)
    row = cursor.fetchone()
    if row and row[0] is not None:
        print(f"\n  Sequence identity: avg={row[0]:.3f}, min={row[1]:.3f}, max={row[2]:.3f}")


# =============================================================================
# MAIN
# =============================================================================

def main():
    skip_api = '--skip-api' in sys.argv
    skip_recovery = '--skip-recovery' in sys.argv
    identity_only = '--identity-only' in sys.argv
    max_recovery = None

    for i, arg in enumerate(sys.argv):
        if arg == '--max-recovery' and i + 1 < len(sys.argv):
            max_recovery = int(sys.argv[i + 1])

    print(f"Database: {DB_PATH}")
    print(f"Flags: skip_api={skip_api}, skip_recovery={skip_recovery}, "
          f"identity_only={identity_only}, max_recovery={max_recovery}\n")

    if not os.path.exists(DB_PATH):
        print(f"ERROR: Database not found: {DB_PATH}")
        sys.exit(1)

    conn = sqlite3.connect(DB_PATH)
    conn.execute("PRAGMA journal_mode=WAL")
    conn.execute("PRAGMA synchronous=NORMAL")

    print("=== Setup ===")
    create_target_map_table(conn)

    print("\n=== Loading reference data ===")
    gene_to_acc = load_gene_to_accession()
    entry_to_acc = load_entryname_to_accession()
    tid_to_seq, tid_to_acc, acc_to_seq, acc_to_tid = load_chembl_sequences(conn)

    print("\n=== Phase A: Validate existing mappings ===")
    dgidb_results, ttd_results = validate_existing_mappings(
        conn, tid_to_seq, tid_to_acc, acc_to_seq,
        gene_to_acc, entry_to_acc,
        skip_api=skip_api, identity_only=identity_only
    )

    validation_results = dgidb_results + ttd_results

    verdicts = {}
    for r in validation_results:
        v = r[8]
        verdicts[v] = verdicts.get(v, 0) + 1
    print(f"\n  Validation results: {verdicts}")

    recovery_results = []
    if not skip_recovery:
        print("\n=== Phase B: Recover unmapped targets ===")
        recovery_results = recover_unmapped_targets(
            conn, tid_to_seq, tid_to_acc, acc_to_seq, acc_to_tid,
            gene_to_acc, entry_to_acc,
            skip_api=skip_api, max_recovery=max_recovery
        )

    print("\n=== Storing results ===")
    store_results(conn, validation_results, recovery_results)

    print_summary(conn)

    conn.close()
    print("\nDone.")


if __name__ == '__main__':
    main()
