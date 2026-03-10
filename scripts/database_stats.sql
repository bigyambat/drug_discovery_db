-- ============================================
-- Drug Discovery Database Statistics
-- ============================================
-- Run with: sqlite3 chembl_extended.db < scripts/database_stats.sql
-- Or:       sqlite3 chembl_extended.db ".read scripts/database_stats.sql"

.mode column
.headers on
.width 40 12 12 8

-- ============================================
-- 1. TABLE SIZES
-- ============================================
SELECT '=== 1. TABLE SIZES ===' AS '';
SELECT 'molecule_dictionary' AS tbl, COUNT(*) AS rows FROM molecule_dictionary
UNION ALL SELECT 'compound_structures', COUNT(*) FROM compound_structures
UNION ALL SELECT 'compound_properties', COUNT(*) FROM compound_properties
UNION ALL SELECT 'target_dictionary', COUNT(*) FROM target_dictionary
UNION ALL SELECT 'component_sequences', COUNT(*) FROM component_sequences
UNION ALL SELECT 'activities', COUNT(*) FROM activities
UNION ALL SELECT 'assays', COUNT(*) FROM assays
UNION ALL SELECT 'docs', COUNT(*) FROM docs
UNION ALL SELECT 'compound_records', COUNT(*) FROM compound_records
UNION ALL SELECT 'drug_mechanism', COUNT(*) FROM drug_mechanism
UNION ALL SELECT 'drug_indication', COUNT(*) FROM drug_indication
UNION ALL SELECT 'ttd_targets', COUNT(*) FROM ttd_targets
UNION ALL SELECT 'ttd_drugs', COUNT(*) FROM ttd_drugs
UNION ALL SELECT 'ttd_drug_target_mapping', COUNT(*) FROM ttd_drug_target_mapping
UNION ALL SELECT 'ttd_diseases', COUNT(*) FROM ttd_diseases
UNION ALL SELECT 'dgidb_genes', COUNT(*) FROM dgidb_genes
UNION ALL SELECT 'dgidb_drugs', COUNT(*) FROM dgidb_drugs
UNION ALL SELECT 'dgidb_interactions', COUNT(*) FROM dgidb_interactions
UNION ALL SELECT 'dgidb_interaction_types', COUNT(*) FROM dgidb_interaction_types
UNION ALL SELECT 'dgidb_gene_categories', COUNT(*) FROM dgidb_gene_categories
UNION ALL SELECT 'compound_xrefs', COUNT(*) FROM compound_xrefs
UNION ALL SELECT 'target_xrefs', COUNT(*) FROM target_xrefs
UNION ALL SELECT 'aging_pathways', COUNT(*) FROM aging_pathways
UNION ALL SELECT 'compound_aging_annotation', COUNT(*) FROM compound_aging_annotation
UNION ALL SELECT 'target_aging_annotation', COUNT(*) FROM target_aging_annotation
UNION ALL SELECT 'import_metadata', COUNT(*) FROM import_metadata;

-- ============================================
-- 2. CROSS-DATABASE MAPPING SUCCESS RATES
-- ============================================
SELECT '';
SELECT '=== 2. MAPPING SUCCESS RATES ===' AS '';

SELECT 'TTD drugs -> ChEMBL' AS mapping,
    COUNT(*) AS total,
    SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END) AS mapped,
    ROUND(100.0 * SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END) / MAX(COUNT(*), 1), 1) AS pct
FROM ttd_drugs

UNION ALL
SELECT 'TTD targets -> ChEMBL',
    COUNT(*), SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END),
    ROUND(100.0 * SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END) / MAX(COUNT(*), 1), 1)
FROM ttd_targets

UNION ALL
SELECT 'DGIdb drugs -> ChEMBL',
    COUNT(*), SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END),
    ROUND(100.0 * SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END) / MAX(COUNT(*), 1), 1)
FROM dgidb_drugs

UNION ALL
SELECT 'DGIdb genes -> ChEMBL',
    COUNT(*), SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END),
    ROUND(100.0 * SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END) / MAX(COUNT(*), 1), 1)
FROM dgidb_genes;

-- ============================================
-- 3. TTD DRUG MAPPING METHOD BREAKDOWN
-- ============================================
SELECT '';
SELECT '=== 3. TTD DRUG MAPPING METHODS ===' AS '';

SELECT COALESCE(confidence, 'unmapped') AS method, COUNT(*) AS count
FROM ttd_drugs
LEFT JOIN compound_xrefs ON ttd_drugs.molregno = compound_xrefs.molregno
    AND compound_xrefs.source_db = 'TTD'
GROUP BY method
ORDER BY count DESC;

-- ============================================
-- 4. COMPOUND OVERLAP ACROSS SOURCES
-- ============================================
SELECT '';
SELECT '=== 4. COMPOUND OVERLAP ACROSS SOURCES ===' AS '';

SELECT 'ChEMBL + TTD + DGIdb (all 3)' AS overlap, COUNT(*) AS compounds
FROM molecule_dictionary md
WHERE md.molregno IN (SELECT molregno FROM ttd_drugs WHERE molregno IS NOT NULL)
  AND md.molregno IN (SELECT molregno FROM dgidb_drugs WHERE molregno IS NOT NULL)

UNION ALL
SELECT 'ChEMBL + TTD only', COUNT(*)
FROM molecule_dictionary md
WHERE md.molregno IN (SELECT molregno FROM ttd_drugs WHERE molregno IS NOT NULL)
  AND md.molregno NOT IN (SELECT molregno FROM dgidb_drugs WHERE molregno IS NOT NULL)

UNION ALL
SELECT 'ChEMBL + DGIdb only', COUNT(*)
FROM molecule_dictionary md
WHERE md.molregno IN (SELECT molregno FROM dgidb_drugs WHERE molregno IS NOT NULL)
  AND md.molregno NOT IN (SELECT molregno FROM ttd_drugs WHERE molregno IS NOT NULL)

UNION ALL
SELECT 'TTD only (unmapped)', COUNT(*)
FROM ttd_drugs WHERE molregno IS NULL

UNION ALL
SELECT 'DGIdb only (unmapped)', COUNT(*)
FROM dgidb_drugs WHERE molregno IS NULL;

-- ============================================
-- 5. UNIFIED VIEW: ROWS PER SOURCE
-- ============================================
SELECT '';
SELECT '=== 5. UNIFIED VIEW ROWS PER SOURCE ===' AS '';

SELECT source, COUNT(*) AS interaction_rows
FROM unified_drug_targets
GROUP BY source
ORDER BY interaction_rows DESC;

-- ============================================
-- 6. SPOT CHECK: KNOWN DRUGS
-- ============================================
SELECT '';
SELECT '=== 6. SPOT CHECK: KNOWN DRUGS ===' AS '';

.width 12 20 4 10 6 7
SELECT
    md.chembl_id,
    md.pref_name,
    md.max_phase,
    (SELECT COUNT(*) FROM activities a WHERE a.molregno = md.molregno) AS chembl_act,
    (SELECT COUNT(*) FROM ttd_drugs t WHERE t.molregno = md.molregno) AS in_ttd,
    (SELECT COUNT(*) FROM dgidb_drugs d WHERE d.molregno = md.molregno) AS in_dgidb
FROM molecule_dictionary md
WHERE md.chembl_id IN (
    'CHEMBL25',      -- aspirin
    'CHEMBL1431',    -- metformin
    'CHEMBL941',     -- imatinib
    'CHEMBL413',     -- rapamycin/sirolimus
    'CHEMBL1201631', -- rapamycin alt ID
    'CHEMBL428'      -- metformin alt ID
)
ORDER BY md.chembl_id;

-- ============================================
-- 7. TTD DISEASE COVERAGE
-- ============================================
.width 40 12 12 8
SELECT '';
SELECT '=== 7. TTD DISEASE COVERAGE ===' AS '';

SELECT
    COUNT(*) AS total_entries,
    COUNT(DISTINCT disease_name) AS unique_diseases,
    SUM(CASE WHEN icd11_code IS NOT NULL THEN 1 ELSE 0 END) AS with_icd11
FROM ttd_diseases;

SELECT '';
SELECT '--- Top 10 diseases by target count ---' AS '';
SELECT disease_name, COUNT(DISTINCT ttd_target_id) AS target_count
FROM ttd_diseases
GROUP BY disease_name
ORDER BY target_count DESC
LIMIT 10;

-- ============================================
-- 8. DGIDB INTERACTION QUALITY
-- ============================================
SELECT '';
SELECT '=== 8. DGIDB INTERACTION STATS ===' AS '';

SELECT '--- Interaction types ---' AS '';
SELECT interaction_type, COUNT(*) AS count
FROM dgidb_interaction_types
GROUP BY interaction_type
ORDER BY count DESC
LIMIT 15;

SELECT '';
SELECT '--- Top druggability categories ---' AS '';
SELECT category, COUNT(*) AS gene_count
FROM dgidb_gene_categories
GROUP BY category
ORDER BY gene_count DESC
LIMIT 10;

-- ============================================
-- 9. CHEMBL ACTIVITY DATA QUALITY
-- ============================================
SELECT '';
SELECT '=== 9. CHEMBL ACTIVITY QUALITY ===' AS '';

SELECT
    COUNT(*) AS total_activities,
    SUM(CASE WHEN pchembl_value IS NOT NULL THEN 1 ELSE 0 END) AS with_pchembl,
    ROUND(100.0 * SUM(CASE WHEN pchembl_value IS NOT NULL THEN 1 ELSE 0 END) / MAX(COUNT(*), 1), 1) AS pct_pchembl,
    ROUND(AVG(CASE WHEN pchembl_value IS NOT NULL THEN pchembl_value END), 2) AS avg_pchembl
FROM activities;

SELECT '';
SELECT '--- Most common activity types ---' AS '';
SELECT standard_type, COUNT(*) AS count
FROM activities
WHERE standard_type IS NOT NULL
GROUP BY standard_type
ORDER BY count DESC
LIMIT 10;

-- ============================================
-- 10. IMPORT METADATA
-- ============================================
SELECT '';
SELECT '=== 10. IMPORT METADATA ===' AS '';

SELECT source_db, version, import_date, record_count, notes
FROM import_metadata;

-- ============================================
-- EXPECTED RANGES (for reference)
-- ============================================
SELECT '';
SELECT '=== EXPECTED HEALTHY RANGES ===' AS '';
SELECT 'molecule_dictionary' AS check_item, '~2.4M rows' AS expected
UNION ALL SELECT 'activities', '~20M rows'
UNION ALL SELECT 'TTD drugs -> ChEMBL pct', '30-50%'
UNION ALL SELECT 'TTD targets -> ChEMBL pct', '40-70%'
UNION ALL SELECT 'DGIdb drugs -> ChEMBL pct', '20-40%'
UNION ALL SELECT 'DGIdb genes -> ChEMBL pct', '0% (not implemented)'
UNION ALL SELECT 'Compounds in all 3 sources', '100-500'
UNION ALL SELECT 'Unified view sources', 'All 3 present'
UNION ALL SELECT 'import_metadata rows', '2 (TTD, DGIdb)';

