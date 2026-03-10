-- Check table counts
SELECT 'molecule_dictionary' AS table_name, COUNT(*) AS row_count FROM molecule_dictionary
UNION ALL SELECT 'target_dictionary', COUNT(*) FROM target_dictionary
UNION ALL SELECT 'activities', COUNT(*) FROM activities
UNION ALL SELECT 'dgidb_drugs', COUNT(*) FROM dgidb_drugs
UNION ALL SELECT 'dgidb_genes', COUNT(*) FROM dgidb_genes
UNION ALL SELECT 'dgidb_interactions', COUNT(*) FROM dgidb_interactions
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
    'TTD drugs with molregno',
    ROUND(100.0 * SUM(CASE WHEN molregno IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 2)
FROM ttd_drugs
UNION ALL
SELECT
    'TTD targets with tid',
    ROUND(100.0 * SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 2)
FROM ttd_targets
UNION ALL
SELECT
    'DGIdb genes with tid',
    ROUND(100.0 * SUM(CASE WHEN tid IS NOT NULL THEN 1 ELSE 0 END) / COUNT(*), 2)
FROM dgidb_genes;

-- Test known compounds
SELECT chembl_id, pref_name,
    (SELECT COUNT(*) FROM unified_drug_targets WHERE chembl_id = md.chembl_id) AS total_interactions
FROM molecule_dictionary md
WHERE chembl_id IN ('CHEMBL25', 'CHEMBL428', 'CHEMBL1201631')  -- aspirin, metformin, rapamycin
ORDER BY chembl_id;

-- Check import metadata
SELECT * FROM import_metadata;
