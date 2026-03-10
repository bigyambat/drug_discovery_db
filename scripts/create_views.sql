-- ============================================
-- UNIFIED DRUG-TARGET VIEW
-- ============================================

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
-- MAPPING VALIDATION VIEW
-- Shows cross-dataset drug mappings with PubChem CID agreement
-- and Tanimoto similarity verdicts for false-positive detection.
-- Run build_pubchem_xref.py then compute_tanimoto.py to populate.
-- ============================================

CREATE VIEW IF NOT EXISTS mapping_validation AS
SELECT
    m.map_id,
    m.source_db,
    m.source_drug_id,
    md.chembl_id,
    md.pref_name AS chembl_name,
    m.match_method,
    m.pubchem_cid_source,
    m.pubchem_cid_chembl,
    m.pubchem_verdict,
    m.tanimoto,
    m.tanimoto_fp_type,
    m.tanimoto_verdict,
    -- Convenience: overall confidence combining both signals
    CASE
        WHEN m.pubchem_verdict = 'confirmed' AND (m.tanimoto IS NULL OR m.tanimoto >= 0.85)
            THEN 'high'
        WHEN m.pubchem_verdict = 'confirmed' AND m.tanimoto >= 0.40
            THEN 'medium'
        WHEN m.tanimoto >= 0.85
            THEN 'high'
        WHEN m.tanimoto >= 0.40
            THEN 'medium'
        WHEN m.tanimoto_verdict = 'false_positive'
            THEN 'low'
        WHEN m.pubchem_verdict = 'mismatch'
            THEN 'low'
        ELSE 'unverified'
    END AS overall_confidence
FROM cross_dataset_drug_map m
JOIN molecule_dictionary md ON m.molregno = md.molregno;

-- ============================================
-- TARGET DISEASE ASSOCIATIONS VIEW
-- ============================================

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
JOIN ttd_targets tt ON tt.tid = td.tid
JOIN ttd_diseases ttd ON tt.ttd_target_id = ttd.ttd_target_id;
