-- ============================================
-- TTD INTEGRATION TABLES
-- ============================================

CREATE TABLE IF NOT EXISTS ttd_targets (
    ttd_target_id TEXT PRIMARY KEY,
    target_name TEXT,
    target_type TEXT,
    biochemical_class TEXT,
    uniprot_id TEXT,
    tid INTEGER REFERENCES target_dictionary(tid),
    druggability_score REAL,
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_ttd_tid ON ttd_targets(tid);
CREATE INDEX IF NOT EXISTS idx_ttd_uniprot ON ttd_targets(uniprot_id);

CREATE TABLE IF NOT EXISTS ttd_drugs (
    ttd_drug_id TEXT PRIMARY KEY,
    drug_name TEXT,
    cas_number TEXT,
    pubchem_cid INTEGER,
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    highest_clinical_status TEXT,
    therapeutic_class TEXT,
    company TEXT,
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_ttd_drugs_molregno ON ttd_drugs(molregno);
CREATE INDEX IF NOT EXISTS idx_ttd_drugs_pubchem ON ttd_drugs(pubchem_cid);

CREATE TABLE IF NOT EXISTS ttd_drug_target_mapping (
    ttd_drug_id TEXT REFERENCES ttd_drugs(ttd_drug_id),
    ttd_target_id TEXT REFERENCES ttd_targets(ttd_target_id),
    mechanism_of_action TEXT,
    activity_type TEXT,
    activity_value TEXT,
    PRIMARY KEY (ttd_drug_id, ttd_target_id)
);

CREATE TABLE IF NOT EXISTS ttd_diseases (
    ttd_target_id TEXT REFERENCES ttd_targets(ttd_target_id),
    icd11_code TEXT,
    disease_name TEXT,
    therapeutic_area TEXT
);
CREATE INDEX IF NOT EXISTS idx_ttd_diseases_target ON ttd_diseases(ttd_target_id);

-- ============================================
-- DGIdb INTEGRATION TABLES
-- ============================================

CREATE TABLE IF NOT EXISTS dgidb_genes (
    dgidb_gene_id TEXT PRIMARY KEY,
    gene_symbol TEXT,
    entrez_id INTEGER,
    ensembl_id TEXT,
    gene_name TEXT,
    tid INTEGER REFERENCES target_dictionary(tid),
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_dgidb_genes_tid ON dgidb_genes(tid);
CREATE INDEX IF NOT EXISTS idx_dgidb_genes_entrez ON dgidb_genes(entrez_id);
CREATE INDEX IF NOT EXISTS idx_dgidb_genes_symbol ON dgidb_genes(gene_symbol);

CREATE TABLE IF NOT EXISTS dgidb_gene_categories (
    dgidb_gene_id TEXT REFERENCES dgidb_genes(dgidb_gene_id),
    category TEXT,
    source TEXT,
    PRIMARY KEY (dgidb_gene_id, category)
);

CREATE TABLE IF NOT EXISTS dgidb_drugs (
    dgidb_drug_id TEXT PRIMARY KEY,
    drug_name TEXT,
    chembl_id TEXT,
    concept_id TEXT,
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    approval_status TEXT,
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_dgidb_drugs_molregno ON dgidb_drugs(molregno);
CREATE INDEX IF NOT EXISTS idx_dgidb_drugs_chembl ON dgidb_drugs(chembl_id);

CREATE TABLE IF NOT EXISTS dgidb_drug_aliases (
    dgidb_drug_id TEXT REFERENCES dgidb_drugs(dgidb_drug_id),
    alias TEXT,
    PRIMARY KEY (dgidb_drug_id, alias)
);

CREATE TABLE IF NOT EXISTS dgidb_interactions (
    interaction_id INTEGER PRIMARY KEY AUTOINCREMENT,
    dgidb_gene_id TEXT REFERENCES dgidb_genes(dgidb_gene_id),
    dgidb_drug_id TEXT REFERENCES dgidb_drugs(dgidb_drug_id),
    interaction_score REAL,
    source_count INTEGER,
    import_version TEXT,
    import_date DATE
);
CREATE INDEX IF NOT EXISTS idx_dgidb_interactions_gene ON dgidb_interactions(dgidb_gene_id);
CREATE INDEX IF NOT EXISTS idx_dgidb_interactions_drug ON dgidb_interactions(dgidb_drug_id);

CREATE TABLE IF NOT EXISTS dgidb_interaction_types (
    interaction_id INTEGER REFERENCES dgidb_interactions(interaction_id),
    interaction_type TEXT,
    directionality TEXT,
    PRIMARY KEY (interaction_id, interaction_type)
);

CREATE TABLE IF NOT EXISTS dgidb_interaction_sources (
    interaction_id INTEGER REFERENCES dgidb_interactions(interaction_id),
    source_db TEXT,
    source_trust_level TEXT,
    pmid TEXT,
    PRIMARY KEY (interaction_id, source_db)
);

-- ============================================
-- CROSS-REFERENCE TABLES
-- ============================================

CREATE TABLE IF NOT EXISTS compound_xrefs (
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    source_db TEXT,
    source_id TEXT,
    confidence TEXT,
    PRIMARY KEY (molregno, source_db, source_id)
);
CREATE INDEX IF NOT EXISTS idx_xrefs_source ON compound_xrefs(source_db, source_id);

CREATE TABLE IF NOT EXISTS target_xrefs (
    tid INTEGER REFERENCES target_dictionary(tid),
    source_db TEXT,
    source_id TEXT,
    PRIMARY KEY (tid, source_db, source_id)
);
CREATE INDEX IF NOT EXISTS idx_target_xrefs_source ON target_xrefs(source_db, source_id);

-- ============================================
-- AGING-SPECIFIC TABLES (OPTIONAL)
-- ============================================

CREATE TABLE IF NOT EXISTS aging_pathways (
    pathway_id INTEGER PRIMARY KEY,
    pathway_name TEXT,
    pathway_source TEXT,
    external_id TEXT
);

CREATE TABLE IF NOT EXISTS target_aging_annotation (
    tid INTEGER REFERENCES target_dictionary(tid),
    pathway_id INTEGER REFERENCES aging_pathways(pathway_id),
    annotation_source TEXT,
    evidence_type TEXT,
    PRIMARY KEY (tid, pathway_id)
);

CREATE TABLE IF NOT EXISTS compound_aging_annotation (
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    aging_relevance_score REAL,
    senolytic INTEGER,
    geroprotector INTEGER,
    annotation_source TEXT,
    PRIMARY KEY (molregno)
);

-- ============================================
-- PUBCHEM CROSS-REFERENCE TABLE
-- Maps ChEMBL molregno <-> PubChem CID
-- Sources: UniChem bulk download, TTD P1-03, PubChem API
-- ============================================

CREATE TABLE IF NOT EXISTS compound_pubchem_xref (
    molregno INTEGER REFERENCES molecule_dictionary(molregno),
    pubchem_cid INTEGER NOT NULL,
    source TEXT NOT NULL,       -- 'unichem', 'ttd_p103', 'pubchem_api_inchikey', 'pubchem_api_name'
    confidence TEXT NOT NULL,   -- 'exact'=UniChem/InChIKey, 'name'=name-based API lookup
    PRIMARY KEY (molregno, pubchem_cid)
);
CREATE INDEX IF NOT EXISTS idx_pubchem_xref_cid ON compound_pubchem_xref(pubchem_cid);
CREATE INDEX IF NOT EXISTS idx_pubchem_xref_molregno ON compound_pubchem_xref(molregno);

-- ============================================
-- CROSS-DATASET DRUG MAPPING TABLE
-- Consolidates all TTD and DGIdb -> ChEMBL mappings with
-- PubChem CID agreement and Tanimoto similarity scores
-- ============================================

CREATE TABLE IF NOT EXISTS cross_dataset_drug_map (
    map_id INTEGER PRIMARY KEY AUTOINCREMENT,
    source_db TEXT NOT NULL,            -- 'DGIdb' or 'TTD'
    source_drug_id TEXT NOT NULL,       -- dgidb_drug_id or ttd_drug_id
    molregno INTEGER NOT NULL,          -- ChEMBL anchor
    match_method TEXT NOT NULL,         -- 'inchikey','chebi','pubchem_inchikey',
                                        -- 'chembl_id_claim','chembl_id_name',
                                        -- 'drug_name_exact','claim_name_exact',
                                        -- 'drug_name_normalized','claim_name_normalized',
                                        -- 'pubchem_cid'
    pubchem_cid_source INTEGER,         -- PubChem CID from the source DB (TTD P1-03 or API lookup)
    pubchem_cid_chembl INTEGER,         -- PubChem CID for the matched ChEMBL compound
    pubchem_verdict TEXT,               -- 'confirmed','mismatch','unverified'
    tanimoto REAL,                      -- Morgan ECFP4 Tanimoto (NULL if not computed)
    tanimoto_fp_type TEXT,              -- 'morgan_r2_2048' (fingerprint used)
    tanimoto_verdict TEXT,              -- 'confirmed','similar_warn','false_positive','not_computed'
    UNIQUE (source_db, source_drug_id)
);
CREATE INDEX IF NOT EXISTS idx_cdmap_molregno ON cross_dataset_drug_map(molregno);
CREATE INDEX IF NOT EXISTS idx_cdmap_source ON cross_dataset_drug_map(source_db, source_drug_id);
CREATE INDEX IF NOT EXISTS idx_cdmap_verdict ON cross_dataset_drug_map(tanimoto_verdict);
CREATE INDEX IF NOT EXISTS idx_cdmap_pubchem_verdict ON cross_dataset_drug_map(pubchem_verdict);

-- ============================================
-- CROSS-DATASET TARGET MAPPING TABLE
-- Validates DGIdb/TTD → ChEMBL target mappings via protein sequence
-- similarity and recovers unmapped targets via sequence search
-- ============================================

CREATE TABLE IF NOT EXISTS cross_dataset_target_map (
    map_id INTEGER PRIMARY KEY AUTOINCREMENT,
    source_db TEXT NOT NULL,              -- 'DGIdb' or 'TTD'
    source_target_id TEXT NOT NULL,       -- dgidb_gene_id or ttd_target_id
    tid INTEGER NOT NULL,                 -- ChEMBL target
    match_method TEXT NOT NULL,           -- 'gene_symbol', 'uniprot_accession', 'sequence_similarity'
    source_accession TEXT,                -- UniProt accession from source
    chembl_accession TEXT,                -- UniProt accession in ChEMBL
    sequence_identity REAL,              -- fraction identity from alignment (0.0-1.0)
    alignment_score REAL,                -- raw alignment score
    sequence_verdict TEXT,               -- 'confirmed', 'homolog_warn', 'mismatch', 'no_sequence'
    UNIQUE (source_db, source_target_id)
);
CREATE INDEX IF NOT EXISTS idx_ctmap_tid ON cross_dataset_target_map(tid);
CREATE INDEX IF NOT EXISTS idx_ctmap_source ON cross_dataset_target_map(source_db, source_target_id);
CREATE INDEX IF NOT EXISTS idx_ctmap_verdict ON cross_dataset_target_map(sequence_verdict);

-- ============================================
-- VERSION TRACKING TABLE
-- ============================================

CREATE TABLE IF NOT EXISTS import_metadata (
    source_db TEXT PRIMARY KEY,
    version TEXT,
    import_date DATE,
    record_count INTEGER,
    notes TEXT
);
