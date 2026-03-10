-- ============================================================================
-- Drug Discovery Integrated Database Schema
-- ChEMBL 36 + DGIdb 5.0 + TTD 2024
-- ============================================================================
-- Database: chembl_extended.db (SQLite)
-- 85 tables, 4 views
-- Central hub: molecule_dictionary (molregno) for compounds
--              target_dictionary (tid) for targets
-- ============================================================================


-- ============================================================================
-- SECTION 1: ChEMBL CORE — Compounds
-- ============================================================================

CREATE TABLE molecule_dictionary (
    molregno            BIGINT PRIMARY KEY,
    pref_name           VARCHAR(255),
    chembl_id           VARCHAR(20) NOT NULL UNIQUE,
    max_phase           NUMERIC(2,1),
    therapeutic_flag    SMALLINT NOT NULL,
    dosed_ingredient    SMALLINT NOT NULL,
    structure_type      VARCHAR(10) NOT NULL,       -- NONE, MOL, SEQ, BOTH
    molecule_type       VARCHAR(30),
    first_approval      INTEGER,
    oral                SMALLINT NOT NULL,
    parenteral          SMALLINT NOT NULL,
    topical             SMALLINT NOT NULL,
    black_box_warning   SMALLINT NOT NULL,
    natural_product     SMALLINT NOT NULL,
    first_in_class      SMALLINT NOT NULL,
    chirality           SMALLINT NOT NULL,
    prodrug             SMALLINT NOT NULL,
    inorganic_flag      SMALLINT NOT NULL,
    usan_year           INTEGER,
    availability_type   SMALLINT,
    usan_stem           VARCHAR(50),
    polymer_flag        SMALLINT,
    usan_substem        VARCHAR(50),
    usan_stem_definition VARCHAR(1000),
    withdrawn_flag      SMALLINT NOT NULL,
    chemical_probe      SMALLINT NOT NULL,
    orphan              SMALLINT NOT NULL,
    veterinary          SMALLINT,
    FOREIGN KEY (chembl_id) REFERENCES chembl_id_lookup(chembl_id)
);

CREATE TABLE compound_structures (
    molregno            BIGINT PRIMARY KEY,
    molfile             TEXT,
    standard_inchi      VARCHAR(4000) UNIQUE,
    standard_inchi_key  VARCHAR(27) NOT NULL UNIQUE,
    canonical_smiles    VARCHAR(4000),
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno)
);

CREATE TABLE compound_properties (
    molregno            BIGINT PRIMARY KEY,
    mw_freebase         NUMERIC(9,2),
    alogp               NUMERIC(9,2),
    hba                 INTEGER,
    hbd                 INTEGER,
    psa                 NUMERIC(9,2),
    rtb                 INTEGER,
    ro3_pass            VARCHAR(3),
    num_ro5_violations  SMALLINT,
    full_mwt            NUMERIC(9,2),
    aromatic_rings      INTEGER,
    heavy_atoms         INTEGER,
    qed_weighted        NUMERIC(3,2),
    full_molformula     VARCHAR(100),
    np_likeness_score   NUMERIC(3,2),
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno)
);

CREATE TABLE compound_records (
    record_id           BIGINT PRIMARY KEY,
    molregno            BIGINT,
    doc_id              BIGINT NOT NULL,
    compound_key        VARCHAR(250),
    compound_name       VARCHAR(4000),
    src_id              INTEGER NOT NULL,
    src_compound_id     VARCHAR(150),
    cidx                VARCHAR(200) NOT NULL,
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno),
    FOREIGN KEY (doc_id)  REFERENCES docs(doc_id),
    FOREIGN KEY (src_id)  REFERENCES source(src_id)
);

CREATE TABLE molecule_synonyms (
    molregno            BIGINT NOT NULL,
    syn_type            VARCHAR(50) NOT NULL,
    molsyn_id           BIGINT PRIMARY KEY,
    synonyms            VARCHAR(250),
    UNIQUE (molregno, syn_type, synonyms),
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno)
);

CREATE TABLE molecule_hierarchy (
    molregno            BIGINT PRIMARY KEY,
    parent_molregno     BIGINT,
    active_molregno     BIGINT,
    FOREIGN KEY (molregno)        REFERENCES molecule_dictionary(molregno),
    FOREIGN KEY (parent_molregno) REFERENCES molecule_dictionary(molregno),
    FOREIGN KEY (active_molregno) REFERENCES molecule_dictionary(molregno)
);


-- ============================================================================
-- SECTION 2: ChEMBL CORE — Targets
-- ============================================================================

CREATE TABLE target_dictionary (
    tid                 BIGINT PRIMARY KEY,
    target_type         VARCHAR(30),
    pref_name           VARCHAR(200) NOT NULL,
    tax_id              BIGINT,
    organism            VARCHAR(150),
    chembl_id           VARCHAR(20) NOT NULL UNIQUE,
    species_group_flag  SMALLINT NOT NULL,
    FOREIGN KEY (chembl_id)    REFERENCES chembl_id_lookup(chembl_id),
    FOREIGN KEY (target_type)  REFERENCES target_type(target_type)
);

CREATE TABLE target_components (
    tid                 BIGINT NOT NULL,
    component_id        BIGINT NOT NULL,
    targcomp_id         BIGINT PRIMARY KEY,
    homologue           SMALLINT NOT NULL,
    UNIQUE (tid, component_id),
    FOREIGN KEY (tid)          REFERENCES target_dictionary(tid),
    FOREIGN KEY (component_id) REFERENCES component_sequences(component_id)
);

CREATE TABLE component_sequences (
    component_id        BIGINT PRIMARY KEY,
    component_type      VARCHAR(50),            -- PROTEIN, DNA, RNA
    accession           VARCHAR(25) UNIQUE,     -- UniProt accession
    sequence            TEXT,
    sequence_md5sum     VARCHAR(32),
    description         VARCHAR(200),
    tax_id              BIGINT,
    organism            VARCHAR(150),
    db_source           VARCHAR(25),            -- SWISS-PROT, TREMBL, Manual
    db_version          VARCHAR(10)
);

CREATE TABLE binding_sites (
    site_id             BIGINT PRIMARY KEY,
    site_name           VARCHAR(200),
    tid                 BIGINT,
    FOREIGN KEY (tid) REFERENCES target_dictionary(tid)
);

CREATE TABLE site_components (
    sitecomp_id         BIGINT PRIMARY KEY,
    site_id             BIGINT NOT NULL,
    component_id        BIGINT,
    domain_id           BIGINT,
    site_residues       VARCHAR(2000),
    UNIQUE (site_id, component_id, domain_id),
    FOREIGN KEY (site_id)      REFERENCES binding_sites(site_id),
    FOREIGN KEY (component_id) REFERENCES component_sequences(component_id),
    FOREIGN KEY (domain_id)    REFERENCES domains(domain_id)
);


-- ============================================================================
-- SECTION 3: ChEMBL CORE — Assays & Activities
-- ============================================================================

CREATE TABLE assays (
    assay_id            BIGINT PRIMARY KEY,
    doc_id              BIGINT NOT NULL,
    description         VARCHAR(4000),
    assay_type          VARCHAR(1),
    assay_test_type     VARCHAR(20),            -- In vivo, In vitro, Ex vivo
    assay_category      VARCHAR(50),
    assay_organism      VARCHAR(250),
    assay_tax_id        BIGINT,
    tid                 BIGINT,
    relationship_type   VARCHAR(1),
    confidence_score    SMALLINT,
    curated_by          VARCHAR(32),
    src_id              INTEGER NOT NULL,
    chembl_id           VARCHAR(20) NOT NULL UNIQUE,
    cell_id             BIGINT,
    bao_format          VARCHAR(11),
    tissue_id           BIGINT,
    variant_id          BIGINT,
    FOREIGN KEY (tid)      REFERENCES target_dictionary(tid),
    FOREIGN KEY (doc_id)   REFERENCES docs(doc_id),
    FOREIGN KEY (src_id)   REFERENCES source(src_id)
);

CREATE TABLE activities (
    activity_id         BIGINT PRIMARY KEY,
    assay_id            BIGINT NOT NULL,
    doc_id              BIGINT,
    record_id           BIGINT NOT NULL,
    molregno            BIGINT,
    standard_relation   VARCHAR(50),
    standard_value      NUMERIC,
    standard_units      VARCHAR(100),
    standard_flag       SMALLINT,
    standard_type       VARCHAR(250),
    activity_comment    VARCHAR(4000),
    pchembl_value       NUMERIC(4,2),
    action_type         VARCHAR(50),
    FOREIGN KEY (assay_id)  REFERENCES assays(assay_id),
    FOREIGN KEY (doc_id)    REFERENCES docs(doc_id),
    FOREIGN KEY (molregno)  REFERENCES molecule_dictionary(molregno),
    FOREIGN KEY (record_id) REFERENCES compound_records(record_id)
);

CREATE TABLE docs (
    doc_id              BIGINT PRIMARY KEY,
    journal             VARCHAR(50),
    year                INTEGER,
    pubmed_id           BIGINT,
    doi                 VARCHAR(100),
    chembl_id           VARCHAR(20) NOT NULL UNIQUE,
    title               VARCHAR(500),
    doc_type            VARCHAR(50) NOT NULL,   -- PUBLICATION, BOOK, DATASET, PATENT
    authors             VARCHAR(4000),
    abstract            TEXT,
    patent_id           VARCHAR(20),
    src_id              INTEGER NOT NULL,
    FOREIGN KEY (chembl_id) REFERENCES chembl_id_lookup(chembl_id),
    FOREIGN KEY (src_id)    REFERENCES source(src_id)
);

CREATE TABLE source (
    src_id              INTEGER PRIMARY KEY,
    src_description     VARCHAR(500),
    src_short_name      VARCHAR(20),
    src_url             VARCHAR(200)
);


-- ============================================================================
-- SECTION 4: ChEMBL — Drug Mechanisms & Indications
-- ============================================================================

CREATE TABLE drug_mechanism (
    mec_id              BIGINT PRIMARY KEY,
    record_id           BIGINT NOT NULL,
    molregno            BIGINT,
    mechanism_of_action VARCHAR(250),
    tid                 BIGINT,
    site_id             BIGINT,
    action_type         VARCHAR(50),
    direct_interaction  SMALLINT,
    molecular_mechanism SMALLINT,
    disease_efficacy    SMALLINT,
    variant_id          BIGINT,
    FOREIGN KEY (molregno)  REFERENCES molecule_dictionary(molregno),
    FOREIGN KEY (tid)       REFERENCES target_dictionary(tid),
    FOREIGN KEY (site_id)   REFERENCES binding_sites(site_id),
    FOREIGN KEY (record_id) REFERENCES compound_records(record_id)
);

CREATE TABLE drug_indication (
    drugind_id          BIGINT PRIMARY KEY,
    record_id           BIGINT NOT NULL,
    molregno            BIGINT,
    max_phase_for_ind   NUMERIC(2,1),
    mesh_id             VARCHAR(20) NOT NULL,
    mesh_heading        VARCHAR(200) NOT NULL,
    efo_id              VARCHAR(20),
    efo_term            VARCHAR(200),
    UNIQUE (record_id, mesh_id, efo_id),
    FOREIGN KEY (molregno)  REFERENCES molecule_dictionary(molregno),
    FOREIGN KEY (record_id) REFERENCES compound_records(record_id)
);

CREATE TABLE drug_warning (
    warning_id          BIGINT PRIMARY KEY,
    record_id           BIGINT,
    molregno            BIGINT,
    warning_type        VARCHAR(20),
    warning_class       VARCHAR(100),
    warning_description VARCHAR(4000),
    warning_country     VARCHAR(1000),
    warning_year        INTEGER,
    efo_term            VARCHAR(200),
    efo_id              VARCHAR(20),
    FOREIGN KEY (record_id) REFERENCES compound_records(record_id)
);


-- ============================================================================
-- SECTION 5: ChEMBL — Products & Classification
-- ============================================================================

CREATE TABLE products (
    product_id          VARCHAR(30) PRIMARY KEY,
    dosage_form         VARCHAR(200),
    route               VARCHAR(200),
    trade_name          VARCHAR(200),
    approval_date       DATETIME,
    ad_type             VARCHAR(5),             -- OTC, RX, DISCN
    applicant_full_name VARCHAR(200),
    nda_type            VARCHAR(10)
);

CREATE TABLE formulations (
    formulation_id      BIGINT PRIMARY KEY,
    product_id          VARCHAR(30) NOT NULL,
    ingredient          VARCHAR(200),
    strength            VARCHAR(300),
    record_id           BIGINT NOT NULL,
    molregno            BIGINT,
    UNIQUE (product_id, record_id),
    FOREIGN KEY (product_id) REFERENCES products(product_id),
    FOREIGN KEY (molregno)   REFERENCES molecule_dictionary(molregno),
    FOREIGN KEY (record_id)  REFERENCES compound_records(record_id)
);

CREATE TABLE atc_classification (
    level5              VARCHAR(10) PRIMARY KEY,
    who_name            VARCHAR(2000),
    level1              VARCHAR(10),
    level2              VARCHAR(10),
    level3              VARCHAR(10),
    level4              VARCHAR(10),
    level1_description  VARCHAR(2000),
    level2_description  VARCHAR(2000),
    level3_description  VARCHAR(2000),
    level4_description  VARCHAR(2000)
);

CREATE TABLE molecule_atc_classification (
    mol_atc_id          BIGINT PRIMARY KEY,
    level5              VARCHAR(10) NOT NULL,
    molregno            BIGINT NOT NULL,
    FOREIGN KEY (level5)   REFERENCES atc_classification(level5),
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno)
);

CREATE TABLE chembl_id_lookup (
    chembl_id           VARCHAR(20) PRIMARY KEY,
    entity_type         VARCHAR(50) NOT NULL,
    entity_id           BIGINT NOT NULL,
    status              VARCHAR(10) NOT NULL,   -- ACTIVE, INACTIVE, OBS
    last_active         INTEGER,
    UNIQUE (entity_type, entity_id)
);


-- ============================================================================
-- SECTION 6: DGIdb 5.0 — Drug-Gene Interactions
-- ============================================================================

CREATE TABLE dgidb_drugs (
    dgidb_drug_id       TEXT PRIMARY KEY,
    drug_name           TEXT,
    chembl_id           TEXT,                   -- always NULL (DGIdb lacks ChEMBL IDs)
    concept_id          TEXT,
    molregno            INTEGER,                -- linked via cross_dataset_drug_map
    approval_status     TEXT,
    import_version      TEXT,
    import_date         DATE,
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno)
);

CREATE TABLE dgidb_drug_aliases (
    dgidb_drug_id       TEXT,
    alias               TEXT,
    PRIMARY KEY (dgidb_drug_id, alias),
    FOREIGN KEY (dgidb_drug_id) REFERENCES dgidb_drugs(dgidb_drug_id)
);

CREATE TABLE dgidb_genes (
    dgidb_gene_id       TEXT PRIMARY KEY,
    gene_symbol         TEXT,
    entrez_id           INTEGER,
    ensembl_id          TEXT,
    gene_name           TEXT,
    tid                 INTEGER,                -- linked via UniProt -> tid
    import_version      TEXT,
    import_date         DATE,
    FOREIGN KEY (tid) REFERENCES target_dictionary(tid)
);

CREATE TABLE dgidb_gene_categories (
    dgidb_gene_id       TEXT,
    category            TEXT,
    source              TEXT,
    PRIMARY KEY (dgidb_gene_id, category),
    FOREIGN KEY (dgidb_gene_id) REFERENCES dgidb_genes(dgidb_gene_id)
);

CREATE TABLE dgidb_interactions (
    interaction_id      INTEGER PRIMARY KEY AUTOINCREMENT,
    dgidb_gene_id       TEXT,
    dgidb_drug_id       TEXT,
    interaction_score   REAL,
    source_count        INTEGER,
    import_version      TEXT,
    import_date         DATE,
    FOREIGN KEY (dgidb_gene_id) REFERENCES dgidb_genes(dgidb_gene_id),
    FOREIGN KEY (dgidb_drug_id) REFERENCES dgidb_drugs(dgidb_drug_id)
);

CREATE TABLE dgidb_interaction_types (
    interaction_id      INTEGER,
    interaction_type    TEXT,
    directionality      TEXT,
    PRIMARY KEY (interaction_id, interaction_type),
    FOREIGN KEY (interaction_id) REFERENCES dgidb_interactions(interaction_id)
);

CREATE TABLE dgidb_interaction_sources (
    interaction_id      INTEGER,
    source_db           TEXT,
    source_trust_level  TEXT,
    pmid                TEXT,
    PRIMARY KEY (interaction_id, source_db),
    FOREIGN KEY (interaction_id) REFERENCES dgidb_interactions(interaction_id)
);


-- ============================================================================
-- SECTION 7: TTD 2024 — Therapeutic Target Database
-- ============================================================================

CREATE TABLE ttd_drugs (
    ttd_drug_id         TEXT PRIMARY KEY,
    drug_name           TEXT,
    cas_number          TEXT,
    pubchem_cid         INTEGER,
    molregno            INTEGER,                -- linked via InChIKey/ChEBI
    highest_clinical_status TEXT,
    therapeutic_class   TEXT,
    company             TEXT,
    import_version      TEXT,
    import_date         DATE,
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno)
);

CREATE TABLE ttd_targets (
    ttd_target_id       TEXT PRIMARY KEY,
    target_name         TEXT,
    target_type         TEXT,
    biochemical_class   TEXT,
    uniprot_id          TEXT,
    tid                 INTEGER,                -- linked via UniProt -> tid
    druggability_score  REAL,
    import_version      TEXT,
    import_date         DATE,
    FOREIGN KEY (tid) REFERENCES target_dictionary(tid)
);

CREATE TABLE ttd_drug_target_mapping (
    ttd_drug_id         TEXT,
    ttd_target_id       TEXT,
    mechanism_of_action TEXT,
    activity_type       TEXT,
    activity_value      TEXT,
    PRIMARY KEY (ttd_drug_id, ttd_target_id),
    FOREIGN KEY (ttd_drug_id)    REFERENCES ttd_drugs(ttd_drug_id),
    FOREIGN KEY (ttd_target_id)  REFERENCES ttd_targets(ttd_target_id)
);

CREATE TABLE ttd_diseases (
    ttd_target_id       TEXT,
    icd11_code          TEXT,
    disease_name        TEXT,
    therapeutic_area    TEXT,
    FOREIGN KEY (ttd_target_id) REFERENCES ttd_targets(ttd_target_id)
);


-- ============================================================================
-- SECTION 8: Cross-Database Integration & Mapping
-- ============================================================================

CREATE TABLE compound_xrefs (
    molregno            INTEGER,
    source_db           TEXT,
    source_id           TEXT,
    confidence          TEXT,                   -- 'inchikey' or 'chebi' for TTD
    PRIMARY KEY (molregno, source_db, source_id),
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno)
);

CREATE TABLE compound_pubchem_xref (
    molregno            INTEGER,
    pubchem_cid         INTEGER NOT NULL,
    source              TEXT NOT NULL,
    confidence          TEXT NOT NULL,
    PRIMARY KEY (molregno, pubchem_cid),
    FOREIGN KEY (molregno) REFERENCES molecule_dictionary(molregno)
);

CREATE TABLE cross_dataset_drug_map (
    map_id              INTEGER PRIMARY KEY AUTOINCREMENT,
    source_db           TEXT NOT NULL,           -- 'dgidb' or 'ttd'
    source_drug_id      TEXT NOT NULL,
    molregno            INTEGER NOT NULL,
    match_method        TEXT NOT NULL,           -- e.g. 'inchikey', 'chebi', 'name'
    pubchem_cid_source  INTEGER,
    pubchem_cid_chembl  INTEGER,
    pubchem_verdict     TEXT,
    tanimoto            REAL,
    tanimoto_fp_type    TEXT,
    tanimoto_verdict    TEXT,                    -- confirmed, similar_warn, false_positive
    UNIQUE (source_db, source_drug_id)
);

CREATE TABLE import_metadata (
    source_db           TEXT PRIMARY KEY,        -- 'chembl', 'dgidb', 'ttd'
    version             TEXT,
    import_date         DATE,
    record_count        INTEGER,
    notes               TEXT
);


-- ============================================================================
-- SECTION 9: Views
-- ============================================================================

-- Unified view across all three data sources (ChEMBL + DGIdb + TTD)
CREATE VIEW unified_drug_targets AS
    -- ChEMBL activities
    SELECT md.chembl_id, md.pref_name AS drug_name, cs.canonical_smiles,
           td.pref_name AS target_name, cseq.accession AS uniprot,
           'ChEMBL' AS source, a.standard_type AS activity_type,
           a.standard_value AS activity_value, a.standard_units AS activity_unit,
           NULL AS interaction_score, a.pchembl_value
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
    SELECT md.chembl_id, dd.drug_name, cs.canonical_smiles,
           dg.gene_symbol AS target_name, NULL AS uniprot,
           'DGIdb' AS source, dit.interaction_type AS activity_type,
           NULL, NULL, di.interaction_score, NULL
    FROM dgidb_drugs dd
    LEFT JOIN molecule_dictionary md ON dd.molregno = md.molregno
    LEFT JOIN compound_structures cs ON md.molregno = cs.molregno
    JOIN dgidb_interactions di ON dd.dgidb_drug_id = di.dgidb_drug_id
    JOIN dgidb_genes dg ON di.dgidb_gene_id = dg.dgidb_gene_id
    LEFT JOIN dgidb_interaction_types dit ON di.interaction_id = dit.interaction_id
  UNION ALL
    -- TTD drug-target mappings
    SELECT md.chembl_id, tdr.drug_name, cs.canonical_smiles,
           tt.target_name, tt.uniprot_id AS uniprot,
           'TTD' AS source, dtm.mechanism_of_action AS activity_type,
           dtm.activity_value, NULL, NULL, NULL
    FROM ttd_drugs tdr
    LEFT JOIN molecule_dictionary md ON tdr.molregno = md.molregno
    LEFT JOIN compound_structures cs ON md.molregno = cs.molregno
    JOIN ttd_drug_target_mapping dtm ON tdr.ttd_drug_id = dtm.ttd_drug_id
    JOIN ttd_targets tt ON dtm.ttd_target_id = tt.ttd_target_id;

-- Compound summary with cross-source activity counts
CREATE VIEW compound_summary AS
    SELECT md.molregno, md.chembl_id, md.pref_name,
           cs.canonical_smiles, cs.standard_inchi_key,
           cp.full_mwt AS molecular_weight, cp.alogp, cp.hba, cp.hbd, cp.psa,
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

-- Druggable targets from DGIdb with category annotations
CREATE VIEW druggable_targets AS
    SELECT DISTINCT dg.gene_symbol, dg.entrez_id,
           td.pref_name AS chembl_target_name, td.tid,
           GROUP_CONCAT(DISTINCT dgc.category) AS druggability_categories,
           COUNT(DISTINCT di.interaction_id) AS interaction_count
    FROM dgidb_genes dg
    LEFT JOIN target_dictionary td ON dg.tid = td.tid
    LEFT JOIN dgidb_gene_categories dgc ON dg.dgidb_gene_id = dgc.dgidb_gene_id
    LEFT JOIN dgidb_interactions di ON dg.dgidb_gene_id = di.dgidb_gene_id
    GROUP BY dg.gene_symbol, dg.entrez_id, td.pref_name, td.tid;

-- Target-disease associations via TTD
CREATE VIEW target_disease_associations AS
    SELECT td.tid, td.chembl_id AS target_chembl_id, td.pref_name AS target_name,
           cseq.accession AS uniprot, ttd.disease_name, ttd.icd11_code,
           ttd.therapeutic_area, tt.target_type AS ttd_target_status
    FROM target_dictionary td
    JOIN target_components tc ON td.tid = tc.tid
    JOIN component_sequences cseq ON tc.component_id = cseq.component_id
    JOIN ttd_targets tt ON tt.tid = td.tid
    JOIN ttd_diseases ttd ON tt.ttd_target_id = ttd.ttd_target_id;
