#!/usr/bin/env python3
"""Generate a clean, readable schema diagram for the Drug Discovery DB.

Layout strategy (TB with horizontal spread):
- Row 1: molecule_dictionary (center-left) + target_dictionary (center-right)
- Row 2: Compound detail tables (left) + Target detail tables (right)
- Row 3: DGIdb (left) + Assays/Activities (center) + TTD (right)
- Row 4: Drugs & Products (center-left) + Cross-DB Integration (center-right)
"""

import subprocess, sys, os

# Color scheme
C_CORE   = "#2C3E50"
C_DRUG   = "#1A5276"
C_ASSAY  = "#1B4F72"
C_DGIDB  = "#1E8449"
C_TTD    = "#B7950B"
C_BRIDGE = "#6C3483"
C_PK     = "#E74C3C"
C_FK     = "#3498DB"
C_TYPE   = "#7F8C8D"


def table_html(name, cols, color):
    rows = []
    for cname, ctype, role in cols:
        if role == "pk":
            txt = f'<FONT COLOR="{C_PK}"><B>PK</B> {cname}</FONT>'
        elif role == "fk":
            txt = f'<FONT COLOR="{C_FK}">FK {cname}</FONT>'
        else:
            txt = cname
        rows.append(
            f'<TR><TD ALIGN="LEFT" PORT="{cname}">{txt}</TD>'
            f'<TD ALIGN="LEFT"><FONT COLOR="{C_TYPE}">{ctype}</FONT></TD></TR>'
        )
    body = "\n".join(rows)
    return (
        f'<<TABLE BORDER="0" CELLBORDER="1" CELLSPACING="0" CELLPADDING="3">\n'
        f'<TR><TD COLSPAN="2" BGCOLOR="{color}"><B><FONT COLOR="white" POINT-SIZE="10">{name}</FONT></B></TD></TR>\n'
        f'{body}\n'
        f'</TABLE>>'
    )


lines = []
a = lines.append

a('digraph schema {')
a('  graph [rankdir=TB fontname="Helvetica" fontsize=20 bgcolor=white')
a('         pad="0.6" nodesep="0.5" ranksep="0.8" splines=curved')
a('         label="Drug Discovery Integrated Database Schema\\nChEMBL 36  |  DGIdb 5.0  |  TTD 2024"')
a('         labelloc=t labeljust=c];')
a('  node  [shape=plain fontname="Helvetica" fontsize=9];')
a('  edge  [fontname="Helvetica" fontsize=8 color="#BDC3C7" arrowsize=0.6];')
a('')

# ────────────────────────────────────────────────────────────────────
# TABLE DEFINITIONS
# ────────────────────────────────────────────────────────────────────

tables = {
    # -- ChEMBL Core: Compounds --
    "molecule_dictionary": (C_CORE, [
        ("molregno", "BIGINT", "pk"), ("pref_name", "VARCHAR", ""),
        ("chembl_id", "VARCHAR(20)", ""), ("max_phase", "NUMERIC", ""),
        ("molecule_type", "VARCHAR", ""), ("first_approval", "INT", ""),
    ]),
    "compound_structures": (C_CORE, [
        ("molregno", "BIGINT", "pk"), ("standard_inchi_key", "VARCHAR(27)", ""),
        ("canonical_smiles", "VARCHAR", ""),
    ]),
    "compound_properties": (C_CORE, [
        ("molregno", "BIGINT", "pk"), ("full_mwt", "NUMERIC", ""),
        ("alogp", "NUMERIC", ""), ("hba", "INT", ""),
        ("hbd", "INT", ""), ("qed_weighted", "NUMERIC", ""),
    ]),
    "compound_records": (C_CORE, [
        ("record_id", "BIGINT", "pk"), ("molregno", "BIGINT", "fk"),
        ("doc_id", "BIGINT", "fk"), ("compound_name", "VARCHAR", ""),
    ]),
    "molecule_synonyms": (C_CORE, [
        ("molsyn_id", "BIGINT", "pk"), ("molregno", "BIGINT", "fk"),
        ("synonyms", "VARCHAR", ""),
    ]),
    "molecule_hierarchy": (C_CORE, [
        ("molregno", "BIGINT", "pk"), ("parent_molregno", "BIGINT", "fk"),
    ]),

    # -- ChEMBL Core: Targets --
    "target_dictionary": (C_CORE, [
        ("tid", "BIGINT", "pk"), ("target_type", "VARCHAR", ""),
        ("pref_name", "VARCHAR", ""), ("organism", "VARCHAR", ""),
        ("chembl_id", "VARCHAR(20)", ""),
    ]),
    "target_components": (C_CORE, [
        ("targcomp_id", "BIGINT", "pk"), ("tid", "BIGINT", "fk"),
        ("component_id", "BIGINT", "fk"),
    ]),
    "component_sequences": (C_CORE, [
        ("component_id", "BIGINT", "pk"), ("accession", "VARCHAR(25)", ""),
        ("component_type", "VARCHAR", ""), ("organism", "VARCHAR", ""),
    ]),
    "binding_sites": (C_CORE, [
        ("site_id", "BIGINT", "pk"), ("site_name", "VARCHAR", ""),
        ("tid", "BIGINT", "fk"),
    ]),

    # -- ChEMBL: Assays & Activities --
    "assays": (C_ASSAY, [
        ("assay_id", "BIGINT", "pk"), ("tid", "BIGINT", "fk"),
        ("doc_id", "BIGINT", "fk"), ("assay_type", "VARCHAR", ""),
    ]),
    "activities": (C_ASSAY, [
        ("activity_id", "BIGINT", "pk"), ("assay_id", "BIGINT", "fk"),
        ("molregno", "BIGINT", "fk"), ("record_id", "BIGINT", "fk"),
        ("standard_type", "VARCHAR", ""), ("standard_value", "NUMERIC", ""),
        ("pchembl_value", "NUMERIC", ""),
    ]),
    "docs": (C_ASSAY, [
        ("doc_id", "BIGINT", "pk"), ("journal", "VARCHAR", ""),
        ("year", "INT", ""), ("pubmed_id", "BIGINT", ""),
    ]),

    # -- ChEMBL: Drug Mechanisms --
    "drug_mechanism": (C_DRUG, [
        ("mec_id", "BIGINT", "pk"), ("molregno", "BIGINT", "fk"),
        ("tid", "BIGINT", "fk"), ("mechanism_of_action", "VARCHAR", ""),
    ]),
    "drug_indication": (C_DRUG, [
        ("drugind_id", "BIGINT", "pk"), ("molregno", "BIGINT", "fk"),
        ("record_id", "BIGINT", "fk"), ("mesh_heading", "VARCHAR", ""),
    ]),

    # -- ChEMBL: Products --
    "products": (C_DRUG, [
        ("product_id", "VARCHAR(30)", "pk"), ("trade_name", "VARCHAR", ""),
        ("dosage_form", "VARCHAR", ""),
    ]),
    "formulations": (C_DRUG, [
        ("formulation_id", "BIGINT", "pk"), ("product_id", "VARCHAR", "fk"),
        ("molregno", "BIGINT", "fk"),
    ]),
    "atc_classification": (C_DRUG, [
        ("level5", "VARCHAR(10)", "pk"), ("who_name", "VARCHAR", ""),
    ]),
    "molecule_atc_classification": (C_DRUG, [
        ("mol_atc_id", "BIGINT", "pk"), ("level5", "VARCHAR", "fk"),
        ("molregno", "BIGINT", "fk"),
    ]),

    # -- DGIdb --
    "dgidb_drugs": (C_DGIDB, [
        ("dgidb_drug_id", "TEXT", "pk"), ("drug_name", "TEXT", ""),
        ("molregno", "INT", "fk"), ("approval_status", "TEXT", ""),
    ]),
    "dgidb_drug_aliases": (C_DGIDB, [
        ("dgidb_drug_id", "TEXT", "pk"), ("alias", "TEXT", "pk"),
    ]),
    "dgidb_genes": (C_DGIDB, [
        ("dgidb_gene_id", "TEXT", "pk"), ("gene_symbol", "TEXT", ""),
        ("entrez_id", "INT", ""), ("tid", "INT", "fk"),
    ]),
    "dgidb_gene_categories": (C_DGIDB, [
        ("dgidb_gene_id", "TEXT", "pk"), ("category", "TEXT", "pk"),
    ]),
    "dgidb_interactions": (C_DGIDB, [
        ("interaction_id", "INT", "pk"), ("dgidb_gene_id", "TEXT", "fk"),
        ("dgidb_drug_id", "TEXT", "fk"), ("interaction_score", "REAL", ""),
    ]),
    "dgidb_interaction_types": (C_DGIDB, [
        ("interaction_id", "INT", "fk"), ("interaction_type", "TEXT", "pk"),
    ]),
    "dgidb_interaction_sources": (C_DGIDB, [
        ("interaction_id", "INT", "fk"), ("source_db", "TEXT", "pk"),
        ("pmid", "TEXT", ""),
    ]),

    # -- TTD --
    "ttd_drugs": (C_TTD, [
        ("ttd_drug_id", "TEXT", "pk"), ("drug_name", "TEXT", ""),
        ("pubchem_cid", "INT", ""), ("molregno", "INT", "fk"),
    ]),
    "ttd_targets": (C_TTD, [
        ("ttd_target_id", "TEXT", "pk"), ("target_name", "TEXT", ""),
        ("uniprot_id", "TEXT", ""), ("tid", "INT", "fk"),
    ]),
    "ttd_drug_target_mapping": (C_TTD, [
        ("ttd_drug_id", "TEXT", "pk"), ("ttd_target_id", "TEXT", "pk"),
        ("mechanism_of_action", "TEXT", ""),
    ]),
    "ttd_diseases": (C_TTD, [
        ("ttd_target_id", "TEXT", "fk"), ("disease_name", "TEXT", ""),
        ("icd11_code", "TEXT", ""), ("therapeutic_area", "TEXT", ""),
    ]),

    # -- Cross-Database Integration --
    "compound_xrefs": (C_BRIDGE, [
        ("molregno", "INT", "pk"), ("source_db", "TEXT", "pk"),
        ("source_id", "TEXT", "pk"), ("confidence", "TEXT", ""),
    ]),
    "compound_pubchem_xref": (C_BRIDGE, [
        ("molregno", "INT", "pk"), ("pubchem_cid", "INT", "pk"),
        ("source", "TEXT", ""), ("confidence", "TEXT", ""),
    ]),
    "cross_dataset_drug_map": (C_BRIDGE, [
        ("map_id", "INT", "pk"), ("source_db", "TEXT", ""),
        ("source_drug_id", "TEXT", ""), ("molregno", "INT", ""),
        ("match_method", "TEXT", ""), ("tanimoto", "REAL", ""),
        ("tanimoto_verdict", "TEXT", ""),
    ]),
    "import_metadata": (C_BRIDGE, [
        ("source_db", "TEXT", "pk"), ("version", "TEXT", ""),
        ("import_date", "DATE", ""),
    ]),
}

for tname, (color, cols) in tables.items():
    html = table_html(tname, cols, color)
    a(f'  {tname} [label={html}];')
a('')

# ────────────────────────────────────────────────────────────────────
# CLUSTERS
# ────────────────────────────────────────────────────────────────────

# DGIdb cluster (left side)
a('  subgraph cluster_dgidb {')
a(f'    label="DGIdb 5.0"; style=rounded; color="{C_DGIDB}"; fontcolor="{C_DGIDB}";')
a(f'    fontsize=14; fontname="Helvetica Bold"; bgcolor="#F0FFF0";')
a('    dgidb_drugs; dgidb_drug_aliases;')
a('    dgidb_genes; dgidb_gene_categories;')
a('    dgidb_interactions; dgidb_interaction_types; dgidb_interaction_sources;')
a('  }')
a('')

# TTD cluster (right side)
a('  subgraph cluster_ttd {')
a(f'    label="TTD 2024"; style=rounded; color="{C_TTD}"; fontcolor="{C_TTD}";')
a(f'    fontsize=14; fontname="Helvetica Bold"; bgcolor="#FFFFF0";')
a('    ttd_drugs; ttd_targets; ttd_drug_target_mapping; ttd_diseases;')
a('  }')
a('')

# All ChEMBL in one outer cluster (center of diagram)
a('  subgraph cluster_chembl {')
a(f'    label="ChEMBL 36"; style=rounded; color="{C_CORE}"; fontcolor="{C_CORE}";')
a(f'    fontsize=16; fontname="Helvetica Bold"; bgcolor="#FAFBFC";')
a('')
a('    // Core: Compounds & Targets')
a('    subgraph cluster_core {')
a(f'      label="Compounds & Targets"; style=rounded; color="{C_CORE}"; fontcolor="{C_CORE}";')
a(f'      fontsize=12; bgcolor="#F8F9FA";')
a('      molecule_dictionary; compound_structures; compound_properties;')
a('      molecule_synonyms; molecule_hierarchy; compound_records;')
a('      target_dictionary; target_components; component_sequences; binding_sites;')
a('    }')
a('')
a('    // Assays & Activities')
a('    subgraph cluster_assays {')
a(f'      label="Assays & Activities"; style=rounded; color="{C_ASSAY}"; fontcolor="{C_ASSAY}";')
a(f'      fontsize=12; bgcolor="#F0F4F8";')
a('      assays; activities; docs;')
a('    }')
a('')
a('    // Drugs & Products')
a('    subgraph cluster_drugs {')
a(f'      label="Drugs & Products"; style=rounded; color="{C_DRUG}"; fontcolor="{C_DRUG}";')
a(f'      fontsize=12; bgcolor="#F0F4F8";')
a('      drug_mechanism; drug_indication; products; formulations;')
a('      atc_classification; molecule_atc_classification;')
a('    }')
a('')
a('  }')
a('')

# Cross-DB Integration (bottom-right)
a('  subgraph cluster_bridge {')
a(f'    label="Cross-Database Integration"; style=rounded; color="{C_BRIDGE}"; fontcolor="{C_BRIDGE}";')
a(f'    fontsize=14; fontname="Helvetica Bold"; bgcolor="#F8F0FF";')
a('    compound_xrefs; compound_pubchem_xref; cross_dataset_drug_map; import_metadata;')
a('  }')
a('')

# ────────────────────────────────────────────────────────────────────
# LAYOUT HINTS
# ────────────────────────────────────────────────────────────────────

a('  // Keep hub tables side-by-side')
a('  molecule_dictionary -> target_dictionary [style=invis weight=10];')
a('')
a('  // Invisible edges to position DGIdb left and TTD right of ChEMBL')
a('  dgidb_drugs:molregno -> molecule_dictionary:molregno [style=invis weight=5];')
a('  molecule_dictionary:molregno -> ttd_drugs:molregno [style=invis weight=5 dir=back];')
a('')

# ────────────────────────────────────────────────────────────────────
# EDGES - Internal ChEMBL (high weight = short, straight)
# ────────────────────────────────────────────────────────────────────

a('  // ChEMBL compound hub')
a('  compound_structures:molregno -> molecule_dictionary:molregno [weight=3];')
a('  compound_properties:molregno -> molecule_dictionary:molregno [weight=3];')
a('  molecule_synonyms:molregno -> molecule_dictionary:molregno [weight=3];')
a('  molecule_hierarchy:parent_molregno -> molecule_dictionary:molregno [weight=3];')
a('  compound_records:molregno -> molecule_dictionary:molregno [weight=3];')
a('  molecule_atc_classification:molregno -> molecule_dictionary:molregno [weight=2];')
a('')

a('  // ChEMBL target hub')
a('  target_components:tid -> target_dictionary:tid [weight=3];')
a('  target_components:component_id -> component_sequences:component_id [weight=3];')
a('  binding_sites:tid -> target_dictionary:tid [weight=3];')
a('')

a('  // Assays & Activities')
a('  assays:tid -> target_dictionary:tid [weight=2];')
a('  assays:doc_id -> docs:doc_id [weight=3];')
a('  activities:assay_id -> assays:assay_id [weight=3];')
a('  activities:molregno -> molecule_dictionary:molregno [weight=2];')
a('  activities:record_id -> compound_records:record_id [weight=3];')
a('  compound_records:doc_id -> docs:doc_id [weight=3];')
a('')

a('  // Drug mechanisms & indications')
a('  drug_mechanism:molregno -> molecule_dictionary:molregno [weight=2];')
a('  drug_mechanism:tid -> target_dictionary:tid [weight=2];')
a('  drug_indication:molregno -> molecule_dictionary:molregno [weight=2];')
a('  drug_indication:record_id -> compound_records:record_id [weight=2];')
a('  formulations:product_id -> products:product_id [weight=3];')
a('  formulations:molregno -> molecule_dictionary:molregno [weight=2];')
a('  molecule_atc_classification:level5 -> atc_classification:level5 [weight=3];')
a('')

# ────────────────────────────────────────────────────────────────────
# EDGES - DGIdb internal
# ────────────────────────────────────────────────────────────────────

a('  // DGIdb internal')
a('  dgidb_interactions:dgidb_drug_id -> dgidb_drugs:dgidb_drug_id [weight=3];')
a('  dgidb_interactions:dgidb_gene_id -> dgidb_genes:dgidb_gene_id [weight=3];')
a('  dgidb_drug_aliases:dgidb_drug_id -> dgidb_drugs:dgidb_drug_id [weight=3];')
a('  dgidb_gene_categories:dgidb_gene_id -> dgidb_genes:dgidb_gene_id [weight=3];')
a('  dgidb_interaction_types:interaction_id -> dgidb_interactions:interaction_id [weight=3];')
a('  dgidb_interaction_sources:interaction_id -> dgidb_interactions:interaction_id [weight=3];')
a('')

# ────────────────────────────────────────────────────────────────────
# EDGES - TTD internal
# ────────────────────────────────────────────────────────────────────

a('  // TTD internal')
a('  ttd_drug_target_mapping:ttd_drug_id -> ttd_drugs:ttd_drug_id [weight=3];')
a('  ttd_drug_target_mapping:ttd_target_id -> ttd_targets:ttd_target_id [weight=3];')
a('  ttd_diseases:ttd_target_id -> ttd_targets:ttd_target_id [weight=3];')
a('')

# ────────────────────────────────────────────────────────────────────
# EDGES - Cross-database links (dashed, colored, low weight)
# ────────────────────────────────────────────────────────────────────

a('  // DGIdb -> ChEMBL cross-links')
a(f'  dgidb_drugs:molregno -> molecule_dictionary:molregno'
  f'    [color="{C_DGIDB}" penwidth=2.0 style=dashed weight=1];')
a(f'  dgidb_genes:tid -> target_dictionary:tid'
  f'    [color="{C_DGIDB}" penwidth=2.0 style=dashed weight=1];')
a('')

a('  // TTD -> ChEMBL cross-links')
a(f'  ttd_drugs:molregno -> molecule_dictionary:molregno'
  f'    [color="{C_TTD}" penwidth=2.0 style=dashed weight=1];')
a(f'  ttd_targets:tid -> target_dictionary:tid'
  f'    [color="{C_TTD}" penwidth=2.0 style=dashed weight=1];')
a('')

a('  // Cross-DB integration -> ChEMBL')
a(f'  compound_xrefs:molregno -> molecule_dictionary:molregno'
  f'    [color="{C_BRIDGE}" penwidth=1.5 weight=1];')
a(f'  compound_pubchem_xref:molregno -> molecule_dictionary:molregno'
  f'    [color="{C_BRIDGE}" penwidth=1.5 weight=1];')
a('')

# ────────────────────────────────────────────────────────────────────
# LEGEND
# ────────────────────────────────────────────────────────────────────

legend = f'''<<TABLE BORDER="0" CELLBORDER="1" CELLSPACING="0" CELLPADDING="5">
<TR><TD COLSPAN="2" BGCOLOR="#34495E"><B><FONT COLOR="white" POINT-SIZE="11">Legend</FONT></B></TD></TR>
<TR><TD BGCOLOR="{C_CORE}"><FONT COLOR="white">      </FONT></TD><TD ALIGN="LEFT">ChEMBL 36 Core</TD></TR>
<TR><TD BGCOLOR="{C_DRUG}"><FONT COLOR="white">      </FONT></TD><TD ALIGN="LEFT">ChEMBL Drugs/Products</TD></TR>
<TR><TD BGCOLOR="{C_ASSAY}"><FONT COLOR="white">      </FONT></TD><TD ALIGN="LEFT">ChEMBL Assays/Activities</TD></TR>
<TR><TD BGCOLOR="{C_DGIDB}"><FONT COLOR="white">      </FONT></TD><TD ALIGN="LEFT">DGIdb 5.0</TD></TR>
<TR><TD BGCOLOR="{C_TTD}"><FONT COLOR="white">      </FONT></TD><TD ALIGN="LEFT">TTD 2024</TD></TR>
<TR><TD BGCOLOR="{C_BRIDGE}"><FONT COLOR="white">      </FONT></TD><TD ALIGN="LEFT">Cross-DB Integration</TD></TR>
<TR><TD COLSPAN="2" ALIGN="LEFT"><FONT COLOR="{C_PK}"><B>PK</B></FONT> = Primary Key</TD></TR>
<TR><TD COLSPAN="2" ALIGN="LEFT"><FONT COLOR="{C_FK}">FK</FONT> = Foreign Key</TD></TR>
<TR><TD COLSPAN="2" ALIGN="LEFT">- - - = cross-database link</TD></TR>
</TABLE>>'''

a(f'  legend [label={legend} shape=plain];')
a('')

a('}')

# ── Write and render ───────────────────────────────────────────────

outdir = "/bigdata/girkelab/bamba002/drug_discovery_db"
gv_path = os.path.join(outdir, "schema_diagram.gv")
png_path = os.path.join(outdir, "schema_diagram.png")

with open(gv_path, "w") as f:
    f.write("\n".join(lines))
print(f"DOT source: {gv_path}")

result = subprocess.run(
    ["dot", "-Tpng", "-Gdpi=150", gv_path, "-o", png_path],
    capture_output=True, text=True, timeout=300
)
if result.returncode == 0:
    sz = os.path.getsize(png_path)
    print(f"Diagram saved: {png_path} ({sz/1024:.0f} KB)")
else:
    print(f"dot failed (exit {result.returncode}): {result.stderr}")
    sys.exit(1)
