#!/usr/bin/env python3
"""
Visualize the drug discovery database schema as a grouped, color-coded ER diagram.

Reads the schema directly from the SQLite database, groups tables by module,
and renders a publication-quality diagram via Graphviz.

Dependencies:
    conda install -c conda-forge graphviz python-graphviz -y

Usage:
    python3 visualize_schema.py                        # PNG output (default)
    python3 visualize_schema.py --format svg           # SVG output
    python3 visualize_schema.py --format pdf           # PDF output
    python3 visualize_schema.py --no-columns           # compact: table names only
    python3 visualize_schema.py --output my_diagram    # custom filename (no extension)
    python3 visualize_schema.py --db /path/to/db       # custom database path
"""

import argparse
import os
import sqlite3
import sys

try:
    import graphviz
except ImportError:
    print("ERROR: python-graphviz is required.")
    print("Install with: conda install -c conda-forge graphviz python-graphviz -y")
    sys.exit(1)


# =========================================================================
# Table groupings: group_name -> (color, [table_names])
# =========================================================================

TABLE_GROUPS = {
    "ChEMBL Core": (
        "#4A90D9",
        [
            "molecule_dictionary",
            "compound_structures",
            "compound_properties",
            "compound_records",
            "target_dictionary",
            "target_components",
            "component_sequences",
            "activities",
            "assays",
            "docs",
        ],
    ),
    "ChEMBL Molecule": (
        "#6BAED6",
        [
            "molecule_hierarchy",
            "molecule_synonyms",
            "molecule_atc_classification",
            "biotherapeutics",
            "biotherapeutic_components",
            "compound_structural_alerts",
        ],
    ),
    "ChEMBL Target": (
        "#74C476",
        [
            "target_relations",
            "binding_sites",
            "site_components",
            "component_class",
            "component_domains",
            "component_go",
            "component_synonyms",
        ],
    ),
    "ChEMBL Drug / Clinical": (
        "#FD8D3C",
        [
            "drug_indication",
            "drug_mechanism",
            "drug_warning",
            "formulations",
            "metabolism",
            "products",
            "product_patents",
            "defined_daily_dose",
        ],
    ),
    "ChEMBL Activity": (
        "#9E9AC8",
        [
            "activity_properties",
            "activity_supp",
            "activity_supp_map",
            "activity_smid",
            "ligand_eff",
            "predicted_binding_domains",
        ],
    ),
    "Reference Tables": (
        "#BDBDBD",
        [
            "indication_refs",
            "mechanism_refs",
            "metabolism_refs",
            "warning_refs",
            "pesticide_classification",
            "pesticide_class_mapping",
        ],
    ),
    "Lookup / Classification": (
        "#D9D9D9",
        [
            "action_type",
            "assay_type",
            "chembl_id_lookup",
            "confidence_score_lookup",
            "curation_lookup",
            "relationship_type",
            "target_type",
            "data_validity_lookup",
            "activity_stds_lookup",
            "bioassay_ontology",
            "assay_classification",
            "assay_class_map",
            "assay_parameters",
            "atc_classification",
            "protein_classification",
            "protein_class_synonyms",
            "go_classification",
            "domains",
            "structural_alert_sets",
            "structural_alerts",
            "organism_class",
            "usan_stems",
            "bio_component_sequences",
            "cell_dictionary",
            "tissue_dictionary",
            "patent_use_codes",
            "variant_sequences",
            "chembl_release",
            "source",
            "version",
        ],
    ),
    "TTD": (
        "#E6550D",
        [
            "ttd_targets",
            "ttd_drugs",
            "ttd_drug_target_mapping",
            "ttd_diseases",
        ],
    ),
    "DGIdb": (
        "#31A354",
        [
            "dgidb_genes",
            "dgidb_gene_categories",
            "dgidb_drugs",
            "dgidb_drug_aliases",
            "dgidb_interactions",
            "dgidb_interaction_types",
            "dgidb_interaction_sources",
        ],
    ),
    "Cross-References": (
        "#FDAE6B",
        [
            "compound_xrefs",
            "target_xrefs",
        ],
    ),
    "Aging": (
        "#E377C2",
        [
            "aging_pathways",
            "target_aging_annotation",
            "compound_aging_annotation",
        ],
    ),
    "Metadata": (
        "#C7C7C7",
        [
            "import_metadata",
        ],
    ),
}


def _build_table_to_group():
    """Return {table_name: group_name} mapping."""
    mapping = {}
    for group, (_, tables) in TABLE_GROUPS.items():
        for t in tables:
            mapping[t] = group
    return mapping


def _escape(text):
    """Escape characters special to Graphviz HTML labels."""
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


# =========================================================================
# Schema introspection
# =========================================================================

def get_tables(conn):
    """Return list of user table names (excluding sqlite internals)."""
    cur = conn.execute(
        "SELECT name FROM sqlite_master WHERE type='table' "
        "AND name NOT LIKE 'sqlite_%' ORDER BY name"
    )
    return [row[0] for row in cur.fetchall()]


def get_columns(conn, table):
    """Return list of (name, type, is_pk) tuples for a table."""
    cur = conn.execute(f"PRAGMA table_info('{table}')")
    cols = []
    for row in cur.fetchall():
        # row: (cid, name, type, notnull, dflt_value, pk)
        cols.append((row[1], row[2], row[5] > 0))
    return cols


def get_foreign_keys(conn, table):
    """Return list of (from_col, to_table, to_col) tuples."""
    cur = conn.execute(f"PRAGMA foreign_key_list('{table}')")
    fks = []
    for row in cur.fetchall():
        # row: (id, seq, table, from, to, on_update, on_delete, match)
        fks.append((row[3], row[2], row[4]))
    return fks


# =========================================================================
# Graphviz rendering
# =========================================================================

def build_table_label(table, columns, fk_cols, show_columns):
    """Build an HTML-like label for a Graphviz record node."""
    header = f'<B>{_escape(table)}</B>'

    if not show_columns:
        return f'<{header}>'

    # Build rows
    rows = []
    rows.append(
        f'<TR><TD COLSPAN="2" BGCOLOR="#333333">'
        f'<FONT COLOR="white"><B>{_escape(table)}</B></FONT></TD></TR>'
    )

    pk_cols = {c[0] for c in columns if c[2]}
    displayed = 0
    other_count = 0

    for col_name, col_type, is_pk in columns:
        is_fk = col_name in fk_cols
        if is_pk or is_fk:
            # Show PK and FK columns explicitly
            prefix = ""
            if is_pk:
                prefix += "PK "
            if is_fk:
                prefix += "FK "
            name_display = _escape(col_name)
            type_display = _escape(col_type) if col_type else ""
            style_open = "<B>" if is_pk else "<I>"
            style_close = "</B>" if is_pk else "</I>"
            rows.append(
                f'<TR><TD ALIGN="LEFT" PORT="{_escape(col_name)}">'
                f'{style_open}{prefix}{name_display}{style_close}</TD>'
                f'<TD ALIGN="LEFT"><FONT COLOR="#666666">{type_display}</FONT></TD></TR>'
            )
            displayed += 1
        else:
            other_count += 1

    if other_count > 0:
        rows.append(
            f'<TR><TD COLSPAN="2" ALIGN="LEFT">'
            f'<FONT COLOR="#999999">+ {other_count} more column{"s" if other_count != 1 else ""}</FONT>'
            f'</TD></TR>'
        )

    label = '<<TABLE BORDER="0" CELLBORDER="1" CELLSPACING="0" CELLPADDING="4">'
    label += "".join(rows)
    label += "</TABLE>>"
    return label


def build_compact_label(table):
    """Build a simple label showing only the table name."""
    return f'<<B>{_escape(table)}</B>>'


def generate_diagram(db_path, output_name, fmt, show_columns):
    """Generate the schema diagram."""
    conn = sqlite3.connect(db_path)
    tables = get_tables(conn)
    table_to_group = _build_table_to_group()

    print(f"Found {len(tables)} tables in database")

    # Collect schema info
    schema = {}  # table -> {columns, fks, fk_cols}
    all_edges = []
    for table in tables:
        columns = get_columns(conn, table)
        fks = get_foreign_keys(conn, table)
        fk_cols = {fk[0] for fk in fks}
        schema[table] = {"columns": columns, "fks": fks, "fk_cols": fk_cols}
        for from_col, to_table, to_col in fks:
            all_edges.append((table, from_col, to_table, to_col))

    conn.close()

    # Create Graphviz digraph
    dot = graphviz.Digraph(
        "drug_discovery_schema",
        format=fmt,
        engine="dot",
    )

    # Global attributes
    dot.attr(
        rankdir="LR",
        fontname="Helvetica",
        fontsize="10",
        label="Drug Discovery Database Schema",
        labelloc="t",
        labeljust="c",
        pad="0.5",
        nodesep="0.4",
        ranksep="1.0",
        concentrate="true",
        dpi="150",
    )
    dot.attr("node", shape="plaintext", fontname="Helvetica", fontsize="9")
    dot.attr("edge", color="#666666", arrowsize="0.7", penwidth="0.8")

    # Track tables that are in defined groups vs ungrouped
    grouped_tables = set()
    for _, (_, tbls) in TABLE_GROUPS.items():
        grouped_tables.update(tbls)

    # Create subgraphs for each group
    for group_name, (color, group_tables) in TABLE_GROUPS.items():
        # Filter to tables that actually exist in the database
        existing = [t for t in group_tables if t in schema]
        if not existing:
            continue

        with dot.subgraph(name=f"cluster_{group_name.replace(' ', '_').replace('/', '_')}") as sg:
            sg.attr(
                label=group_name,
                style="rounded,filled",
                color=color,
                fillcolor=f"{color}20",
                fontname="Helvetica-Bold",
                fontsize="11",
                penwidth="2",
            )
            for table in existing:
                info = schema[table]
                if show_columns:
                    label = build_table_label(
                        table, info["columns"], info["fk_cols"], True
                    )
                else:
                    label = build_compact_label(table)
                sg.node(table, label=label)

    # Add any ungrouped tables
    ungrouped = [t for t in tables if t not in grouped_tables and t in schema]
    if ungrouped:
        with dot.subgraph(name="cluster_other") as sg:
            sg.attr(
                label="Other",
                style="rounded,filled",
                color="#AAAAAA",
                fillcolor="#AAAAAA20",
                fontname="Helvetica-Bold",
                fontsize="11",
                penwidth="2",
            )
            for table in ungrouped:
                info = schema[table]
                if show_columns:
                    label = build_table_label(
                        table, info["columns"], info["fk_cols"], True
                    )
                else:
                    label = build_compact_label(table)
                sg.node(table, label=label)

    # Add edges for foreign keys
    for from_table, from_col, to_table, to_col in all_edges:
        if from_table in schema and to_table in schema:
            # Color edge based on source group
            edge_color = "#666666"
            group = table_to_group.get(from_table)
            if group:
                edge_color = TABLE_GROUPS[group][0]

            if show_columns:
                dot.edge(
                    f"{from_table}:{from_col}",
                    f"{to_table}:{to_col}" if to_col else to_table,
                    color=edge_color,
                    tooltip=f"{from_table}.{from_col} -> {to_table}.{to_col}",
                )
            else:
                dot.edge(from_table, to_table, color=edge_color)

    # Add legend as a separate subgraph
    with dot.subgraph(name="cluster_legend") as lg:
        lg.attr(
            label="Legend",
            style="rounded",
            color="#333333",
            fontname="Helvetica-Bold",
            fontsize="11",
            rank="sink",
        )
        legend_rows = ['<TR><TD COLSPAN="2"><B>Module Groups</B></TD></TR>']
        for group_name, (color, group_tables) in TABLE_GROUPS.items():
            existing_count = sum(1 for t in group_tables if t in schema)
            if existing_count == 0:
                continue
            legend_rows.append(
                f'<TR>'
                f'<TD BGCOLOR="{color}" WIDTH="20"> </TD>'
                f'<TD ALIGN="LEFT"> {_escape(group_name)} ({existing_count} tables)</TD>'
                f'</TR>'
            )
        legend_label = (
            '<<TABLE BORDER="0" CELLBORDER="1" CELLSPACING="0" CELLPADDING="4">'
            + "".join(legend_rows)
            + "</TABLE>>"
        )
        lg.node("legend", label=legend_label, shape="plaintext")

    # Render
    output_path = dot.render(output_name, cleanup=True)
    print(f"Schema diagram saved to: {output_path}")
    return output_path


# =========================================================================
# CLI
# =========================================================================

def main():
    default_db = os.path.join(
        os.environ.get("DRUGDB_DIR", os.path.expanduser("~/bigdata/drug_discovery_db")),
        "chembl_extended.db",
    )

    parser = argparse.ArgumentParser(
        description="Generate a grouped, color-coded ER diagram of the drug discovery database."
    )
    parser.add_argument(
        "--db",
        default=default_db,
        help=f"Path to SQLite database (default: {default_db})",
    )
    parser.add_argument(
        "--output",
        default="schema_diagram",
        help="Output filename without extension (default: schema_diagram)",
    )
    parser.add_argument(
        "--format",
        choices=["png", "svg", "pdf"],
        default="png",
        help="Output format (default: png)",
    )
    parser.add_argument(
        "--no-columns",
        action="store_true",
        help="Compact mode: show only table names, no columns",
    )

    args = parser.parse_args()

    if not os.path.exists(args.db):
        print(f"ERROR: Database not found: {args.db}")
        sys.exit(1)

    print(f"Database: {args.db}")
    print(f"Output: {args.output}.{args.format}")
    print(f"Show columns: {not args.no_columns}")

    generate_diagram(
        db_path=args.db,
        output_name=args.output,
        fmt=args.format,
        show_columns=not args.no_columns,
    )


if __name__ == "__main__":
    main()

