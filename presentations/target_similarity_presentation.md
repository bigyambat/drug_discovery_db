---
marp: true
theme: default
paginate: true
header: "Drug Discovery DB — Target Sequence Similarity"
footer: "March 2026"
style: |
  section {
    font-size: 24px;
  }
  table {
    font-size: 20px;
  }
  h1 {
    color: #2c3e50;
  }
  h2 {
    color: #34495e;
  }
  code {
    font-size: 18px;
  }
---

<!-- _class: lead -->
<!-- _header: "" -->
<!-- _footer: "" -->
<!-- _paginate: false -->

# Target Sequence Similarity Validation

### Cross-Dataset Target Mapping Quality Assessment

**Drug Discovery Integrated Database**
ChEMBL 36 + DGIdb 5.0 + TTD 2024

March 2026

---

# Overview

Identifier-based mapping — gene symbols to UniProt to ChEMBL, UniProt entry names to accessions — can silently resolve to the wrong protein. Species-specific isoforms, deprecated accessions, and gene name reuse all introduce errors that are invisible to a name-matching pipeline.

This analysis validates every existing DGIdb and TTD → ChEMBL target mapping by comparing the actual protein sequences on both sides. It also runs a sequence search to recover targets that identifier resolution missed entirely.

- **Phase A** — validate 5,506 existing mappings
- **Phase B** — attempt recovery of 2,158 unmapped targets

---

# Reference Data

| Source | Records | Purpose |
|--------|---------|---------|
| ChEMBL `component_sequences` (PROTEIN) | 12,859 | Target sequences indexed by tid |
| ChEMBL unique accessions | 12,207 | UniProt accessions with sequences |
| `uniprot_gene_to_accession.tsv` | 26,316 | DGIdb gene_symbol → UniProt accession |
| `uniprot_human_idmapping.tsv` | 205,155 | TTD entry_name → UniProt accession |
| UniProt REST API (Phase B only) | 1,873 | Sequences fetched for unmapped targets |

---

# Alignment Algorithm

BioPython `PairwiseAligner` · BLOSUM62 substitution matrix · global mode (Needleman-Wunsch)

| Parameter | Value |
|-----------|-------|
| Gap open | −10 |
| Gap extend | −0.5 |
| Max sequence length | 5,000 residues |
| Length pre-filter | skip if min/max ratio < 0.3 |

Identity is normalized against the self-alignment score so sequence length and composition don't bias the result — a perfect match always yields 1.0:

```
identity = alignment_score(seq1, seq2) / self_alignment_score(seq1, seq1)
```

Non-standard residues are remapped before alignment: U→C, O→K; B/Z/X/J stripped.

---

# Verdict Thresholds

| Verdict | Identity | Interpretation |
|---------|----------|----------------|
| **confirmed** | ≥ 0.90 | Same or near-identical protein |
| **homolog warn** | 0.40 – 0.90 | Related protein — paralog or isoform, review before use |
| **mismatch** | < 0.40 | Different protein — wrong mapping, exclude from analysis |
| **no sequence** | — | Sequence unavailable for one or both sides |

---

# Phase A: Validate Existing Mappings

For each mapped target, both sides are resolved to a UniProt accession. If the accessions match, identity is 1.0 with no alignment needed. If they differ, a full BLOSUM62 global alignment is run and the verdict assigned by threshold.

| | DGIdb | TTD | Total |
|-|-------|-----|-------|
| Mapped targets (input) | 3,067 | 2,439 | 5,506 |


| Verdict | Count | % |
|---------|-------|---|
| confirmed | 4,210 | 76.5% |
| homolog_warn | 344 | 6.2% |
| mismatch | 952 | 17.3% |

---

# Phase B: Recovery of Unmapped Targets

| | DGIdb | TTD |
|-|-------|-----|
| Unmapped targets | 1,944 | 1,859 |
| With resolvable UniProt accession | 1,551 | 607 |
| Without accession (skipped) | 393 | 1,252 |
| Sent to sequence search | **1,551** | **607** |

2,158 targets searched in total · 1,873 sequences fetched from UniProt API

For each target: fetch sequence, align against all ChEMBL proteins of similar length (within 0.5×–2× source length, capped at 200 candidates), keep best hit if identity ≥ 0.40. Early exit at ≥ 0.99.

---

# Phase B: Results

| Metric | Count | |
|--------|-------|-|
| DGIdb genes recovered | 280 | 18.1% of those searched |
| TTD targets recovered | 78 | 12.9% of those searched |
| **Total recovered** | **358** | **16.6% recovery rate** |
| No match found | 1,800 | |

Most unrecovered targets are simply absent from ChEMBL's 12,859-protein dictionary — these are literature-reported or early-stage proteins with no bioassay data, so no sequence search can find them.

---

# Combined Results — 5,864 entries

| Source | Match Method | Verdict | Count | Avg Identity |
|--------|-------------|---------|-------|-------------|
| DGIdb | gene_symbol | confirmed | 2,299 | 1.000 |
| DGIdb | gene_symbol | homolog_warn | 195 | 0.604 |
| DGIdb | gene_symbol | mismatch | 573 | 0.094 |
| DGIdb | sequence_similarity | confirmed | 133 | 0.986 |
| DGIdb | sequence_similarity | homolog_warn | 147 | 0.630 |
| TTD | uniprot_accession | confirmed | 1,911 | 1.000 |
| TTD | uniprot_accession | homolog_warn | 149 | 0.576 |
| TTD | uniprot_accession | mismatch | 379 | 0.104 |
| TTD | sequence_similarity | confirmed | 18 | 0.955 |
| TTD | sequence_similarity | homolog_warn | 60 | 0.607 |

---

# Impact on Mapping Rates

| Metric | Before | After | Change |
|--------|--------|-------|--------|
| DGIdb gene match rate | 3,067 / 5,011 = 61.2% | 3,347 / 5,011 = 66.8% | +5.6 pp |
| TTD target match rate | 2,439 / 4,298 = 56.7% | 2,517 / 4,298 = 58.6% | +1.9 pp |

Quality of the 358 recovered targets:

| Source | Confirmed | Avg Identity | Homolog | Avg Identity |
|--------|-----------|-------------|---------|-------------|
| DGIdb | 133 | 0.986 | 147 | 0.630 |
| TTD | 18 | 0.955 | 60 | 0.607 |

No mismatches in recovery — only hits ≥ 0.40 are recorded.

---

# Sequence Identity Distribution

```
  1.000        ████████████████████████████████████████  4,253
  0.900–0.999  █                                           108
  0.800–0.899  █                                            83
  0.700–0.799  █                                            65
  0.600–0.699  █                                           102
  0.500–0.599  █                                           124
  0.400–0.499  ██                                          177
  0.300–0.399  █                                            94
  0.200–0.299  █                                           134
  0.100–0.199  █                                           135
  0.001–0.099  ██                                          190
  0.000        ████                                        399
```

avg = 0.816 · min = 0.000 · max = 1.000

A strong spike at 1.0 from accession-identical mappings,  then a secondary cluster at 0.0 from mismatches.  These mismatches are cases where the gene symbol or UniProt entry
  name resolved to a different protein than expected, likely due to species-specific isoforms, gene name reuse across organisms, or deprecated accessions.

---

# Key Takeaways

- **4,361 confirmed (74.4%)** — the original identifier-based pipelines are correct for the large majority of targets

- **952 mismatches (16.2%)** — gene name reuse across species, deprecated UniProt accessions, and multi-component target ambiguity; these should be excluded from downstream pharmacology work

- **358 new target mappings** (280 DGIdb + 78 TTD) recovered via sequence search — coverage gains that were impossible with identifier resolution alone

- **551 homolog warnings (9.4%)** — biologically related proteins at avg ~0.60 identity; not necessarily wrong, but worth reviewing before pooling with confirmed mappings
