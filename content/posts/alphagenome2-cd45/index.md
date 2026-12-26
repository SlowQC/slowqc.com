---
title: "Can AlphaGenome2 predict CD45 alternative splicing?"
date: 2026-12-25T20:15:24-05:00
draft: false
answer: "No"
---

## What is AlphaGenome2?

[**AlphaGenome2**](https://deepmind.google/blog/alphagenome-2-deciphering-how-cells-read-dna-to-better-understand-disease/) is a deep learning model developed by Google DeepMind and released in November 2026 to predict gene regulation from DNA sequence. The model takes a DNA sequence of up to one million base pairs together with a specified biological condition, such as a tissue, cell type or cell state, and predicts molecular readouts including gene expression, chromatin accessibility, DNA methylation and RNA splicing.

Unlike the original AlphaGenome model, which predicted outputs across many tissues simultaneously, AlphaGenome2 is conditioned on a single biological state at a time. It was trained on more than 100 million single-cell profiles across 68 tissues and can be adapted to new single-cell RNA-seq datasets without retraining.

![AlphaGenome2 inputs and predicted molecular readouts](alphagenome2_overview.svg "AlphaGenome2 takes a DNA sequence of up to one million base pairs together with a specified cell type or state and predicts molecular readouts including gene expression, chromatin accessibility, DNA methylation and RNA splicing.")

## What is CD45 alternative splicing?

In eukaryotic genes, protein-coding segments (exons) are separated by non-coding sequences (introns). During RNA splicing, introns are removed from the initial RNA transcript (pre-mRNA) and exons are joined together. Through alternative splicing, specific exons may be included or skipped, allowing a single gene to produce multiple protein isoforms.

**CD45** (encoded by the gene *PTPRC* in humans and *Ptprc* in mice) is a transmembrane protein tyrosine phosphatase expressed on the surface of white blood cells, where it regulates antigen-receptor signaling. Near the 5' end of the gene, three variable exons (exons 4, 5 and 6, commonly called exons A, B and C) undergo cell-type- and state-dependent alternative splicing. In mouse immune cells, B cells include all three exons at high levels (producing the full-length CD45RABC isoform), T cells predominantly skip exons A and C while retaining intermediate levels of exon B (producing primarily the CD45RB isoform), and macrophages exclude exons A, B and C almost completely (producing the shorter CD45RO isoform).

![Alternative splicing of Ptprc exons A, B and C in B cells, T cells and macrophages](cd45_splicing_diagram.svg "Alternative splicing of the same Ptprc pre-mRNA produces different CD45 isoforms in B cells, T cells and macrophages depending on which of the variable exons A, B and C are included.")

## How do we test AlphaGenome2's predictions?

AlphaGenome2 was queried across a one-million-base-pair window centered on the mouse *Ptprc* gene for three immune cell types: splenic B cells, splenic T cells and bone marrow macrophages.

Exon inclusion is measured by **percent spliced in (PSI)**, the percentage of transcripts that include a given exon: 0% means the exon is always skipped and 100% means it is always included. For each cell type and each variable exon (exons A, B and C), PSI was calculated from AlphaGenome2's predicted splice junction counts as:

$$
\text{PSI} = \frac{(\text{left} + \text{right}) / 2}{(\text{left} + \text{right}) / 2 + \text{skip}} \times 100
$$

where \(\text{left}\) and \(\text{right}\) are the sums of all predicted splice junctions entering and leaving the exon, and \(\text{skip}\) is the sum of all predicted junctions spanning across it.

![Splice junctions used to compute percent spliced in (PSI)](psi_diagram.svg "Percent spliced in (PSI) compares the average count of splice junctions entering and leaving an exon (left and right) against junctions that bypass it (skip).")

To evaluate accuracy, these predictions were compared against experimental splicing measurements from ENCODE mouse total RNA-seq datasets for the same three cell types (B cells, T cells and macrophages). In the experimental data, PSI is calculated using the same formula from observed sequencing reads that span the flanking and exon-skipping junctions.

{{< details "Show Python code" >}}
```python
import os
from alphagenome.data import genome
from alphagenome.models.v2 import dna_client

EXONS = {
    "A": (138122455, 138122584),
    "B": (138120019, 138120166),
    "C": (138117753, 138117894),
}
CONDITIONS = {
    "B cell": "UBERON:0002106_CL:0000236",
    "T cell": "UBERON:0002106_CL:0000084",
    "Macrophage": "UBERON:0002371_CL:0000235",
}

model = dna_client.create(os.environ["ALPHAGENOME_API_KEY"])
interval = genome.Interval(
    "chr1", 138120000 - 2**19, 138120000 + 2**19
)

for cell_type, condition in CONDITIONS.items():
    out = model.predict_interval(
        interval,
        organism=dna_client.Organism.MUS_MUSCULUS,
        requested_outputs=[
            dna_client.OutputType.SPLICE_JUNCTIONS
        ],
        condition=condition,
    )
    sj = out.splice_junctions
    is_total = sj.metadata["name"].str.endswith(
        "total RNA-seq-encode"
    )
    track = is_total.idxmax()
    juncs = [
        (j.start, j.end, float(v))
        for j, v in zip(sj.junctions, sj.values[:, track])
        if j.strand == "-"
        and 138115000 <= j.start
        and j.end <= 138130000
    ]

    for exon, (start, end) in EXONS.items():
        left = sum(v for s, e, v in juncs if e == start)
        right = sum(v for s, e, v in juncs if s == end)
        skip = sum(
            v for s, e, v in juncs if s < start and e > end
        )
        inc = (left + right) / 2
        psi = 100 * inc / (inc + skip)
        print(f"{cell_type:10s}  Exon {exon}  PSI = {psi:5.1f}%")
```
{{< /details >}}

## So, can AlphaGenome2 predict CD45 alternative splicing?

No. Although AlphaGenome2 predicts modest directional shifts between cell types for some exons (such as higher exon A inclusion in B cells than in T cells or macrophages), it fails to reproduce the cell-type-specific splicing patterns observed in mouse immune cells.

![Observed versus AlphaGenome2 predicted Ptprc exon A, B and C PSI in mouse B cells, T cells and macrophages](ptprc_psi_alphagenome2.svg "Observed (filled) versus AlphaGenome2 predicted (outlined) percent spliced in (PSI) for mouse Ptprc exons A, B and C across B cells, T cells and macrophages.")

| Cell type | Exon | Observed PSI (%) | AlphaGenome2 PSI (%) |
| --- | --- | --- | --- |
| B cell | Exon A | 89.8 | 48.2 |
| B cell | Exon B | 94.8 | 58.4 |
| B cell | Exon C | 94.8 | 35.1 |
| T cell | Exon A | 8.1 | 31.8 |
| T cell | Exon B | 58.0 | 48.0 |
| T cell | Exon C | 10.4 | 26.3 |
| Macrophage | Exon A | 0.0 | 17.4 |
| Macrophage | Exon B | 1.5 | 49.2 |
| Macrophage | Exon C | 2.3 | 23.1 |

Three discrepancies stand out:

1. **Underestimation in B cells:** Experimentally, exons A, B and C are included at 89.8%–94.8% PSI. AlphaGenome2 predicts 35.1%–58.4%.
2. **Overestimation in macrophages:** Experimentally, all three exons are nearly absent (0.0%–2.3% PSI). AlphaGenome2 predicts 17.4%–49.2%, including 49.2% for exon B, which is slightly higher than its prediction for T cells (48.0%).
3. **Regression toward an intermediate profile:** Across all three cell types, AlphaGenome2 outputs a similar relative ordering (exon B highest, followed by exon A or C) compressed into an intermediate PSI range.

Comparable results are obtained across the other RNA-seq tracks (ENCODE and GTEx polyA+ RNA-seq), including the directly observed (non-imputed) macrophage track, which predicts 13.5%, 41.6% and 21.3% PSI for exons A, B and C respectively.
