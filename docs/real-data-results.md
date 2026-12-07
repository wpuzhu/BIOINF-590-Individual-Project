# Refit Moran on six measured DLPFC sections

**Refit Moran improved top-list agreement over the older ensemble in seven of eight pair-type and budget comparisons. Its agreement was broadly comparable to log-normalized Moran, with neither method consistently ahead.** This is the main real-data result.

## Design

We ran three methods on six human Visium sections, one adjacent pair from each of three donors. Four sections are new to the Refit Moran evaluation. All methods used the same panel of **5,913 genes**, detected in at least 5% of positive-library spots in every section. Both Moran rankings used a six-neighbor graph. The log-normalized methods and Refit Moran used full-library spot totals as exposure. The earlier ensemble combined graph and prototype-kernel ranks. The audit ranked each section independently and measured intersection sizes at fixed follow-up budgets. It used no fitted p-value thresholds. [DLPFC dataset design](https://bioconductor.org/books/3.22/OSTA/pages/seq-workflow-dlpfc.html) · [Input checksums](../spatial_benchmark/results/refit_donor_audit/manifest.json)

## Matched-list agreement

Entries are mean numbers of shared genes. Each comparison uses the indicated list size in both sections.

| Genes per list | Pair type | Log Moran | Earlier ensemble | Refit Moran |
|---:|---|---:|---:|---:|
| 25 | Within donor | 20.7 | 18.0 | 19.7 |
| 25 | Across donors | 14.9 | 14.2 | 13.3 |
| 50 | Within donor | 41.3 | 35.3 | 44.0 |
| 50 | Across donors | 31.0 | 28.4 | 29.7 |
| 100 | Within donor | 82.3 | 73.3 | 82.7 |
| 100 | Across donors | 59.1 | 56.4 | 58.7 |
| 200 | Within donor | 159.0 | 142.3 | 158.7 |
| 200 | Across donors | 117.0 | 110.8 | 120.1 |

At 100 genes, Refit Moran and log Moran differed by less than one candidate on average. Refit Moran led by 3.1 candidates across donors at 200 genes and trailed at 25, 50, and 100. At 25 genes across donors it also trailed the older ensemble. The three actual within-donor top-100 overlaps were **87, 81, and 80** for Refit Moran versus **88, 79, and 80** for log Moran. At this budget, **34** Refit Moran candidates appeared in all six lists, versus **40** for log Moran and **35** for the older ensemble. [All pairwise comparisons](../spatial_benchmark/results/refit_donor_audit/overlap.csv)

The previous 89 versus 87 overlap came from a 953-gene panel on one donor. The corresponding pair ties at 80 on this broader common panel. The change illustrates why panel selection and follow-up budget should be reported alongside agreement. The 12 cross-donor section comparisons reuse the same three donors, so the table is descriptive. Overlap gives no direct count of true SVGs and can reflect shared nuisance structure. On this evidence, log Moran remains a strong real-data baseline. [Earlier 953-gene comparison](../spatial_benchmark/results/svg_optimization_v2/visium_overlap.csv)

## Interpretation and use

For a short validation list, use the matched-budget comparisons and require complementary evidence such as independent donor support and a coherent spatial map. For exploratory work, retain method disagreements and donor-specific patterns alongside their uncertainty. Treat any choice of list size as a follow-up budget. To attach an FDR claim, validate the calling rule with appropriate controls and keep discovery and confirmation samples separate. [Decision guide](real-data-decisions.md)

## Reproduction

Use the six local H5AD inputs listed in the manifest. From `spatial_benchmark/` run:

```bash
python scripts/audit_refit_donors.py --data /path/to/local/h5ad --out results/new_donor_audit
```

The output includes the raw ranking scores for every shared gene and section, pairwise overlaps at four budgets, and input checksums.

## Recovery of published cortical landmarks

We scored the saved rankings against six cortical and white-matter markers reported in a separate spatial study. Its marker list was informed by earlier DLPFC literature, so it serves as an external positive reference for these sections. Three landmarks used in the original DLPFC study were analyzed separately. All listed genes were eligible. A recovery is one marker appearing in one section's top list. [Separate spatial study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11142279/pdf/#page=6) · [Original DLPFC study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8095368/pdf/#page=5)

| Reference | Budget | Log Moran | Earlier ensemble | Refit Moran |
|---|---:|---:|---:|---:|
| Separate study, 36 marker–section opportunities | 50 | 8 | 9 | 12 |
| Separate study, 36 marker–section opportunities | 100 | 18 | 13 | 20 |
| Original landmarks, 18 opportunities | 50 | 12 | 12 | 13 |
| Original landmarks, 18 opportunities | 100 | 17 | 16 | 17 |

Refit Moran's gains over log Moran on the six-gene reference came from two donors. The third tied at both budgets. The six sections are paired within donors, and multiple sections can recover the same gene. These descriptive counts measure recovery of selected published positives. The inventory found no explicitly identifiable negative-control probes in the six cached inputs, so there is no measured negative-control call rate or real-tissue FDR estimate. [Per-section results](../spatial_benchmark/results/dlpfc_marker_audit/by_section.csv) · [Individual marker ranks](../spatial_benchmark/results/dlpfc_marker_audit/marker_ranks.csv) · [Control inventory](../spatial_benchmark/results/dlpfc_marker_audit/control_inventory.json)

From `spatial_benchmark/`, reproduce the audit using the six downloaded H5AD files and saved rankings:

```bash
python scripts/audit_dlpfc_markers.py --ranks results/refit_donor_audit --data /path/to/local/h5ad --out results/new_marker_audit
```

### Expanded exploratory panel

We added six further markers reported in the same external spatial study to the original six-gene reference. Eleven of the twelve markers passed the common-panel eligibility screen. MT-RNR2 was absent from the ranked panel and was excluded from the denominator. This yields 66 marker–section opportunities. The expansion uses the same six sections and is a sensitivity check on the reference panel. [External study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11142279/pdf/#page=6)

| Budget | Log Moran | Earlier ensemble | Refit Moran |
|---|---:|---:|---:|
| Top 50 | 20/66 | 23/66 | 21/66 |
| Top 100 | 37/66 | 31/66 | 36/66 |

At top 100, Refit Moran tied log Moran in donor 1 (14 vs. 14), led in donor 2 (17 vs. 16), and trailed in donor 3 (5 vs. 7). The earlier apparent gain depends on which published positives are used. There is still no measured assay negative-control endpoint in these Visium files. [Donor-level results](../spatial_benchmark/results/dlpfc_marker_audit_expanded/by_donor.csv) · [Marker ranks](../spatial_benchmark/results/dlpfc_marker_audit_expanded/marker_ranks.csv)

```bash
python scripts/audit_dlpfc_markers.py --ranks results/refit_donor_audit --data /path/to/local/h5ad --reference configs/dlpfc_marker_reference_expanded.json --out results/new_expanded_marker_audit
```

See the [real-tissue Moran ablation](real-moran-ablation.md) for the one- versus two-dispersion and fixed- versus refitted comparisons on DLPFC and seqFISH.
