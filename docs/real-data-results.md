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
