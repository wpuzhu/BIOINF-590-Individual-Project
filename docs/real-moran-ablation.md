# Dispersion and null refitting on real tissue

We ran the same two-by-two ablation used in the controlled simulations on measured tissue. Every method used a depth offset and a six-neighbor Moran-style score. The first factor is one dispersion per gene versus separate dispersions for spots below and above median depth. The second factor is scoring simulated counts using the original fitted model versus refitting parameters for each draw. For each dispersion model, fixed and refitted calibration used the same synthetic matrices and observed statistic.

We distinguish two endpoints. Top-50 and top-100 marker recovery measures the usefulness of the observed ranking at a fixed budget. The two calibration variants share that ranking exactly. Gene-list size, overlap, and marker recovery at nominal 10% BH capture differences in calling. With 199 draws, the p-value floor is 0.005. These real-tissue results lack a complete truth set, so the nominal threshold describes the procedure and the observed call counts cannot estimate realized FDR.

## Inputs and reference panels

- **DLPFC Visium.** Six sections from three human donors, with a shared panel of 5,913 eligible genes. Score all genes before applying BH once per tissue and variant. The primary expanded published reference contains 12 cortical and white-matter markers, 11 of which are eligible in every section. [Earlier marker audit](real-data-results.md)
- **Mouse embryo seqFISH.** Analyze the embryo 1 z2 plane from the measured counts. Exclude cells labeled low quality and zero-library cells, and require detection in at least 5% of retained cells. Whole-panel molecular totals provide exposure. Four positive landmarks are specified from the source paper. Otx2 and Gbx2 mark brain regions, and Foxa1 and Cldn4 mark gut endoderm. The targeted gene panel and single plane limit generalization. [Lohoff et al.](https://www.nature.com/articles/s41587-021-01006-2)

## DLPFC ranking results

The one- and two-dispersion rankings both recovered **21/66** published marker–section hits at top 50 and **36/66** at top 100. At top 50, stratification exchanged one marker hit between the two sections of donor 1. The other four sections tied on marker counts, and all six sections tied at top 100. Fixed and refitted calibration use the same ranking within each dispersion model.

| Section | One dispersion, top 50 / 100 | Two strata, top 50 / 100 |
|---|---:|---:|
| 151507 | 2 / 7 | 3 / 7 |
| 151508 | 4 / 7 | 3 / 7 |
| 151669 | 5 / 8 | 5 / 8 |
| 151670 | 6 / 9 | 6 / 9 |
| 151673 | 2 / 3 | 2 / 3 |
| 151674 | 2 / 2 | 2 / 2 |

### DLPFC calling results

| Dispersion model | Null calibration | Total gene–section calls at nominal 10% BH | Published marker–section hits |
|---|---|---:|---:|
| One dispersion | Fixed fit | 7,213 | 63/66 |
| One dispersion | Refit | 7,332 | 63/66 |
| Two depth strata | Fixed fit | 7,154 | 63/66 |
| Two depth strata | Refit | 7,300 | 63/66 |

Refitting produced 119 additional calls net with one dispersion and 146 with two strata. In each case it recovered the same number of published marker hits. The one- and two-strata fixed fits had similar list sizes, with 6,712 shared gene–section calls, 501 calls unique to one dispersion and 442 unique to two strata. These differences describe candidate membership. The available positive references cannot determine the accuracy of the extra calls. The six-section CPU run took approximately 53 minutes with four workers. [Per-section markers and calls](../spatial_benchmark/results/dlpfc_moran_ablation/by_section.csv) · [Call overlap](../spatial_benchmark/results/dlpfc_moran_ablation/call_overlap.csv) · [Run design](../spatial_benchmark/results/dlpfc_moran_ablation/design.json)

## Mouse seqFISH results

All four variants recovered **2/4** published landmarks at top 50 and **3/4** at top 100. Each called all **351** eligible genes at nominal 10% BH, including all four markers. Every nominal p-value reached the 0.005 Monte Carlo floor. The one- and two-strata rankings shared 48 of the top 50 and 97 of the top 100 genes. The p-value-based result gives no separation between variants on this targeted panel. It does not validate genome-wide error control. The single plane included 10,129 cells. [Results](../spatial_benchmark/results/seqfish_moran_ablation/summary.csv) · [Input and design](../spatial_benchmark/results/seqfish_moran_ablation/design.json)

## Reproduction

From `spatial_benchmark/` with the CPU benchmark dependencies and the local input H5AD files:

```bash
python scripts/audit_real_moran_ablation.py --data /path/to/dlpfc --out results/new_dlpfc_ablation
python scripts/audit_seqfish_moran_ablation.py --data /path/to/seqfish.h5ad --out results/new_seqfish_ablation
```
