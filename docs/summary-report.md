# Spatially variable gene benchmark

The [follow-up optimization](svg-optimization.md) tests a depth-adjusted Moran score with a refitted count-model null. It improves recovery on held-out overall-SVG simulations and leaves real-tissue accuracy open. The report below describes the original benchmark.

The project asks whether combining spatially variable gene (SVG) detectors finds more true SVGs at a comparable false-discovery rate. The completed experiments show a precision–recall trade-off for the domain-marker pilot and stronger real-section agreement for Moran’s I than for the prototype overall-SVG ensemble. **A gain in true SVG recovery remains unestablished.**

## Experimental design

| Study | Target | Design | Evidence |
|---|---|---|---|
| Domain-marker simulation | Genes associated with inferred tissue domains | Six held-out signal tissues with layers or blobs and four all-null tissues. Compare same-count baselines, a single count split plus spatial gate, and the repeated combined pipeline at full and 25% depth. | Known truth for precision and recall. All-null calls measure false calls under the simulated nuisance conditions. |
| Overall-SVG scoring | Genes with spatial variation anywhere in a section | Score eight measured inputs across Visium, MERFISH, seqFISH and Slide-seqV2 with a fixed rank ensemble. Compare component methods on shared eligible genes. | Cross-section overlap where pairs exist and top-list stability under location subsampling. |
| DLPFC domain benchmark | Domain recovery and downstream domain-marker reliability | Compare CPU clustering with a profile that adds GraphST, STAGATE and SpaGCN. Use the same sections, seeds, gene cap and perturbation settings. | Manual-layer agreement, slice-calibrated null calls, spike-in recovery, adjacent-section overlap, depth/spot sensitivity and descriptive overall-SVG calls. |

The domain pipeline learns regions on one count split, tests markers on the held-out counts and screens for spatial evidence. The repeated version also reports gene selection frequencies and uncertainty in inferred domains. The overall-SVG prototype instead aggregates graph and kernel ranks without learning regions. The proposed jointly calibrated family-level test is a separate future experiment.

## Results with known truth

| Domain pipeline | Mean false calls per all-null tissue | Full-depth precision / recall | 25% depth precision / recall |
|---|---:|---:|---:|
| Kang-style strict | 22.8 | 1.00 / 0.26 | 1.00 / 0.02 |
| Kang-style liberal | 107.8 | 0.90 / 0.85 | 0.73 / 0.48 |
| Same-data stability | 79.2 | 1.00 / 0.80 | 0.99 / 0.41 |
| Single split + gate | 0 | 1.00 / 0.55 | 1.00 / 0.32 |
| Combined | 0 | 1.00 / 0.58 | 1.00 / 0.30 |

Combined raised reported precision relative to Kang-style liberal at both depths while recovering fewer true genes. Both gated approaches made zero calls across the four null tissues. Combined gained three recall points over a single split at full depth and lost two at quarter depth. This small, reversing difference leaves the benefit of repeated combination unresolved. The Kang-style implementations approximate the published workflow. [Simulation design and raw results](../spatial_benchmark/FRAMEWORK.md)

The saved gate ablation isolates one part of that trade-off. Adding the gate after a single split cut mean all-null calls from 37 to zero and reduced full-depth recall from 64.5% to 54.9%. For Combined, adding the gate cut mean all-null calls from 8.75 to zero and lowered full-depth recall from 70.6% to 58.3%. Some precision values round to `1.00`. [Ablation data](../spatial_benchmark/results/combined/ablation.csv)

## Results on measured tissue

Moran’s I had higher matched top-list overlap than the fixed rank ensemble in all seven available section-pair comparisons. For example, the adjacent Visium sections 151673 and 151674 shared 84 of 100 candidates with Moran’s I and 76 of 100 with the ensemble. These pairs reuse sections, and the MERFISH pair comes from one animal. Overlap measures agreement. Accuracy requires known truth or independent validation. [Real-data predictions and ablation](../spatial_benchmark/results/transfer_predictions/README.md)

## GPU experiment

GraphST and STAGATE are CUDA-capable domain callers in this wrapper. The SpaGCN wrapper uses its existing CPU execution path. The two-section comparison is a same-donor pilot. The optional callers enter the domain comparison and may enter the consensus used for the main marker lists. The null, spike-in and perturbation experiments deliberately use two CPU callers to keep the runtime bounded. The principal overall-SVG benchmark still needs known-truth tests for gradients, sharp boundaries and focal patches at comparable false-discovery rates. [GPU configuration](../spatial_benchmark/configs/real_gpu_quick.json)

The CUDA arm awaits a GPU runtime. This workstation has no CUDA device. The CPU arm uses the same profile with the three optional callers disabled. The runner has a CUDA check so an unavailable device or missing caller cannot silently pass as a GPU result.

## DLPFC CPU comparator

The two input files and software versions are recorded in the [run provenance](../spatial_benchmark/results/dlpfc_cpu_comparator/provenance.json). Once cached, the benchmark executes locally. Both sections come from the same donor, and only spots with manual layer labels enter the domain benchmark.

| Endpoint | Section 151673 | Section 151674 |
|---|---:|---:|
| Layer agreement, best single CPU caller (adjusted Rand index) | 0.239 | 0.320 |
| Layer agreement, majority vote | 0.220 | 0.252 |
| Layer agreement, pruned domain consensus | 0.205 | 0.307 |
| Null calls, strict same-data domain rule | 0 | 0 |
| Null calls, liberal same-data domain rule | 131 | 156 |
| Null calls, same-data domain stability | 51 | 98 |
| Null calls, Combined domain markers | 0 | 0 |
| Null calls, prototype overall-SVG ACAT | 3,216 | 2,469 |
| Null calls, prototype overall-SVG ACAT with split and stability | 719 | 424 |

A single CPU caller had the highest layer agreement in each section. On one synthetic null draw per section, Combined and the strict baseline made zero domain-marker calls. The prototype overall-SVG ACAT called 41–54% of the 6,000 null genes per section. Splitting and stability reduced those counts, although hundreds of false calls remained. This flags calibration problems under the fitted slice nuisance model. [151673 null results](../spatial_benchmark/results/dlpfc_cpu_comparator/151673/r2_null.json) · [151674 null results](../spatial_benchmark/results/dlpfc_cpu_comparator/151674/r2_null.json)

| Spike-in marker endpoint | Section 151673 | Section 151674 |
|---|---:|---:|
| Combined recall | 60/150 (40.0%) | 51/150 (34.0%) |
| Liberal same-data recall | 77/150 (51.3%) | 84/150 (56.0%) |
| Combined calls among presumed-null genes | 2.7% | 2.7% |
| Liberal same-data calls among presumed-null genes | 11.0% | 14.5% |

Combined recovered fewer implanted markers and called fewer presumed-null genes in both sections. It recovered only 8.9% of 1.5-fold spikes in each section, rising to 83.0% and 66.7% for 3-fold spikes. The presumed-null genes were selected from measured tissue, so the reported rate describes that control set. [151673 spike-ins](../spatial_benchmark/results/dlpfc_cpu_comparator/151673/r3_spikein.csv) · [151674 spike-ins](../spatial_benchmark/results/dlpfc_cpu_comparator/151674/r3_spikein.csv)

At 25% depth, Combined retained more overlap with its own full-depth list than the Kang-style strict baseline in both sections (Jaccard 0.297 versus 0.107 and 0.266 versus 0.183). When 40% of spots were dropped, Combined had lower overlap in 151673 and higher overlap in 151674. List overlap also depends on how many genes each method calls. [151673 perturbations](../spatial_benchmark/results/dlpfc_cpu_comparator/151673/r5_perturb.csv) · [151674 perturbations](../spatial_benchmark/results/dlpfc_cpu_comparator/151674/r5_perturb.csv)

Across the adjacent sections, Combined’s domain-marker lists had Jaccard overlap of 0.600, versus 0.510 for Kang-style strict and 0.631 for SplitStab strict. The overall-SVG ACAT prototype reached 0.803 while calling roughly 4,800–4,900 of the shared eligible genes. Its large lists and false calls on the synthetic null illustrate why overlap alone cannot validate an SVG caller. [Pairwise overlap](../spatial_benchmark/results/dlpfc_cpu_comparator/r4_replication.csv) · [Complete CPU benchmark report](../spatial_benchmark/results/dlpfc_cpu_comparator/report.html)
