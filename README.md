# Perturbational Architecture of the Drosophila Connectome

## Clone
To clone tun the next code on terminal
```bash
git clone https://github.com/Pablo-JiFe/dm_perturbome_degn.git
```
Move to the directory 
```bash
cd ./dm_perturbome_degn
```
## Dependencies
R version > 4.5.0
Rstudio not required but preffered to mdoify the number of cores to be used in scripts/_config.R  

## Perturbational Architecture of the Drosophila Connectome

Whole-CNS in silico perturbation analysis on the MaleCNS connectome. Each annotated cell-type unit is perturbed once and its downstream influence is summarized across biologically annotated effector channels.

The main object is


```math
P_{i,g} = \text{indirect influence of perturbing unit } g \text{ on effector group } i.
```

The analysis is deliberately unsigned. The connectome provides synaptic weights, but transmitter sign is not sufficiently reliable for all relevant cell classes to make a signed model the primary analysis.

## Paper question

Does the adult fly CNS contain a limited repertoire of perturbation-response programs, such that anatomically distinct cell types can produce similar downstream effector profiles, and do certain units excert higher influence over the perturbome?

## Prespecified analyses

- **H1 — specialist/generalist axis.** Normalized Shannon breadth and Hill q=2 effective output count; superclass differences are tested with Kruskal-Wallis, epsilon-squared, and BH-adjusted pairwise Wilcoxon tests.
- **H2 — degeneracy.** For every active unit, identify its nearest perturbational neighbour after excluding all units of the same annotated type. A matched nearest-neighbour permutation null repeats the same search after shuffling effector channels across perturbations; functional similarity is also compared with structural overlap (in/out-neighbour Jaccard), direct connectivity, superclass identity, and multivariate topology distance.
- **H3 — high influence units.** Identify for each effector group the source unit that excerts the highest proportion of influence over said effector and test wether zeroing out the influence of the selected source units has a higher change in the perturbome than randomly selected units.


## Primary model

```math
(I - \tilde{W})^{-1}\delta = X
```

with `W[target, source]` built from synapse counts normalized by total input to the postsynaptic unit. Neuron-pair edges below the synapse threshold are removed **before** aggregation to cell-type units.

The main result uses:

- neuron-pair synapse threshold: **5**;
- spectral radius after rescaling: **0.90**;
- output taxonomy: **fine effector groups**.

`rho = 0.90` is used as the primary operating point because it allows multi-hop propagation without placing the linear system as close to the critical boundary as `rho = 0.99`. The pipeline does not rely on this choice: `06_sensitivity.R` explicitly repeats the analysis across `rho = 0.50, 0.70, 0.90, 0.95, 0.99`. `10_1_rho_grid.R` to `10_3_supplementary_3.R` check the choice on a finer grid (`rho = 0.50` to `0.99`, every `0.01`): the order of effector groups is stable up to a breakpoint at `rho = 0.90` (95% bootstrap CI 0.885–0.915) and changes quickly above it (Supplementary Figure 3).

The principal matrix is indirect influence:

```math
P_{indirect} = X - \delta
```

Subtracting $$\delta$$ removes the direct self-stimulation term for effector units.

## Complete workflow

For the packages:
falta decir que es requisito tener R y RStudio (indicar version de cada uno) *indicar que se corre desde Rsutio *respetar el estilo de los numeros de abajo

```text
00_sanity.R (fail-fast core algebra/name checks)
    |
    v
00_download.R
    |
    v
raw MaleCNS annotations + weighted neuron graph
    |
    v
01_prepare.R
    |-- body_to_unit.parquet
    |-- unit_meta.parquet
    |-- effector_membership.parquet
    `-- type_edges.parquet
             |
             v
02_perturbome.R
    |-- perturbome_raw.parquet
    |-- perturbome_indirect.parquet
    `-- model_qc.tsv
             |
             |                       
             v                       
03_metrics.R                 
H1/H2                   
PCA + parallel null          
breadth tests                
nearest distinct type
             |
             v
04_topology.R
H2
in and out jaccard
search of a direct connection
             |
             v
05_comp_null.R
H2
Degeneracy null model
             |
             v
06_sensitivity.R
rho sweep
synapse-threshold sweep
output-taxonomy sweep
             |
             v
H3: Deafferentation
  |-- 07_1_sources_to_del.R
    |-- Identifiaction of high impact units
  |-- 07_2_del_source.R
    |-- Deafferentation of high impat and random units
  |-- 07_3_del_source_res.R
    |-- Wilcox test comparing loss between conditions
    |-- Separating high impact units based on maximum distance ratio of accumulated median loss
             |
             v
08_figures.R
paper-facing figures
             |
             v
09_summary.R
paper_evidence.tsv
             |
             v
Choice of rho: breakpoint of the effector order (Supplementary Figure 3)
  |-- 10_1_rho_grid.R
    |-- Perturbome at rho = 0.50 to 0.99 (every 0.01)
    |-- Effective number of units feeding each effector group
  |-- 10_2_rho_breakpoint.R
    |-- 1 - Spearman of the effector order between pairs of rho values
    |-- Segmented regression of the consecutive change; bootstrap of the breakpoint over effector groups
  |-- 10_3_supplementary_3.R
    |-- plots/supplementary_3
```

## Run
```bash
bash run_all.sh
```
To select number of cores to be used for 05_comp_null.R, 07_2_del_source.R and 10_1_rho_grid.R modify scripts/_config.R in line 4, the default is 1 core.

For a quicker dry run of the parallel/permutation pieces only, without changing committed defaults:

```bash
HORN_PERMUTATIONS=20 DEGENERACY_PERMUTATIONS=19 DN_PERMUTATIONS=100 ./run_all.sh
```
## Main outputs

### Graph and perturbome

- `data/derived/body_to_unit.parquet`
- `data/derived/unit_meta.parquet`
- `data/derived/effector_membership.parquet`
- `data/derived/type_edges.parquet`
- `results/perturbome_raw.parquet`
- `results/perturbome_indirect.parquet`
- `results/model_qc.tsv`

### H1

- `results/perturbome_metrics.tsv`
- `results/breadth_by_superclass.tsv`
- `results/breadth_superclass_test.tsv`
- `results/breadth_superclass_pairwise.tsv`

### H2

- `results/degeneracy_pairs.tsv`
- `results/degeneracy_summary.tsv`
- `results/degeneracy_null_9999.tsv`
- `results/degeneracy_null_summary_9999.tsv`
- `results/degeneracy_structural.tsv`
- `results/degeneracy_structural_summary.tsv`

### H3

- `./results/summary_deaffer.tsv`

### Robustness

- `results/sensitivity/model_sensitivity.tsv`
- `data/derived/sensitivity/type_edges_min*.parquet`
- `results/rho_grid/feeding_units_rho_*.rds` (one per rho; lets a stopped `10_1_rho_grid.R` resume)
- `results/rho_grid_feeding_units.rds`
- `results/rho_breakpoint.rds`
- `results/rho_breakpoint.tsv`

### Consolidated evidence

- `results/paper_evidence.tsv`

## Figures
### H1 / H2
- `plots/figure_1.pdf` / `plots/figure_1.jpeg`
### H3
- `plots/figure_2.pdf` / `plots/figure_2.jpeg`
-  `plots/supplementary_4.pdf` / `plots/supplementary_4.jpeg`
### Sensitivity
- `plots/supplementary_1.pdf` / `plots/supplementary_1.jpeg`
-  `plots/supplementary_2.pdf` / `plots/supplementary_2.jpeg`
-  `plots/supplementary_3.pdf` / `plots/supplementary_3.jpeg`


## Important interpretation rules

1. **Pattern and magnitude are separate.** PCA, UMAP, breadth and cosine similarity use L1-normalized signatures. `total_indirect_influence` is analyzed separately.
2. **Zero-response units stay in the atlas/QC but do not receive fake breadth or Hill-number values.** Those fields are `NA` for inactive perturbations.
3. **Degeneracy means distinct annotated types.** Same-type units split by neuromere/nerve are excluded from the nearest-neighbour claim.
4. **Deafferentation is done over the already normalized and scaled W and no renormalization is done**
5. **The near-critical regime is a sensitivity condition, not the only model.** `rho = 0.99` is retained explicitly so saturation/mixing can be seen rather than hidden.
6. **No automatic GO decision is encoded.** `paper_evidence.tsv` exposes the quantities needed to decide after the full v2 run.


## References / provenance

- MaleCNS official download: https://male-cns.janelia.org/download/
- Berg et al. (2026), complete male CNS connectome.
- Bates et al. (2026), connectome influence framework.
- Cande et al. (2018), *Optogenetic dissection of descending behavioral control in Drosophila*, eLife.
- Namiki et al. (2018), *The functional organization of descending sensory-motor pathways in Drosophila*, eLife.
