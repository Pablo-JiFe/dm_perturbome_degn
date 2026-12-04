# Perturbational Architecture of the Drosophila Connectome

## Objective

This repository studies degeneracy in the *Drosophila* connectome: distinct neuron types
whose perturbation produces nearly identical influence signatures on effector groups.
It:

- tests whether observed degeneracy exceeds a permutation null (9,999 permutations);
- measures whether degenerate pairs diverge structurally (in/out-neighbour overlap, direct edges);
- relates degeneracy to source breadth;
- simulates lesions of each effector's dominant sources and compares the signal loss against randomly selected sources.

## Usage

1. Download the data from [Google Drive](https://drive.google.com/drive/folders/1P0_ciMfxqrgvUcjZyk8D2rTOm7uyw8HK?usp=sharing) and place `data/` and `results/` at the repository root.
2. Install the required R packages: arrow, dplyr, tidyr, readr, tibble, purrr, stringr, Matrix, FNN, irlba, uwot, glmnet, igraph, foreach, doParallel, effectsize, ggplot2, ggpubr (≥ 1.0.0), ggrepel, ggalluvial, ggnewscale, cowplot, patchwork, circlize, paletteer, scales, forcats.
3. Run the scripts in order from the repository root:

   | Script | What it does |
   |---|---|
   | `01_neighbor_same_effector.R` | Finds degenerate pairs → `results/degeneracy_pairs.tsv` |
   | `02_sources_to_del.R` | Finds each effector's dominant sources → `results/source_to_del*.RDS` |
   | `03_del_source.R` | Simulates lesions (parallel, 140 runs) |
   | `04_del_source_res.R` | Summarises losses and finds the elbow threshold → Supplementary 4 |
   | `05_comp_null.R` | Builds the permutation null (`DEGENERACY_PERMUTATIONS=9999`) |
   | `06_figures.R` | Draws Figures 1–2 and Supplementary 1–2 |

Figures are saved to `plots/`.
Shared plot styling lives in `scripts/_img_config.R`.