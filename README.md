# Perturbational Architecture of the Drosophila Connectome

## Objective

This repository studies degeneracy in the *Drosophila* connectome: distinct neuron types whose perturbation produces nearly identical influence signatures on effector groups.
It:
 *falta decir que otras cosas hace*
- tests whether observed degeneracy exceeds a permutation null (9,999 permutations);
- measures whether degenerate pairs diverge structurally (in/out-neighbour overlap, direct edges);
- relates degeneracy to source breadth;
- simulates lesions of each effector's dominant sources and compares the signal loss against randomly selected sources.

## Usage

1. For the packages: \
*falta explicar como clonar el repositorio
* falta decir que es requisito tener R y RStudio (indicar version de cada uno)
*indicar que se corre desde Rsutio
*respetar el estilo de los numeros de abajo 

  1.1 - Install renv:  ```install.packaged("renv")``` \
  1.2 - Install packages: ```renv::activate()``` and ```renv::restore()```
2. In `scripts/_config.R` change line 4 to number of desired cores that will be used in `scripts/05_com_null.R` and `scripts/07_02del_source.R`. If no change is made it automates to use 1 core.
3. Run script: ```bash run_all.sh```
4. Alternatively run the scripts in order from the repository root:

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
