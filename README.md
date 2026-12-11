# mgsim

Code and minimal data for **"epizootic: an R package for simulating wildlife disease across landscapes, seasons and life stages"**. The case study is a spatially explicit, process-explicit model of the spread of *Mycoplasma gallisepticum* (MG) in house finches across North America, 1940–2016, calibrated with pattern-oriented modeling (approximate Bayesian computation, ABC).

Some scripts in the repository were written for an HPC cluster and use absolute paths from that system; reviewers can read everything and re-run the analysis stages that use `Data_minimal/`.

## Where to start

| If you want to see… | Open |
|---|---|
| The final calibration (round 2c) and its results | `Scripts/round2c_analysis.qmd` (and rendered `.html`) |
| The final calibration (round 3a) and its results | `Scripts/round3a_analysis.qmd` |
| How round 1 fed the round 2c priors | `Scripts/round1_analysis.qmd` (section 3c) |
| How parameter priors were built | `Scripts/priors.qmd` |
| Habitat suitability and breeding season inputs | `Scripts/sdm_native_invasive.qmd`, `Scripts/phenology.qmd` |
| The urbanization counterfactual (Figure 5) | `Scripts/urbanization_analysis.qmd`, `Scripts/urbanization_counterfactual.R` |
| All manuscript figures | `Scripts/figures.R` (outputs in `Visualizations/`) |

## Which modeling rounds were used

**Only rounds 2c and 3a produced the results reported in the manuscript.** Round 1 was used to build the round 2c priors. Everything else is retained for transparency but was a dead end or a failed run.

| Round | Status | Files (note the naming) |
|---|---|---|
| 1 | Used to build round 2c priors | `simulation_round1.R`, `round1_validation.qmd`, `round1_analysis.qmd` |
| **2c** | **Final** | `simulation_round2b.r`, `round2b_priors.R`, `round2b_validation.R`, `Data_minimal/Input/sample_data_round2b.csv` (older file labels), `round2c_analysis.qmd`, `Data_minimal/Validation/round2c_*_metrics.csv` |
| **3a** | **Final** | `simulation_round3a.R`, `round3a_priors.R`, `round3a_validation.R`, `round3a_analysis.qmd`, `Data_minimal/Validation/round3a_*_metrics.csv` |
| 2a, 2d, 2e, 3b | Not used (dead ends or failed runs) | `*round2a*`, `*round2d*`, `*round2e*`, `*round3b*` |

Note: the files labeled `round2b` for simulation, priors, validation and sample data are the round 2c run. `round2b_analysis.qmd` is an earlier, unused analysis.

## Pipeline

1. **Inputs** (`Scripts/sdm_native_invasive.qmd`, `phenology.qmd`, `calculate_bioclim.R`, `initial_abundance_code.R`, `urbanization_*`): habitat suitability, breeding season length, native range, dispersal and distance matrices.
2. **Priors** (`priors.qmd`, `round*_priors.R`): parameter priors from the literature and field data. Sample tables for each round are in `Data_minimal/Input/sample_data_round*.csv`.
3. **Simulation** (`simulation_round*.R`): runs the `epizootic` model on the landscape (daily disease step in `daily_disease_simulator.cpp`). Run on an HPC cluster via PBS scripts in `Scripts/hpc_job_scripts/`; file-transfer lists are in `Scripts/Globus/`.
4. **Validation** (`round*_validation.R`, `validation_metric_functions.R`, `validated_ensemble_metrics.R`): scores each simulation against observed MG and house finch patterns. Outputs are `Data_minimal/Validation/*_metrics.csv`.
5. **Calibration** (`round*_analysis.qmd`, `abc_helpers.R`): ABC with the validation metrics to obtain posteriors.
6. **Figures and counterfactual** (`figures.R`, `urbanization_counterfactual.R`, `animate_sim.R`).

## Other scripts

| File | Purpose |
|---|---|
| `abc_helpers.R`, `pp_check.R`, `posterior_comparisons.R`, `posterior_predictive_*.R` | ABC helpers, posterior checks and posterior predictive simulations |
| `convenience_functions.R`, `raster_to_qs.R` | Shared helpers; raster-to-`qs` conversion of simulation output |
| `GRIWM.r` | Estimates first-arrival dates from sighting records (check against methods text) |
| `metarange.qmd` | Test of combining `epizootic` with the `metaRange` package |
| `aspatial_sims/` | Aspatial SIRI model used to explore parameters |
| `Exploration/` | Exploratory analyses of the observation data sets (BBS, CBC, eBird, FeederWatch, GBIF, etc.) |
| `deprecated/`, `test_simulation.*`, `preliminary_results_report.*`, `validation_debug.R` | Superseded or debugging material, not used for results |

## Data

`Data_minimal/` holds the files needed to reproduce the calibration and figures: `Input/` (spatial inputs, sample tables) and `Validation/` (observed patterns and per-round validation metrics). Raw simulation output (`Data/`) is dozens of gigabytes and is not included. Raw observation data come from public sources described in the manuscript and supplement.

## Software

`mgsim-environment.yml` lists the conda environment used. The model runs with the CRAN package `epizootic` (and `poems`); one analysis (`metarange.qmd`) also uses a modified fork of `metaRange`.

## Notes for reviewers

- Scripts use `here::here()`. Open `mgsim.Rproj` or set the working directory to the repository root.
- Paths pointing to the `Data/` folder refer to raw simulation output that is not included.
