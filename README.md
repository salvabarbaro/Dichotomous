# Replication files: Quasi-dichotomous preferences

Replication material for

> Barbaro, S., Kurella, A.-S.: *Dichotomous Preferences: Concepts, Measurement, and Evidence*. Social Choice and Welfare, (2027: conditionally accepted). [DOI: tba]

All analyses are implemented in R. The scripts reproduce the tables and figures of the main text and the Supplementary Materials.

## Repository structure

| File | Content |
|---|---|
| `RF_CSES.R` | Cluster analysis of the CSES rating data (Sections 4–5): optimal number of clusters per respondent, share of quasi-dichotomous preferences by election, macro- and micro-level regressions (Tables 3–5, Figures 2–3). |
| `RF_France22.R` | Experimental dataset *France22* (Section 6): compatible ranking ballots, concordance between observed and cluster-derived approval decisions, chance-corrected agreement (Cohen's κ), mixed-effects model on approval-set size (Tables 6–7, Figure 5, Supplementary Section on κ). |
| `RF_Grenoble.R` | Experimental dataset *Grenoble* (Section 6 and Supplementary Materials). |
| `RF_Graz.R` | Experimental dataset *Graz* (Section 6 and Supplementary Materials). |
| `RC_PAM.R` | Robustness check (Supplementary Materials): the CSES analysis with partitioning around medoids (PAM) in place of *k*-means. |
| `SanityCheck.R` | Random benchmark (Table 4): share of quasi-dichotomous preferences that the classification procedure yields for independently and uniformly drawn ratings, for 6 to 9 parties. |
| `DATA/` | Input data and intermediate results. |
| `AUX/` | Auxiliary files (figures, tables, previous R codes). |

Each script is self-contained and can be run independently. Paths are relative to the repository root, so set the working directory accordingly (e.g. open the `.Rproj` or run `setwd()` on the repository folder).

## Software

The scripts were tested with R 4.6.2 (2026-10-29, "Diversified Portfolio") on Linux (Tuxedo OS). Required packages are loaded at the top of each script; the main dependencies are `dplyr`, `tidyr`, `cluster`, `factoextra`, `ggplot2`, `lme4`, `marginaleffects`, `modelsummary`, `future` and `future.apply`.

## Run time and parallelisation

* `RF_CSES.R` takes about 12 minutes with 18 cores and about one hour without parallelisation. All other scripts run in under 5 minutes each.
* **Note for non-Linux users.** Parallel sections use process forking (`parallel::mclapply`, `mc.cores`), which is available on Linux and macOS but not on Windows. Windows users should either set `mc.cores = 1` (sequential execution) or replace the `mclapply()` calls by `parallel::parLapply()` with a PSOCK cluster, or by `future.apply::future_lapply()` with `future::plan(multisession)`. Adjust the number of cores (`nb.cores`, `mc.cores`) to your machine in any case.

## Data

* **CSES.** The Comparative Study of Electoral Systems, Integrated Module Dataset (IMD), version of 27 February 2024 (https://doi.org/10.7804/cses.imd.2024-02-27). [State whether the file is included in `DATA/` or has to be downloaded from the CSES website.]
* **France22.** Voter Autrement 2022 online experiment (Delemazure and Bouveret 2024, https://doi.org/10.5281/ZENODO.10568798).
* **Grenoble.** Voter Autrement 2017 in-situ experiment (Bouveret et al. 2019, https://doi.org/10.5281/zenodo.3548303).
* **Graz.** Data from the 2019 Austrian regional election experiment, kindly provided by Christian Klamler (Darmann and Klamler 2023). 

## Licence

See `LICENSE`.

## Contact

Salvatore Barbaro, Johannes-Gutenberg University Mainz, sbarbaro@uni-mainz.de

