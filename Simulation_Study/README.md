# mfasPCA: simulation study

**Spatial Principal Component Analysis and Moran's I for Multivariate Functional Areal Data**

R code for the simulation study accompanying the manuscript. The repository generates fresh simulation datasets and produces the main simulation tables and figures and supplementary Tables S1–S22. The Polish data application is separate.

## 1. Software requirements

R 4.6.1 is recommended, as it was used to test the simulation and reporting scripts. The simulation script requires R 4.1.0 or later; compatibility with older R and package versions has not been established by these tests.

Install the required packages if they are not already available:

```r
install.packages(c("mgcv", "funData", "fda", "knitr", "rmarkdown"))
```

The optional positive-definite covariance repair uses `Matrix` (normally installed with `mgcv`); the manuscript fits set `makePD = FALSE`.

The R Markdown report also requires Pandoc, normally supplied with RStudio. Check its availability with `rmarkdown::pandoc_available()`. RStudio is convenient but not required.

Local parallel computation uses the standard R `parallel` package. The optional package `RhpcBLASctl` helps limit numerical-library threads:

```r
install.packages("RhpcBLASctl")
```

Without it, the simulation still requests single-threaded numerical libraries through environment variables, but whether these limits take effect depends on the R installation.

### Tested computational environment

Sequential and local parallel simulation, and report generation, have been tested on macOS (Apple Silicon, `aarch64-apple-darwin23`). The principal software and package versions recorded were:

| Software/package | Version | Use |
| --- | --- | --- |
| R | 4.6.1 | Simulation and reporting |
| `mgcv` | 1.9-4 | Estimation and smoothing |
| `funData` | 1.3-9 | Functional data representation |
| `fda` | 6.3.0 | Functional data analysis |
| `Matrix` | 1.7-5 | Matrix computations; optional covariance repair |
| `parallel` | 4.6.1 | Local parallel computation |
| `RhpcBLASctl` (optional) | 0.23-42 | Numerical-library thread control |
| `knitr` | 1.52 | Report generation |
| `rmarkdown` | 2.32 | Report generation |
| Pandoc | 3.10 | HTML rendering |
| LAPACK | 3.12.1 | Numerical linear algebra |

The main simulation session used Apple's Accelerate BLAS; the two parallel workers and the reporting session used R's BLAS (`libRblas.0.dylib`). These versions describe the tested environment rather than strict installation requirements. Numerical results may vary with software versions, operating systems and numerical libraries.

The simulation records session information in `Session_Info.txt`. The reporting session information is saved in `Report_Session_Info.txt` and displayed at the end of the HTML report. Parallel runs also save worker session information in `Worker_Sessions.rds`.

## 2. Running the simulation

1. Open `Simulation.Rproj` in RStudio.
2. Open `run_simulation.R` and review the simulation settings at the top.
3. Click **Source** to run the entire script.

Alternatively, run the following command from the simulation folder in a terminal:

```sh
Rscript run_simulation.R
```

The default settings provide a short demonstration: two Monte Carlo replicates per configuration, 99 permutations per fitted method and dataset, Scenario B and both spatial weight matrices under the larger design (four simulated datasets in total). All five fitting specifications and the variable-wise fasPCA comparison are evaluated on each dataset.

The manuscript-scale settings are provided as commented lines in `run_simulation.R`. To use them, comment out the demonstration settings and uncomment the manuscript settings. This runs 100 replicates per configuration with 1,999 permutations, covering Scenarios A–C, both weights and both spatial designs (1,200 simulated datasets in total). The experimental design and analysis procedures are reproduced using fresh Monte Carlo samples, rather than the original production random-number streams (see Section 5).

**Computation time.** The full study may require substantial computation time and memory, particularly on computers with limited resources. Even a reduced run can take time because several models are fitted to every dataset. Reduce `n_sim`, `n_perm` or the number of selected configurations if necessary. Reducing the replication count decreases Monte Carlo precision; reducing the permutation count gives coarser p-value resolution and can affect rejection and selection decisions. Demonstration runs should not be used as a substitute for the full study. No general runtime estimate is provided, as computation time depends on the settings and hardware.

For a minimal execution check, set `n_sim <- 1L`, `n_perm <- 19L`, `scenarios <- "B"`, `weights <- 3L`, `sizes <- "large"` and `n_workers <- 1L`. With the implemented permutation p-value formula, 19 permutations cannot yield a raw p-value strictly below 0.05. This setting is intended only to check execution.

### Simulation settings

| Setting | Demonstration (default) | Manuscript-scale run | Description |
| --- | --- | --- | --- |
| `n_sim` | `2L` | `100L` | Independent datasets per configuration. |
| `n_perm` | `99L` | `1999L` | Regional-row permutations per fitted method and dataset. |
| `scenarios` | `"B"` | `c("A", "B", "C")` | Selected scenarios. |
| `weights` | `c(3L, 8L)` | `c(3L, 8L)` | Radial-distance (W3) and shared-boundary (W8) weights. |
| `sizes` | `"large"` | `c("large", "small")` | Selected spatial designs. |

The following settings are common to both runs:

| Setting | Value | Description |
| --- | --- | --- |
| `alpha` | `0.05` | Significance level. |
| `seed` | `20261025L` | Master seed for the fresh Monte Carlo draws. |
| `rhoG`, `rhoL` | `0.8`, `-0.8` | SAR parameters for the positive and negative generating regional factors. |
| `n_workers` | Automatic, at most four | Number of local parallel workers. |

Scenarios A, B and C denote interior signals, boundary signals and boundary signals with a common mean, respectively. Their saved identifiers are `A_interior`, `B_boundary` and `D_boundary_mean`. The additional abrupt-switch and spatial spillover scenarios can be selected as D and E (saved identifiers `C_switch` and `E_spillover`).

The larger design (`"large"`) has 94 regions and 101 grid points; the smaller design (`"small"`) has 16 regions and 17 grid points. Select both for the complete supplementary simulation coverage. Other supplied geographical weights can be selected for the larger design using `weights`; only W3 and W8 have the specified smaller geographical design. The standalone boundary and artificial lattice functions in `Spatial_Weights.R` are not exposed as settings in this geographical study. The execution tests described in Section 5 cover the manuscript scenarios and weights only.

### Local parallel computation

The automatic worker setting uses the detected number of physical cores minus two, with a minimum of one and a maximum of four. The actual number of workers is also limited by `n_sim`. If physical cores cannot be detected, the script defaults to one worker. Core detection does not account for available memory. For sequential execution, or if memory is limited, set:

```r
n_workers <- 1L
```

The demonstration settings have been run successfully with one and two workers in the tested environment. For these runs, the saved scientific results agreed exactly across worker counts; execution times differed.

### Fitting specifications

The primary mfasPCA fit uses smoothing basis size 15 and the strict 99% preliminary spectral-mass rule. The two sensitivity fits select the smoothing size by the Bayesian information criterion (BIC) and use either 99% retention or BIC retention. STPCA uses BIC-selected Fourier dimensions or fixed dimensions of 15 (larger design) and 9 (smaller design). The matched fasPCA comparison uses the primary mfasPCA preliminary blocks. The tail-start cap is 20; it does not truncate the complete-tail sums.

## 3. Progress and results

The console shows the current scenario, spatial design, cumulative progress, number of datasets processed and elapsed time. The progress bar updates after each dataset in sequential mode and after each batch in parallel mode. A long fit can therefore leave the bar unchanged for some time.

Each run creates a separate time-stamped folder under `Results/`. The script saves one RDS file per completed configuration, plus `settings.rds` and R session information. Earlier completed configurations remain on disk if a later configuration fails or is interrupted. The script does not automatically resume or combine runs. Errors caught during replicate-level calculations, including a failed matched fasPCA comparison, are saved with the replicate records; the script stops after the current configuration if a failure is detected. Warnings are also recorded.

`settings.rds` records the selected configurations, result filenames, run settings and spatial designs. Each configuration file contains the replicate records, including:

- dataset identifiers, data-generation and method-specific random-number states;
- realised generating factors and the functional grid;
- fitted eigenvalues, preliminary dimensions, selection criteria and evaluation measures;
- full-spectrum permutation decisions, original stopping-selector results and diagnostic availability;
- fitted and oracle functional Moran profiles;
- matched variable-wise fasPCA results and component-budget comparisons.

The large arrays of permuted eigenvalues are not saved. Fitted Moran profiles use the complete preliminary reconstructions; the latent oracle includes the realised nuisance variation but excludes the common mean and measurement noise. Both fitted and oracle curves are centred across regions. For manuscript omnibus results, use the full-spectrum output (`permutation$full$omnibus`), not the original selector's omnibus output. The first replicate in each configuration includes an independent refit check of the preliminary blocks used by fasPCA.

## 4. Generating the manuscript and supplementary results

After the simulation completes, open `Simulation_Results.Rmd` in RStudio and click **Knit**. Alternatively, from the simulation folder run:

```r
rmarkdown::render("Simulation_Results.Rmd")
```

The document reads the most recent run under `Results/`. To choose a particular completed run, use the `run_dir` parameter:

```r
rmarkdown::render("Simulation_Results.Rmd",
                  params = list(run_dir = "Results/run_YYYYMMDD_HHMMSS"))
```

Replace the example folder name with the actual saved run name. The report reads the saved results without repeating model fitting or permutation tests. It does not combine separate runs. If the selected run is incomplete or contains failed replicates, report generation stops; select a completed run instead.

| Output | Required configurations |
| --- | --- |
| Main Tables 2–3 | Larger design |
| Main Figure 1 | Larger design, Scenarios A–C, W3/W8 |
| Main Figure 2 | Larger design, Scenario B, W3/W8 |
| Supplementary Tables S1–S19 | Larger design |
| Supplementary Tables S20–S21 | Smaller design |
| Supplementary Table S22 | Selected designs |

Tables summarise the configurations actually run. The figures use only the selected manuscript scenarios and weights listed above; a subset gives partial figure coverage. Unselected designs or unavailable diagnostics are identified in the report. Unavailable quantities are not treated as zero or as non-rejections. Monte Carlo standard errors are undefined with fewer than two defined replicate-level values; empirical ranges degenerate when only one value is available.

Within the selected run, `Tables/` holds the displayed tables and additional numerical records. `Figures/` holds vector PDFs, high-resolution PNGs where supported, and the numerical figure inputs. Re-knitting replaces the reporting files for that run without altering the simulation RDS files. By default, `Simulation_Results.html` is written beside the R Markdown source.

## 5. Reproducibility

The reviewer runs generate fresh Monte Carlo samples under the same data-generating mechanisms as the manuscript. They are not intended to reproduce the exact production random-number streams or published numerical values. The manuscript-scale settings reproduce the experimental configurations, replication count and permutation count.

The script uses L'Ecuyer–CMRG random-number streams assigned in advance to the design, scenario and replicate, with separate permutation substreams for the five fitted methods. All fitted methods use the same simulated dataset within a replicate. Stream assignments do not depend on the number of workers, the order in which tasks finish or the number of permutations. Selecting a subset of configurations or increasing the replication count retains the streams for the overlapping configurations and replicates. Changing the SAR parameters with the same seed reuses the underlying random draws.

Execution tests covered all 12 manuscript configurations using one replicate and 99 permutations per configuration. All main simulation tables and figures and supplementary Tables S1–S22 were generated. These are reduced execution and reproducibility tests, not a rerun of the full Monte Carlo study. Compatibility across operating systems and clean installations has not been established.

Identical streams do not guarantee identical floating-point results across R versions, package versions or numerical libraries. For reproducibility, retain the selected run folder, which records the settings, random-number states, spatial designs, evaluated results and session information. Retain the corresponding version of the source scripts and geographical inputs as well.

## 6. Files

| File | Contents |
| --- | --- |
| `run_simulation.R` | Simulation settings, local execution and result saving. |
| `Functions.R` | Spatial-functional estimation functions extracted from the original simulation helper. |
| `Spatial_Weights.R` | Spatial designs, region ordering and weight transformations. |
| `Simulation_Design_and_Fitting.R` | Data generation and model fitting. |
| `Permutation_Tests.R` | Fixed-representation permutation tests and the original stopping selector. |
| `Evaluation.R` | Recovery, loading accuracy, localisation, spectral summaries, functional Moran profiles and variable-wise fasPCA. |
| `Reporting.R` | Numerical summaries and publication figures from the saved simulation results. |
| `Simulation_Results.Rmd` | Main and supplementary simulation report. |
| `Simulation.Rproj` | RStudio project. |
| `Data/` | Supplied French spatial inputs, including the original matrices and fixed 16-region subset. |
| `README.md` | Instructions and computational environment. |

The geographical inputs use the French departmental layout and Lambert-93 projected coordinates. The two standalone boundary matrices are separate original designs and are not substituted for W8. The estimation functions retain their methodological attribution in `Functions.R`.

## 7. Citation and data attribution

Please cite the accompanying manuscript, *Spatial Principal Component Analysis and Moran's I for Multivariate Functional Areal Data*, when using this code. Code attribution is retained in the estimation functions. The analytical generating-factor diagnostic follows Cliff and Ord (1981), as cited in the manuscript Supplement:

Cliff, A. D. and Ord, J. K. (1981). *Spatial Processes: Models & Applications*. Pion, London.
