# mfasPCA

Computational materials accompanying the manuscript **Spatial Principal Component Analysis and Moran's I for Multivariate Functional Areal Data**, submitted to *Advances in Data Analysis and Classification*.

The study develops multivariate functional areal spatial principal component analysis (mfasPCA) for joint dimension reduction and bivariate and multivariate functional Moran's I statistics for describing spatial association. The repository contains the simulation study and the application to Polish socioeconomic indicators.

## Repository structure

| Folder | Contents |
| --- | --- |
| [Simulation_Study](Simulation_Study/) | Simulation design, estimation, comparison with STPCA and variable-wise fasPCA, permutation procedures, and reporting for Tables 2–3, Figures 1–2 and Supplementary Tables S1–S22. |
| [Polish_Data_Application](Polish_Data_Application/) | Analysis of 12 indicators across 16 Polish regions from 2002 to 2018, including nine spatial weight constructions, sensitivity analyses, and reporting for Tables 4–5, Figures 3–4 and Supplementary Tables S23–S25. |

Each folder is self-contained for its computational workflow and has its own README, RStudio project, R scripts, R Markdown report and input data. See the respective README for software requirements, settings and output locations. Both workflows were tested using R 4.6.1 on macOS (Apple Silicon); compatibility with other environments is not established.

## Running the analyses

### Simulation study

Open `Simulation_Study/Simulation.Rproj` in RStudio. Source `run_simulation.R` and, after completion, knit `Simulation_Results.Rmd`. The default is a reduced demonstration. The manuscript-scale settings (100 replicates per configuration and 1,999 permutations) are provided in the runner. The simulation generates fresh Monte Carlo samples under the manuscript design, rather than reproducing the original production random-number streams or exact published numerical values. The simulation-specific preliminary score routine sets inverse eigenvalues to zero when retained eigenvalues are at or below 1e-12; this differs from the unmodified reciprocal penalty in the application. Activation in all original R6.1 fits has not been reconfirmed from retained diagnostic records.

[Simulation instructions](Simulation_Study/README.md)

### Polish data application

Open `Polish_Data_Application/Application.Rproj` in RStudio. Source `run_application.R` to analyse the main-text weights (W3 and W8). Select `weights <- 1:9` in the runner for the full supplementary analysis. For a single weight, set the weight in `Polish_Results.Rmd` and knit the document. The full analysis uses 9,999 permutations and seed 7380.

The original supplied distance entries are preserved, including one asymmetric pair; the W3 and W6 radii use lower-triangular distances. The supplied shapefile lacks verified projection information, so the map in Figure 4 is generated as a native-coordinate preview.

[Application instructions](Polish_Data_Application/README.md)

## Citation and data attribution

Please cite the accompanying manuscript when referring to these methods or computational materials. The Polish data are those analysed by Krzyśko et al. (2024), *Spatio-temporal principal component analysis*. Attribution for the adapted estimation routines and geographical inputs is retained in the respective folders.

These materials are intended for private research collaboration and peer review. Further distribution is subject to the applicable code licences and data-sharing permissions. Generated results are not included in this repository.
