# Polish application of mfasPCA

Companion code for *Spatial Principal Component Analysis and Moran's I for Multivariate Functional Areal Data*. The analysis concerns 12 socioeconomic indicators observed in 16 Polish regions from 2002 to 2018. It compares multivariate functional areal spatial principal component analysis (mfasPCA), spatio-temporal PCA (STPCA) and separate univariate functional areal spatial PCA (fasPCA). The data are those analysed by Krzyśko et al. (2024), *Spatio-temporal principal component analysis*.

## 1. Software

Use R and RStudio with Pandoc available for HTML rendering. Install any missing packages from the following list in the R console:

```r
packages <- c("fda", "ggplot2", "ggthemes", "sf", "dplyr", "funData",
              "refund", "MFPCA", "mgcv", "ade4", "knitr", "rmarkdown",
              "ggrepel", "patchwork")
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) install.packages(missing)
```

Packages already installed need not be reinstalled. The optional positive-definite covariance repair in the estimation functions uses `Matrix`; this option is not used in the reported application. The `sf` package is used for the geographical map. PNG figures are saved at 600 dpi, with vector PDF versions when R has Cairo support. The R Markdown report and `Session_Info.txt` record the R and package versions used in each analysis. The saved analysis also records the random-number generator settings.

The application has been executed with 9,999 permutations and seed 7380 for all nine spatial weight constructions under R 4.6.1 on Apple Silicon macOS. The main-text and supplementary numerical summaries reproduce the reported Polish application at the displayed precision. Direct knitting and batch execution have also been checked. The geographical projection of the supplied shapefile remains unverified; the map is therefore exported as a native-coordinate preview. The workflow has not been tested on every operating system or with a clean installation of the dependencies.

## 2. Running the analysis

Extract the application folder, open `Application.Rproj` in RStudio and start with a fresh R session. Keep the input files in `Data/` and run the scripts from the application folder.

### One spatial weight

Open `Polish_Results.Rmd`. The following parameters are at the top of the document:

```yaml
params:
  weight: 3
  n_perm: 9999
  seed: 7380
```

Choose the weight, save the file and click the ordinary **Knit** button. The default is W3. For W8, change `weight` to 8. The report is written to `Results/W3/Polish_Results.html` or `Results/W8/Polish_Results.html`, respectively. The saved YAML parameter, rather than the interactive Knit with Parameters dialog, determines the weight. RStudio may ask for permission to run the custom render command. This command sources `Render_Report.R` and calls `render_polish_report()` to save the HTML in the selected weight folder. Allow it only if you trust the supplied code. No security setting needs to be disabled.

### One or more spatial weights

Open `run_application.R` and choose one of the following assignments:

```r
weights <- c(3L, 8L)  # Main-text weights (default)
# weights <- 3L      # One weight
# weights <- 1:9     # All nine weights
```

Save the script and click **Source**, or enter:

```r
source("run_application.R")
```

If the supporting scripts cannot be found, check `getwd()` and run the script from the application folder.

The runner knits the same report once for each selected weight, in the specified order, and combines the results after all selected reports have completed. It reads `n_perm` and `seed` from the R Markdown file; it does not change the saved YAML weight. No parallel computation is required.

For a preliminary execution check, set `n_perm: 99` in the R Markdown file. Restore `n_perm: 9999` and `seed: 7380` for the reported analysis. A short run checks the workflow only; it is not a reproduction of the full-count permutation results. Running all nine weights, including the sensitivity fits, requires more computation than running one weight.

### Available spatial weights

| Weight | Construction |
|---|---|
| W1 | Standard k-nearest neighbours, k = 4 |
| W2 | Symmetric k-nearest neighbours, k = 4 |
| W3 | Radial distance, radius = mean + sample SD of distances in the lower triangle of the supplied matrix |
| W4 | Power distance, alpha = 2 |
| W5 | Exponential distance, alpha = 2, distances divided by their mean |
| W6 | Double-power distance, k = 3, same radius as W3 |
| W7 | Rook contiguity |
| W8 | Shared-boundary length, row-standardised |
| W9 | Product of inverse distance and shared-boundary length, row-standardised |

The supplied distance entries are retained unchanged, including the asymmetric Lubuskie–Zachodniopomorskie pair. The W3 and W6 radii use the lower triangle via `as.dist()`; the resulting radius is applied to the original entries.

## 3. Analysis settings

Each indicator is rescaled to [1, 7] across regions separately at each observed year. The mfasPCA estimator uses the symmetrised, globally normalised proximity matrix, including for the preliminary reference estimated from spatially weighted observations. The baseline uses smoothing basis setting 15 for reference and second-moment estimation, and retains the smallest preliminary dimension whose positive eigenvalue-mass share exceeds 99%. The stacked preliminary scores are not additionally centred in the spatial eigenanalysis. STPCA uses five Fourier functions per indicator, with coefficients centred across regions before spatial eigenanalysis.

The baseline permutation tests use 9,999 permutations of entire regional score or coefficient rows at significance level 0.05. The mfasPCA and STPCA tests use successive draws following seed 7380. Four alternative mfasPCA fits reuse the baseline mfasPCA permutations: retention thresholds 0.95 and 0.999 with smoothing setting 15, and smoothing settings 12 and 10 with retention threshold 0.99. Omnibus p-values are Holm-adjusted across the two signs; componentwise and complete-tail diagnostics are adjusted within each sign and diagnostic family. Rank diagnostics are subject to numerical eligibility checks. The inference is conditional on fitted-score exchangeability; unavailable diagnostics are not non-rejections.

Functional Moran profiles use only curves empirically centred across regions at each year, with row-standardised weights. The bivariate index relates population density (indicator 1) to neighbouring forestry and logging (indicator 6); the multivariate index uses all 12 indicators. Observed curves are the descriptive reference. Fitted curves use the complete retained preliminary representations. The centring is a diagnostic transformation after fitting, not a modification of the mfasPCA estimator. Moran RMSE describes in-sample agreement over 17 years. Sign-specific spectral shares describe spectral concentration rather than ordinary functional variance explained.

## 4. Saved results

Each selected weight has a separate report, numerical results, tables and figures. The default batch produces:

```text
Results/
  W3/
    Polish_Results.html
    Analysis.rds
    Session_Info.txt
    Tables/
    Figures/
  W8/
    Polish_Results.html
    Analysis.rds
    Session_Info.txt
    Tables/
    Figures/
  Combined/
    W3_W8/
      Combined_Results.html
      Tables/
      Figures/
```

`Analysis.rds` contains the fitted representations, weights, permutation results, numerical summaries and plotting data. The CSV tables and saved results retain the computed values, without rounding them to the manuscript display precision. For each weight, the HTML report includes preliminary dimensions, spectra, inference, sensitivity results, separate fasPCA fits, scores, loadings and centred Moran profiles.

The combined report uses only the selected weights. The main-text and supplementary displays are generated from these results:

| Output | Required weights |
|---|---|
| Tables 4–5: indicator dimensions, loading shares and spectral/permutation summaries | W3, W8 |
| Figure 3: centred bivariate and multivariate Moran profiles | W3, W8 |
| Figure 4: second positive mfasPCA component, map and leading loadings | W8 |
| Table S23: univariate fasPCA spectra | W3, W8 |
| Table S24: additional weight-specific spectral and permutation summaries | W1, W2, W4–W7, W9 |
| Table S25: sensitivity to preliminary retention and smoothing | All nine |

An all-nine-weight run creates `Results/Combined/All_weights/`. The CSVs may arrange columns differently from the typeset article. Partial table selections have the suffix `_selected_weights`. `Coverage.csv` identifies the available displays; `Analysis_Settings.csv` records whether the article settings were used. Supplementary comparisons also have supporting tables, including the complete rank diagnostics, dimension vectors, regional extrema and sign-alignment results.

To combine individually knitted, successfully completed reports without refitting the models, run the following from the application folder:

```r
source("Functional_Moran.R")
source("Reporting.R")
write_manuscript_results(c(3L, 8L))
# write_manuscript_results(1:9)  # When all nine reports are complete
```

Only combine results produced with matching settings. Repeating a weight or combined selection uses the same output folder and filenames. Copy results that you wish to retain before rerunning. If a report fails, its files may be incomplete or left from an earlier run; do not use them as completed results. The runner stops on error.

### Geographic map

The W8 map matches the 16 regions by name. The supplied shapefile lacks its projection file (`Regions_PL.prj`). Without it, Figure 4 is a native-coordinate preview labelled `CRS_UNVERIFIED`, not a publication-ready map. The original projection file should be placed in `Data/` if available; no coordinate reference system is inferred. `Map_CRS.txt` identifies the map currently produced. Any earlier preview may remain in the output folder after a later run.

## 5. Files and data

| File | Purpose |
|---|---|
| `Application.Rproj` | RStudio project |
| `Polish_Results.Rmd` | Analysis and HTML report for one weight |
| `run_application.R` | Optional runner for selected weights |
| `Render_Report.R` | Common report-rendering function |
| `Functions.R` | mfasPCA and preliminary functional estimation |
| `STPCA.R` | Data rescaling and Fourier-based comparator |
| `Spatial_Weights.R` | Nine spatial weight constructions |
| `Permutation_Tests.R` | Fixed-representation eigenvalue permutation tests |
| `Functional_Moran.R` | Centred Moran profiles and RMSE |
| `Components.R` | Spatial spectra, scores and loading shares |
| `Sensitivity.R` | Alternative preliminary fitting settings |
| `Reporting.R` | Table and figure exports and combined results |
| `Data/data_PL.RData` | Observed indicator matrices |
| `Data/dist_PL.RData` | Interregional distance matrix |
| `Data/boundary_PL.RData` | Shared-boundary matrix |
| `Data/Regions_PL.shp`, `.shx`, `.dbf` | Regional polygon geometry, index and attributes |

Generated results and local RStudio session files are excluded from version control. The original input files should be retained unchanged. Data attribution and code and data redistribution permissions must be confirmed before public release.
