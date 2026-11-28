# Run the Polish application for one or more spatial weights.
# Open Application.Rproj and source this script from the application folder.

# Spatial weights:
# 1: Standard k-nearest neighbours (k = 4)
# 2: Symmetric k-nearest neighbours (k = 4)
# 3: Radial distance (mean + sample SD of lower-triangular distances)
# 4: Power distance (alpha = 2)
# 5: Exponential distance (alpha = 2, distances scaled by their mean)
# 6: Double-power distance (k = 3, same radius as W3)
# 7: Rook contiguity
# 8: Shared-boundary length (row-standardised)
# 9: Combined inverse-distance and shared-boundary weights (row-standardised)

weights <- c(3L, 8L)  # Main-text weights
# weights <- 3L       # One weight
# weights <- 1:9      # All nine weights, including supplementary results

# Edit n_perm and seed in Polish_Results.Rmd if needed.
# The article uses 9,999 permutations and seed 7380.
if (!is.numeric(weights) || is.complex(weights) || !length(weights) ||
    any(!is.finite(weights)) || any(!weights %in% 1:9))
  stop("Choose spatial weights from 1 to 9.")
weights <- unique(as.integer(weights))

source("Render_Report.R")

# Knit reports in the specified order, stopping if an analysis fails.
for (w in weights) {
  message("\nAnalysing W", w, " ...")
  report <- render_polish_report(weight = w)
  message("Completed W", w, ": ", report)
}

# Combine only the weights completed by this run.
source("Functional_Moran.R")
source("Reporting.R")
write_manuscript_results(weights)
