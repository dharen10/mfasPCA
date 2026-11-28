# Render one weight-specific report from the same R Markdown source.
# The permutation count and seed are read from the R Markdown parameters.
render_polish_report <- function(input_file = "Polish_Results.Rmd",
                                 weight = NULL, encoding = "UTF-8") {
  input_file <- normalizePath(input_file, mustWork = TRUE)
  if (is.null(weight))
    weight <- rmarkdown::yaml_front_matter(input_file)$params$weight
  if (!is.numeric(weight) || is.complex(weight) || length(weight) != 1L ||
      !is.finite(weight) || !weight %in% 1:9)
    stop("Choose one spatial weight from 1 to 9.")
  weight <- as.integer(weight)

  # Use the application folder for reading data and saving numerical results.
  application_dir <- dirname(input_file)
  output_dir <- file.path(application_dir, "Results", paste0("W", weight))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  # Each report has its own analysis environment; the scientific code sets the seed.
  rmarkdown::render(input_file, params = list(weight = weight),
                    output_file = "Polish_Results.html", output_dir = output_dir,
                    knit_root_dir = application_dir,
                    envir = new.env(parent = globalenv()), encoding = encoding)
}
