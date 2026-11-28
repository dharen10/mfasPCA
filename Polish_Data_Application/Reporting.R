# Tables and figures for the Polish application, using saved fitted results.
# These functions do not estimate models or draw permutations.

write_table <- function(x, directory, name) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, file.path(directory, paste0(name, ".csv")),
                   row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}

save_plot <- function(plot, directory, name, width, height) {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(file.path(directory, paste0(name, ".png")), plot,
                  width = width, height = height, units = "in", dpi = 600, bg = "white")
  # Cairo supports the Polish region names in the vector PDF.
  if (capabilities("cairo")) {
    ggplot2::ggsave(file.path(directory, paste0(name, ".pdf")), plot,
                    device = grDevices::cairo_pdf, width = width, height = height,
                    units = "in", bg = "white")
  } else {
    warning("Cairo PDF support is unavailable; saved PNG only: ", name)
  }
}

# Place the two signs in separate columns; retain their separate diagnostic status.
baseline_table <- function(x) {
  z <- x$baseline_summary
  do.call(rbind, lapply(c("mfasPCA", "STPCA"), function(method) {
    a <- z[z$method == method & z$sign == "positive", , drop = FALSE]
    b <- z[z$method == method & z$sign == "negative", , drop = FALSE]
    stopifnot(nrow(a) == 1L, nrow(b) == 1L)
    data.frame(weight = x$weight, method = method,
      CP2_positive = a$CP2, CP2_negative = b$CP2,
      p_positive_Holm = a$p_cross_sign_Holm, p_negative_Holm = b$p_cross_sign_Holm,
      componentwise_positive = a$componentwise, componentwise_negative = b$componentwise,
      complete_tail_positive = a$complete_tail, complete_tail_negative = b$complete_tail,
      rank_status = a$rank_status, rank_reason = a$rank_reason)
  }))
}

# Preserve the original region-name matching, including Polish diacritics.
region_key <- function(x) {
  x <- chartr("\u0104\u0106\u0118\u0141\u0143\u00d3\u015a\u0179\u017b\u0105\u0107\u0119\u0142\u0144\u00f3\u015b\u017a\u017c",
              "ACELNOSZZacelnoszz", enc2utf8(as.character(x)))
  sub("^WOJEWODZTWO", "", toupper(gsub("[^A-Za-z]", "", x)))
}

# Loading profiles in the same orientation as the centred regional scores.
pc2_loading_plot <- function(x) {
  top <- as.character(x$pc2$top_four)
  z <- x$pc2$loadings[as.character(x$pc2$loadings$variable) %in% top, ]
  z$variable_key <- factor(as.character(z$variable), levels = top)
  short_names <- c("Population density", "Students", "Libraries", "Industrial sales",
    "Retail sales", "Forestry and logging", "Regional income", "Regional expenditure",
    "Targeted grants", "Environmental fund fees", "Waste-water treatment plants", "Remediated land")
  labels <- setNames(paste0(seq_along(short_names), ". ", short_names), as.character(seq_along(short_names)))
  colours <- setNames(c("#D55E00", "#CC79A7", "#444444", "#56B4E9", "#999933", "#0072B2",
                       "#882255", "#44AA99", "#AA4499", "#661100", "#332288", "#117733"), as.character(1:12))
  types <- setNames(c("solid", "dashed", "dotdash", "dotted"), top)
  ggplot2::ggplot(z, ggplot2::aes(year, display_loading, colour = variable_key, linetype = variable_key)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey65", linewidth = 0.3) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::scale_colour_manual(values = colours, breaks = top, labels = labels[top], name = NULL) +
    ggplot2::scale_linetype_manual(values = types, breaks = top, labels = labels[top], name = NULL) +
    ggplot2::scale_x_continuous(breaks = c(2002, 2006, 2010, 2014, 2018)) +
    ggplot2::labs(x = "Year", y = "Loading") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "bottom") +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2), linetype = ggplot2::guide_legend(nrow = 2))
}

# W8: match scores to the supplied polygons by region name, never by row order.
# Without a supplied CRS, draw the existing vertices as a labelled preview.
pc2_map_figure <- function(x, shapefile = "Data/Regions_PL.shp") {
  stopifnot(x$weight == 8L)
  scores <- x$pc2$scores
  keys <- region_key(scores$region)
  stopifnot(!anyNA(keys), all(nzchar(keys)), !anyDuplicated(keys),
            all(is.finite(scores$display_score)), nrow(scores) == 16L)
  # The supplied DBF contains UTF-8 region names and no encoding declaration.
  map <- sf::st_read(shapefile, options = "ENCODING=UTF-8", quiet = TRUE)
  stopifnot(nrow(map) == nrow(scores), "JPT_NAZWA_" %in% names(map))
  index <- match(region_key(map$JPT_NAZWA_), keys)
  stopifnot(!anyNA(index), !anyDuplicated(index))
  map$region <- scores$region[index]
  map$score <- scores$display_score[index]
  map$score_sign <- factor(ifelse(map$score > 0, "Positive",
    ifelse(map$score < 0, "Negative", "Zero")), levels = c("Positive", "Negative", "Zero"))
  crs_unknown <- is.na(sf::st_crs(map))

  # Label the two highest and two lowest centred joint scores.
  extremes <- c(head(order(-scores$display_score, scores$region), 2L),
                head(order(scores$display_score, scores$region), 2L))
  label_map <- map[map$region %in% scores$region[extremes], ]
  xy <- sf::st_coordinates(sf::st_point_on_surface(sf::st_geometry(label_map)))
  labels <- data.frame(region = label_map$region, score = label_map$score,
    x = xy[, 1L], y = xy[, 2L], label = gsub("-", "-\n", label_map$region, fixed = TRUE))
  bb <- sf::st_bbox(map)
  dx <- as.numeric(bb["xmax"] - bb["xmin"])
  dy <- as.numeric(bb["ymax"] - bb["ymin"])
  xlim <- as.numeric(bb[c("xmin", "xmax")]) + c(-0.16, 0.16) * dx
  ylim <- as.numeric(bb[c("ymin", "ymax")]) + c(-0.07, 0.07) * dy
  nx <- ifelse(labels$x < mean(bb[c("xmin", "xmax")]), -0.12, 0.12) * dx
  ny <- ifelse(labels$y < mean(bb[c("ymin", "ymax")]), -0.07, 0.07) * dy
  if (crs_unknown) {
    # Retain multipolygon membership and holes, using the stored coordinates.
    stopifnot(all(as.character(sf::st_geometry_type(map)) %in% c("POLYGON", "MULTIPOLYGON")))
    v <- sf::st_coordinates(sf::st_cast(sf::st_geometry(map), "MULTIPOLYGON"))
    stopifnot(all(c("X", "Y", "L1", "L2", "L3") %in% colnames(v)),
              all(v[, "L3"] %in% seq_len(nrow(map))))
    vertices <- data.frame(x = v[, "X"], y = v[, "Y"],
      score_sign = map$score_sign[v[, "L3"]],
      polygon = interaction(v[, "L3"], v[, "L2"], drop = TRUE),
      ring = interaction(v[, "L3"], v[, "L2"], v[, "L1"], drop = TRUE))
    p <- ggplot2::ggplot(vertices) +
      ggplot2::geom_polygon(ggplot2::aes(x, y, fill = score_sign, group = polygon, subgroup = ring),
                            colour = "grey60", linewidth = 0.15, rule = "evenodd") +
      ggplot2::coord_equal(xlim = xlim, ylim = ylim, expand = FALSE)
  } else {
    p <- ggplot2::ggplot(map) +
      ggplot2::geom_sf(ggplot2::aes(fill = score_sign), colour = "grey60", linewidth = 0.15) +
      ggplot2::coord_sf(crs = sf::st_crs(map), xlim = xlim, ylim = ylim, expand = FALSE)
  }
  p <- p + ggplot2::scale_fill_manual(values = c(Positive = "darkgreen", Negative = "#D6604D", Zero = "grey85"), name = NULL) +
    ggplot2::geom_point(data = labels, ggplot2::aes(x, y), inherit.aes = FALSE, size = 0.7) +
    ggrepel::geom_label_repel(data = labels, ggplot2::aes(x, y, label = label),
      inherit.aes = FALSE, size = 3, fill = "white", box.padding = 0.45,
      point.padding = 0.2, min.segment.length = 0, segment.colour = "grey25",
      segment.size = 0.3, max.overlaps = Inf, max.iter = 10000, max.time = Inf,
      nudge_x = nx, nudge_y = ny, seed = 1) +
    ggplot2::theme_void(base_size = 11) + ggplot2::theme(legend.position = "bottom")
  figure <- patchwork::wrap_plots(p, pc2_loading_plot(x), nrow = 1, widths = c(1.15, 1.3)) +
    patchwork::plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")",
      caption = if (crs_unknown) "Native-coordinate preview: CRS not verified." else NULL)
  list(figure = figure, labels = labels, regions = sf::st_drop_geometry(map)[, c("region", "score", "score_sign")],
       crs_unknown = crs_unknown)
}

# Export the numerical summaries for an individual weight.
write_weight_results <- function(x, directory = file.path("Results", paste0("W", x$weight))) {
  tables <- file.path(directory, "Tables")
  figures <- file.path(directory, "Figures")
  data <- list(Analysis_Settings = data.frame(weight = x$weight, n_perm = x$n_perm,
    seed = x$seed, alpha = x$alpha, retention = x$retention, nbasis = x$nbasis,
    K_fourier = x$K_fourier, bivariate_first = x$moran_pair[1L], bivariate_lagged = x$moran_pair[2L]),
    Preliminary_Dimensions = x$preliminary_dimensions,
    Spatial_Spectrum = x$spectra, PC2_Loading_Shares = x$loading_shares,
    PC2_Scores = x$pc2$scores, PC2_Loadings = x$pc2$loadings,
    Baseline_Summary = baseline_table(x), Omnibus_and_Diagnostic_Status = x$baseline_summary,
    Univariate_Spectra = x$univariate_summary, Univariate_Sign_Alignment = x$sign_alignment,
    Regional_Comparison = x$regional_comparison, Regional_Extremes = x$regional_extremes,
    Sensitivity = x$sensitivity_summary, Moran_Profiles = x$moran$curves,
    Moran_RMSE = x$moran$summary, Moran_Checks = x$moran$checks)
  for (name in names(data)) write_table(data[[name]], tables, name)
  # Save all computed ranks, including non-rejections. Availability is in the summaries.
  tests <- c(x$tests, x$sensitivity_tests)
  for (name in names(tests)) {
    test <- tests[[name]]
    write_table(test$omnibus_table, tables, paste0(name, "_Omnibus"))
    write_table(test$per_eigen, tables, paste0(name, "_Componentwise"))
    write_table(do.call(rbind, test$complete_tail), tables, paste0(name, "_Complete_Tail"))
  }
  save_plot(plm_plot_comparison(x$moran), figures, "Moran_Profiles", 9, 4.2)
  save_plot(pc2_loading_plot(x), figures, "PC2_Loadings", 6.5, 4)
  if (x$weight == 8L) return(write_pc2_map(x, tables, figures)$figure)
  invisible(NULL)
}

write_pc2_map <- function(x, tables, figures) {
  map <- pc2_map_figure(x)
  name <- if (map$crs_unknown) "Figure4_PC2_map_and_leading_loadings_CRS_UNVERIFIED" else
    "Figure4_PC2_map_and_leading_loadings_CRS"
  save_plot(map$figure, figures, name, 10, 4.8)
  write_table(map$labels, tables, "PC2_Map_Labels")
  write_table(map$regions, tables, "PC2_Map_Regions")
  writeLines(c(paste("Current figure:", name),
    if (map$crs_unknown) "Native coordinates only; restore the original projection file before publication." else
      "The supplied CRS is used without reassignment or transformation."), file.path(figures, "Map_CRS.txt"))
  map$file_name <- name
  map
}

# Assemble manuscript summaries for an explicitly selected set of completed weights.
# A partial selection is labelled as such; no other saved weight is included.
write_manuscript_results <- function(weights, results_dir = "Results") {
  stopifnot(is.numeric(weights), length(weights) > 0L, all(weights %in% 1:9))
  weights <- sort(unique(as.integer(weights)))
  tags <- paste0("W", weights)
  dirs <- file.path(results_dir, tags)
  paths <- file.path(dirs, "Analysis.rds")
  if (!all(file.exists(paths)) || !all(file.exists(file.path(dirs, "Polish_Results.html"))))
    stop("Complete the selected weight reports before combining their results.")
  common <- c("n_perm", "seed", "alpha", "retention", "nbasis", "K_fourier", "moran_pair", "RNGkind",
              "years", "regions", "indicator_names")
  # Keep only the summaries needed here, not all nine sets of permutation arrays.
  fields <- c(common, "weight", "preliminary_dimensions", "baseline_summary",
    "loading_shares", "pc2", "moran", "regional_extremes", "sign_alignment",
    "univariate_summary", "sensitivity_summary")
  results <- setNames(lapply(paths, function(path) {
    x <- readRDS(path)
    if (!all(fields %in% names(x))) stop("Incomplete saved analysis: ", path)
    x[fields]
  }), tags)
  for (i in seq_along(results)) {
    x <- results[[i]]
    stopifnot(all(common %in% names(x)), identical(as.integer(x$weight), weights[i]),
              all(vapply(common, function(k) identical(x[[k]], results[[1L]][[k]]), logical(1))))
    # All weights must use the same observed, centred data.
    observed <- x$moran$reconstructions[[tags[i]]]$observed_centred
    stopifnot(length(observed) == length(x$indicator_names),
              isTRUE(all.equal(observed,
      results[[1L]]$moran$reconstructions[[tags[1L]]]$observed_centred, tolerance = 1e-10)))
  }
  x <- results[[1L]]
  article_settings <- x$n_perm == 9999L && x$seed == 7380L && x$alpha == 0.05 &&
    x$retention == 0.99 && x$nbasis == 15L && x$K_fourier == 5L && identical(x$moran_pair, c(1L, 6L))
  directory <- file.path(results_dir, "Combined", if (identical(weights, 1:9)) "All_weights" else paste(tags, collapse = "_"))
  tables <- file.path(directory, "Tables")
  figures <- file.path(directory, "Figures")
  # Keep the combined tables available for a short HTML summary as well as CSV.
  display_tables <- list()
  add_table <- function(z, name) {
    write_table(z, tables, name)
    display_tables[[name]] <<- z
  }
  bind <- function(ids, f) do.call(rbind, lapply(paste0("W", ids), function(tag) {
    z <- f(results[[tag]])
    if (!"weight" %in% names(z)) z <- cbind(weight = results[[tag]]$weight, z)
    z
  }))
  main <- intersect(c(3L, 8L), weights)
  additional <- intersect(setdiff(1:9, c(3L, 8L)), weights)
  add_table(data.frame(weight = tags, n_perm = x$n_perm, seed = x$seed,
    alpha = x$alpha, retention = x$retention, nbasis = x$nbasis, K_fourier = x$K_fourier,
    article_settings = article_settings), "Analysis_Settings")
  add_table(bind(weights, function(x) x$preliminary_dimensions), "Preliminary_Dimensions")
  add_table(bind(weights, function(x) x$moran$summary), "Moran_RMSE")
  add_table(bind(weights, function(x) x$regional_extremes), "Regional_Extremes")
  add_table(bind(weights, function(x) x$sign_alignment), "Univariate_Sign_Alignment")
  if (length(main)) {
    # Table 4: retain distinct dimensions if the two weights do not agree.
    t4 <- results[[paste0("W", main[1L])]]$loading_shares[, c("variable", "indicator")]
    for (w in main) {
      z <- results[[paste0("W", w)]]$loading_shares
      i <- match(t4$variable, z$variable)
      stopifnot(!anyNA(i), identical(t4$indicator, z$indicator[i]))
      t4[[paste0("p_j_W", w)]] <- z$p_j[i]
      t4[[paste0("q_j2_W", w)]] <- z$q_j2_percent[i]
    }
    if (length(main) == 2L && identical(t4$p_j_W3, t4$p_j_W8)) {
      t4$p_j <- t4$p_j_W3
      t4 <- t4[, c("variable", "indicator", "p_j", "q_j2_W3", "q_j2_W8")]
    }
    total <- t4[1L, , drop = FALSE]; total$variable <- NA_integer_; total$indicator <- "Total"
    for (k in setdiff(names(t4), c("variable", "indicator"))) total[[k]] <- sum(t4[[k]])
    add_table(rbind(t4, total), if (length(main) == 2L) "Table4" else "Table4_selected_weights")
    add_table(bind(main, baseline_table), if (length(main) == 2L) "Table5" else "Table5_selected_weights")
    add_table(bind(main, function(x) x$univariate_summary[, c("variable", "indicator", "positive", "negative",
      "leading_positive", "leading_negative", "positive_top2_CPVE", "negative_top2_CPVE")]),
      if (length(main) == 2L) "Table_S23" else "Table_S23_selected_weights")
  }
  if (length(additional)) add_table(bind(additional, baseline_table),
    if (length(additional) == 7L) "Table_S24" else "Table_S24_selected_weights")
  tuning <- bind(weights, function(x) x$sensitivity_summary)
  add_table(tuning, "Tuning_Dimensions_and_Diagnostics")
  add_table(tuning[tuning$setting != "baseline", c("weight", "eta", "nbasis", "p", "CP2_positive",
    "CP2_negative", "p_positive_Holm", "p_negative_Holm")],
    if (length(weights) == 9L) "Table_S25" else "Table_S25_selected_weights")
  if (length(main) == 2L) {
    moran <- results$W3$moran
    moran$curves <- rbind(results$W3$moran$curves, results$W8$moran$curves)
    write_table(moran$curves, tables, "Figure3_Moran_Profiles")
    save_plot(plm_plot_comparison(moran, c("W3", "W8")), figures, "Figure3_Moran_centred_W3_W8", 8, 6.5)
  }
  map <- NULL
  if (8L %in% weights) {
    map <- write_pc2_map(results$W8, tables, figures)
    write_table(results$W8$pc2$scores, tables, "Figure4_PC2_Scores")
    write_table(results$W8$pc2$loadings, tables, "Figure4_PC2_Loadings")
  }
  coverage <- data.frame(output = c("Table4", "Table5", "Figure3", "Figure4", "Table_S23", "Table_S24", "Table_S25"),
    required_weights = c("3, 8", "3, 8", "3, 8", "8", "3, 8", "1, 2, 4, 5, 6, 7, 9", "1 to 9"),
    complete_weight_coverage = c(rep(length(main) == 2L, 3L), 8L %in% weights, length(main) == 2L,
      length(additional) == 7L, length(weights) == 9L), article_settings = article_settings,
    note = c("", "", "", if (is.null(map)) "W8 not selected" else if (map$crs_unknown)
      "Native-coordinate preview; CRS unverified" else "Supplied CRS", "", "", ""))
  add_table(coverage, "Coverage")
  html <- c('<!doctype html><html lang="en"><head><meta charset="UTF-8">',
    '<title>Polish application: combined results</title>',
    '<style>body{font-family:system-ui,sans-serif;margin:2em;color:#222}table{border-collapse:collapse;margin:1em 0}th,td{padding:.3em .6em;border-bottom:1px solid #ccc;text-align:left}img{max-width:100%;height:auto}</style></head><body>',
    '<h1>Polish application: combined results</h1>',
    paste0('<p>Weights: ', paste(tags, collapse = ", "), '. Permutations: ', x$n_perm, '. Seed: ', x$seed, '.</p>'),
    if (!article_settings) '<p><strong>Settings differ from the article; do not use these as its reference permutation results.</strong></p>',
    '<p>See the weight-specific reports for methods, complete diagnostics and numerical checks. Spectral shares describe within-sign concentration, not ordinary variance explained. Unavailable diagnostics are not non-rejections.</p>')
  # Show coverage first; numerical values in the CSVs are not rounded for display.
  for (name in c("Coverage", setdiff(names(display_tables), "Coverage"))) {
    html <- c(html, '<div style="overflow-x:auto">',
      as.character(knitr::kable(display_tables[[name]], format = "html", digits = 4,
      caption = gsub("_", " ", name), escape = TRUE)), '</div>')
  }
  if (length(main) == 2L) html <- c(html, '<h2>Centred functional Moran profiles</h2>',
    '<img src="Figures/Figure3_Moran_centred_W3_W8.png" alt="Centred bivariate and multivariate Moran profiles">')
  if (!is.null(map)) html <- c(html, '<h2>Second positive component under shared-boundary weights</h2>',
    if (map$crs_unknown) '<p><strong>Native-coordinate preview: CRS not verified.</strong></p>',
    paste0('<img src="Figures/', map$file_name, '.png" alt="PC2 regional score signs and leading loadings">'))
  writeLines(enc2utf8(c(html, '</body></html>')), file.path(directory, "Combined_Results.html"), useBytes = TRUE)
  message("Combined results: ", directory)
  invisible(directory)
}
