# Load the French spatial designs and prepare the two weight transformations.
# W8 is supplied already row-standardised; W3 is a binary radial adjacency.
# The stored region order is retained throughout.


# Available spatial designs and their dimensions.
e4w_catalogue <- function() {
  data.frame(
    id = c("W1_knn_standard", "W2_knn_symmetric", "W3_radial", "W4_power",
      "W5_exponential", "W6_double_power", "W7_rook", "W8_shared_boundary",
      "W9_combined", "original_boundary_94", "original_boundary_16",
      "rook_10x10", "rook_4x4", "W3_radial_small", "W8_shared_boundary_small"),
    family = c(rep("geographical", 9L), rep("original_boundary", 2L),
                 rep("artificial_rook", 2L), rep("geographical", 2L)),
    n = c(rep(94L, 10L), 16L, 100L, 16L, 16L, 16L),
    T = c(rep(101L, 10L), 17L, 101L, 17L, 17L, 17L),
    size = c(rep("large", 10L), "small", "large", "small", "small", "small"),
    object_key = c(paste0("W", 1:9), rep(NA_character_, 4L), "W3_small", "W8_small"),
    stringsAsFactors = FALSE
  )
}


# Check scalar numerical settings.
.e4w_scalar <- function(x, label, lower = -Inf, upper = Inf, whole = FALSE) {
  if (!is.numeric(x) || is.complex(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || x > upper || (whole && x != floor(x)))
    stop("Invalid ", label, ".", call. = FALSE)
  invisible(x)
}


# Check regional identifiers without changing their order.
.e4w_ids <- function(ids, n, label) {
  if (!is.character(ids) || !is.null(dim(ids)) || length(ids) != n || anyNA(ids) ||
      any(!nzchar(ids)) || anyDuplicated(ids))
    stop(label, " must contain ", n, " unique nonempty character IDs.", call. = FALSE)
  invisible(ids)
}


# Check a square weight or distance matrix and its region labels.
.e4w_matrix <- function(x, label, n = NULL, ids = NULL) {
  if (!is.matrix(x) || !is.numeric(x) || is.complex(x) ||
      nrow(x) < 2L || nrow(x) != ncol(x) || any(!is.finite(x)))
    stop(label, " must be a finite real square matrix with at least two rows.", call. = FALSE)
  if (!is.null(n) && nrow(x) != n) stop(label, ": unexpected dimension.", call. = FALSE)
  rn <- rownames(x); cn <- colnames(x)
  if (is.null(rn) != is.null(cn)) stop(label, ": both axes must be labelled or both unlabelled.", call. = FALSE)
  if (!is.null(rn)) {
    .e4w_ids(rn, nrow(x), paste0(label, " row names"))
    .e4w_ids(cn, nrow(x), paste0(label, " column names"))
    if (!identical(rn, cn)) stop(label, ": row/column order differs.", call. = FALSE)
    if (!is.null(ids) && !identical(rn, ids)) stop(label, ": regional order differs.", call. = FALSE)
  }
  invisible(x)
}


# Relative numerical agreement between matrices.
.e4w_difference <- function(x, y, tolerance) {
  if (!identical(dim(x), dim(y)) || any(!is.finite(x)) || any(!is.finite(y)))
    stop("Numerical comparison requires finite matrices of equal dimensions.", call. = FALSE)
  error <- max(abs(x - y)); scale <- max(abs(y))
  bound <- tolerance * scale
  list(max_abs_error = error, reference_scale = scale, bound = bound,
       within_tolerance = is.finite(error) && error <= bound)
}


# Read a supplied spatial input.
.e4w_read_rds <- function(path, label) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path) ||
      !file.exists(path) || dir.exists(path))
    stop("Supply an existing ", label, " RDS file.", call. = FALSE)
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  object <- readRDS(path)
  list(object = object, source = list(path = path, bytes = unname(file.info(path)$size)))
}


# Rook adjacency for a rectangular lattice.
e4w_rook_lattice <- function(nr, nc) {
  .e4w_scalar(nr, "nr", 1, .Machine$integer.max, TRUE)
  .e4w_scalar(nc, "nc", 1, .Machine$integer.max, TRUE)
  if (as.double(nr) * nc < 2 || as.double(nr) * nc > .Machine$integer.max)
    stop("A rook lattice needs between 2 and .Machine$integer.max sites.", call. = FALSE)
  n <- nr * nc; W <- matrix(0, n, n); id <- function(r, c) (r - 1) * nc + c
  for (r in 1:nr) for (c in 1:nc) {
    if (r < nr) W[id(r, c), id(r + 1, c)] <- W[id(r + 1, c), id(r, c)] <- 1
    if (c < nc) W[id(r, c), id(r, c + 1)] <- W[id(r, c + 1), id(r, c)] <- 1
  }
  W
}


# Prepare the weight matrices for one spatial design.
e4w_prepare <- function(W0, id, T, size, region_ids = rownames(W0),
                         metadata = list(), tolerance = 1e-10) {
  .e4w_scalar(tolerance, "tolerance", 0, 1)
  if (tolerance >= 1) stop("tolerance must be less than one.", call. = FALSE)
  if (!is.character(id) || length(id) != 1L || is.na(id) ||
      !grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", id)) stop("Invalid design ID.", call. = FALSE)
  .e4w_scalar(T, "T", 2, .Machine$integer.max, TRUE)
  if (!is.character(size) || length(size) != 1L || is.na(size) || !nzchar(size))
    stop("size must be one nonempty label.", call. = FALSE)
  if (!is.list(metadata)) stop("metadata must be a list.", call. = FALSE)
  .e4w_matrix(W0, id)
  n <- nrow(W0); .e4w_ids(region_ids, n, "region_ids")
  .e4w_matrix(W0, id, ids = region_ids)
  if (any(W0 < 0)) stop(id, ": negative weights are not supported by this design.", call. = FALSE)
  if (any(diag(W0) != 0)) stop(id, ": the diagonal must be exactly zero.", call. = FALSE)
  rs <- rowSums(W0)
  if (any(!is.finite(rs)) || any(rs <= 0))
    stop(id, ": non-finite or zero row sums; no isolate repair was applied.", call. = FALSE)

  # Row standardisation for SAR generation and Moran diagnostics.
  W_row <- W0 / rs
  # Symmetrisation and global normalisation for spatial eigenanalysis.
  G <- (W0 + t(W0)) / 2
  total <- sum(G)
  if (any(!is.finite(G)) || !is.finite(total) || total <= 0)
    stop(id, ": invalid symmetrised weight total.", call. = FALSE)
  W_sym <- G / total
  .e4w_matrix(W_row, paste0(id, " W_row"), n, region_ids)
  .e4w_matrix(W_sym, paste0(id, " W_sym"), n, region_ids)
  row_error <- max(abs(rowSums(W_row) - 1))
  total_error <- abs(sum(W_sym) - 1)
  sym_error <- max(abs(W_sym - t(W_sym)))
  if (row_error > tolerance || total_error > tolerance ||
      sym_error > tolerance * max(abs(W_sym)))
    stop(id, ": processed weights failed their numerical invariants.", call. = FALSE)
  list(schema_version = "experiment4_weights_v1", id = id, n = n, T = as.integer(T),
    size = size, region_ids = region_ids, W0 = W0, W_row = W_row, W_sym = W_sym,
    metadata = metadata, geography = NULL,
    checks = list(tolerance = tolerance, input_row_sums = rs,
      input_total = sum(W0), input_symmetry_error = max(abs(W0 - t(W0))),
      input_is_row_standardised = max(abs(rs - 1)) <= tolerance,
      row_sum_error = row_error, symmetric_total_error = total_error,
      symmetry_error = sym_error,
      order_evidence = if (is.null(rownames(W0))) "explicit positional IDs supplied by caller" else "both matrix dimnames verified"))
}


# Read the stored departments, projected coordinates and region identifiers.
.e4w_geography <- function(object, source) {
  p <- object$france$provenance; b <- object$france$boundary
  geom <- p$geometry; ids <- p$region_order; coords <- b$coords
  if (!is.data.frame(geom) || nrow(geom) != 94L ||
      !all(c("GID_2", "CC_2", "NAME_2", "geometry") %in% names(geom)))
    stop("Expected the supplied 94-region France geometry structure.", call. = FALSE)
  .e4w_ids(ids, 94L, "geographical region_order")
  gids <- as.character(geom$GID_2); codes <- as.character(geom$CC_2)
  .e4w_ids(gids, 94L, "geometry GID_2"); .e4w_ids(codes, 94L, "geometry CC_2")
  if (!identical(ids, gids)) stop("Geometry rows disagree with region_order.", call. = FALSE)
  if (!is.matrix(coords) || !is.numeric(coords) || is.complex(coords) ||
      !identical(dim(coords), c(94L, 2L)) || any(!is.finite(coords)) ||
      !identical(rownames(coords), ids))
    stop("Stored coordinates do not establish the expected regional order.", call. = FALSE)
  crs <- attr(geom$geometry, "crs")
  if (!is.numeric(p$crs) || length(p$crs) != 1L || is.na(p$crs) || p$crs != 2154 ||
      !is.list(crs) || !identical(crs$input, "EPSG:2154") ||
      !is.character(crs$wkt) || length(crs$wkt) != 1L || is.na(crs$wkt) ||
      !grepl('LENGTHUNIT["metre",1]', crs$wkt, fixed = TRUE))
    stop("Expected stored EPSG:2154/metre evidence; units were not guessed.", call. = FALSE)
  list(region_ids = ids, department_codes = codes,
    region_names = as.character(geom$NAME_2), coordinates = coords,
    geometry = geom, crs = crs, coordinate_units = "metres",
    source = source, supplied_provenance = p[setdiff(names(p), "geometry")])
}


# Match the spatial design to its geographical rows without reordering weights.
.e4w_attach_geography <- function(design, geo, id_type, keep_geometry) {
  lookup <- if (id_type == "GID_2") geo$region_ids else geo$department_codes
  index <- match(design$region_ids, lookup)
  if (anyNA(index)) stop(design$id, ": some region IDs have no geographical match.", call. = FALSE)
  coordinates <- geo$coordinates[index, , drop = FALSE]
  rownames(coordinates) <- design$region_ids
  design$geography <- list(status = "aligned", id_type = id_type,
    geographic_ids = geo$region_ids[index], department_codes = geo$department_codes[index],
    region_names = geo$region_names[index], coordinates = coordinates,
    coordinate_units = geo$coordinate_units, crs = geo$crs,
    geometry = if (keep_geometry) geo$geometry else NULL, geometry_index = index,
    geometry_region_order = geo$region_ids,
    source = geo$source, supplied_provenance = geo$supplied_provenance,
    role = if (id_type == "GID_2") "supplied bundle geography" else
      "region-matched display geography; boundary construction provenance not established")
  design
}


# Only W3 and W8 have the specified 16-region geographical design.
e4w_check_sizes <- function(geographical, sizes, small_radial_cutoff_m = NULL) {
  if (!is.character(sizes) || !length(sizes) || anyNA(sizes) ||
      anyDuplicated(sizes) || any(!sizes %in% c("large", "small")))
    stop('sizes must select "large", "small", or both.', call. = FALSE)
  if (length(geographical) && "small" %in% sizes) {
    if (any(!geographical %in% c(3L, 8L)))
      stop("Only W3 and W8 have verified small geographical designs; select sizes='large' for other weights.", call. = FALSE)
    if (3L %in% geographical)
      .e4w_scalar(small_radial_cutoff_m, "explicit small W3 cutoff in metres", .Machine$double.xmin)
  }
  invisible(TRUE)
}


# Use the fixed 16-department subset; check the stored W8 and construct W3.
.e4w_small_designs <- function(kinds, g, geo, bundle, cutoff, keep_geometry, tolerance) {
  s <- g$object$subset16
  required <- c("geometry", "boundary", "weights", "region_order", "start_id", "bfs_membership_order")
  if (!is.list(s) || !all(required %in% names(s))) stop("Missing fixed subset16 construction metadata")
  ids <- s$region_order
  .e4w_ids(ids, 16L, "subset16 region_order")
  .e4w_ids(s$bfs_membership_order, 16L, "subset16 BFS membership")
  if (!setequal(ids, s$bfs_membership_order) || length(s$start_id) != 1L || !s$start_id %in% ids)
    stop("subset16 membership metadata is inconsistent")
  index <- match(ids, geo$region_ids)
  geom <- s$geometry
  if (anyNA(index) || !is.data.frame(geom) || nrow(geom) != 16L ||
      !all(c("GID_2", "CC_2", "NAME_2", "geometry") %in% names(geom)) ||
      !identical(as.character(geom$GID_2), ids) ||
      !identical(as.character(geom$CC_2), geo$department_codes[index]) ||
      !identical(as.character(geom$NAME_2), geo$region_names[index]))
    stop("subset16 geometry/identifier crosswalk does not match the full geography")
  if (!identical(attr(geom$geometry, "crs"), geo$crs) ||
      any(!vapply(seq_len(16L), function(i)
        identical(geom$geometry[[i]], geo$geometry$geometry[[index[i]]]), logical(1))))
    stop("subset16 polygons or CRS disagree with the corresponding full geometry")
  coords <- s$boundary$coords
  if (!is.matrix(coords) || !identical(dim(coords), c(16L, 2L)) ||
      !identical(rownames(coords), ids) || any(!is.finite(coords)) ||
      !.e4w_difference(coords, geo$coordinates[index, , drop = FALSE], tolerance)$within_tolerance)
    stop("subset16 coordinates/order differ from the supplied full coordinates")
  distance <- as.matrix(stats::dist(coords))
  B <- s$boundary$B_len
  .e4w_matrix(B, "subset16 boundary lengths", 16L, ids)
  if (is.null(rownames(B)) || any(B < 0) || any(diag(B) != 0) || any(rowSums(B) <= 0) ||
      !.e4w_difference(B, t(B), tolerance)$within_tolerance)
    stop("Invalid subset16 shared-boundary lengths; no repair performed")
  z <- bundle$object$W8_small
  if (!is.list(z) || !is.list(s$weights) || !identical(as.integer(z$kind), 8L) ||
      !identical(as.integer(s$weights$kind), 8L) ||
      !identical(as.double(z$distance_scale), 1) ||
      !identical(as.double(s$weights$distance_scale), 1)) stop("Missing/inconsistent W8_small metadata")
  for (form in c("W_raw", "W_row", "W_sym", "distance_m")) {
    .e4w_matrix(z[[form]], paste0("W8_small$", form), 16L, ids)
    .e4w_matrix(s$weights[[form]], paste0("subset16$weights$", form), 16L, ids)
    if (is.null(rownames(z[[form]])) || is.null(rownames(s$weights[[form]])) ||
        !.e4w_difference(z[[form]], s$weights[[form]], tolerance)$within_tolerance)
      stop("W8_small differs between the weights and geometry bundles: ", form)
  }
  if (!.e4w_difference(z$distance_m, distance, tolerance)$within_tolerance ||
      !.e4w_difference(z$W_raw, B / rowSums(B), tolerance)$within_tolerance)
    stop("W8_small distances/boundary construction do not match subset16")
  w8 <- e4w_prepare(z$W_raw, "W8_shared_boundary_small", 17L, "small", ids, tolerance = tolerance)
  for (form in c("W_row", "W_sym"))
    if (!.e4w_difference(z[[form]], w8[[form]], tolerance)$within_tolerance)
      stop("W8_small stored processed form is inconsistent: ", form)
  out <- list()
  for (kind in kinds) {
    if (kind == 3L) {
      # Use the fixed radius on the same 16 departments as W8.
      W <- 1 * (distance <= cutoff); diag(W) <- 0
      design <- e4w_prepare(W, "W3_radial_small", 17L, "small", ids, tolerance = tolerance)
    } else design <- w8
    design$metadata <- list(family = "geographical", kind = as.integer(kind),
      stored_object = if (kind == 8L) "W8_small" else "constructed_from_verified_subset16_coordinates",
      definition = if (kind == 8L) "shared boundary, row-standardised" else "radial distance",
      source = bundle$source, geometry_source = g$source,
      parameter = if (kind == 3L) cutoff else z$param,
      radial_cutoff_metres = if (kind == 3L) cutoff else NULL,
      distance_scale = 1, distance_units = "metres", distance_m = distance,
      subset_source = "geometry$subset16", region_order = ids,
      subset_construction = s[c("start_id", "bfs_membership_order", "earlier_attempts")],
      constructor_source_label = if (kind == 8L) z$constructor_source else
        "Existing matrix_W_dist(type=3) rule: i != j and distance_m <= explicit cutoff",
      provenance_note = if (kind == 3L)
        "Fixed 16-region subset with the supplied radial cutoff; no isolate repair." else
        "Stored W8_small checked against the boundary lengths and matrices for the fixed subset.")
    design$checks$fixed_subset_verified <- TRUE
    design$checks$stored_boundary_and_distance_verified <- TRUE
    design <- .e4w_attach_geography(design, geo, "GID_2", keep_geometry)
    out[[design$id]] <- design
  }
  out
}


# Load selected geographical weights, standalone boundary matrices or lattices.
e4w_load_designs <- function(geographical = integer(0), boundaries = character(0),
                              lattices = character(0), files = list(),
                              keep_geometry = TRUE, tolerance = 1e-10,
                              sizes = "large", small_radial_cutoff_m = NULL) {
  .e4w_scalar(tolerance, "tolerance", 0, 1)
  if (tolerance >= 1) stop("tolerance must be less than one.", call. = FALSE)
  if (!is.numeric(geographical) || is.complex(geographical) || !is.null(dim(geographical)) || anyNA(geographical) ||
      any(!geographical %in% 1:9) || anyDuplicated(geographical))
    stop("geographical must be a nonduplicated integer subset of 1:9.", call. = FALSE)
  if (!is.character(boundaries) || anyNA(boundaries) || anyDuplicated(boundaries) ||
      any(!boundaries %in% c("original_boundary_94", "original_boundary_16")))
    stop("Invalid original boundary selection.", call. = FALSE)
  if (!is.character(lattices) || anyNA(lattices) || anyDuplicated(lattices) ||
      any(!lattices %in% c("rook_10x10", "rook_4x4"))) stop("Invalid lattice selection.", call. = FALSE)
  if (!length(geographical) && !length(boundaries) && !length(lattices))
    stop("Select at least one spatial design.", call. = FALSE)
  e4w_check_sizes(geographical, sizes, small_radial_cutoff_m)
  if (!is.list(files) || (length(files) && (is.null(names(files)) || anyNA(names(files)) ||
      anyDuplicated(names(files)) || any(!names(files) %in% c("weights", "geometry", "boundary94", "boundary16")))))
    stop("files must be a named list with documented input keys.", call. = FALSE)
  if (!is.logical(keep_geometry) || length(keep_geometry) != 1L || is.na(keep_geometry))
    stop("keep_geometry must be TRUE or FALSE.", call. = FALSE)
  catalogue <- e4w_catalogue(); out <- list(); geo <- NULL; bundle <- NULL
  if (length(geographical) && is.null(files$geometry))
    stop("Geographical W1--W9 need geometry for order and distance-unit checks.", call. = FALSE)
  if ((length(geographical) || length(boundaries)) && !is.null(files$geometry)) {
    g <- .e4w_read_rds(files$geometry, "geometry")
    geo <- .e4w_geography(g$object, g$source)
  }
  if (length(geographical)) {
    bundle <- .e4w_read_rds(files$weights, "weights")
    if (!is.list(bundle$object)) stop("weights RDS must contain the supplied named list.", call. = FALSE)
  }
  descriptions <- c("standard k-nearest-neighbour", "symmetric k-nearest-neighbour",
    "radial distance", "power distance", "exponential distance",
    "k-neighbour bisquare (double-power)", "geographical rook contiguity",
    "shared boundary, row-standardised", "inverse-distance times boundary, row-standardised")
  for (kind in if ("large" %in% sizes) geographical else integer()) {
    key <- paste0("W", kind); rec <- catalogue[kind, , drop = FALSE]
    z <- bundle$object[[key]]
    required <- c("W_raw", "W_row", "W_sym", "kind", "param", "distance_m", "distance_scale")
    if (!is.list(z) || !all(required %in% names(z)))
      stop("Missing supplied fields for ", key, "; no matrix was reconstructed.", call. = FALSE)
    .e4w_scalar(z$kind, paste0(key, "$kind"), 1, 9, TRUE)
    if (z$kind != kind) stop(key, ": stored kind does not match its key.", call. = FALSE)
    .e4w_scalar(z$distance_scale, paste0(key, "$distance_scale"), .Machine$double.xmin)
    if (kind <= 6) {
      .e4w_scalar(z$param, paste0(key, "$param"), .Machine$double.xmin)
      if (kind %in% c(1, 2, 6)) .e4w_scalar(z$param, paste0(key, " neighbour count"), 1, 93, TRUE)
    } else if (!is.numeric(z$param) || length(z$param) != 1L ||
               !(is.na(z$param) || is.finite(z$param))) stop(key, ": invalid parameter metadata.", call. = FALSE)
    .e4w_matrix(z$W_raw, paste0(key, "$W_raw"), 94L, geo$region_ids)
    if (is.null(rownames(z$W_raw))) stop(key, ": geographical order must be labelled.", call. = FALSE)

    if (kind %in% c(1, 2, 3, 7) && any(!z$W_raw %in% c(0, 1)))
      stop(key, ": this stored adjacency must have binary entries.", call. = FALSE)
    if (kind %in% c(2, 3, 4, 5, 7) &&
        !.e4w_difference(z$W_raw, t(z$W_raw), tolerance)$within_tolerance)
      stop(key, ": this raw construction must be symmetric.", call. = FALSE)
    if (kind %in% c(8, 9) && max(abs(rowSums(z$W_raw) - 1)) > tolerance)
      stop(key, ": the supplied boundary constructor should already be row-standardised.", call. = FALSE)
    .e4w_matrix(z$distance_m, paste0(key, "$distance_m"), 94L, geo$region_ids)
    if (is.null(rownames(z$distance_m)) || any(z$distance_m < 0) || any(diag(z$distance_m) != 0))
      stop(key, ": invalid labelled distance matrix.", call. = FALSE)
    distance_check <- .e4w_difference(z$distance_m, as.matrix(stats::dist(geo$coordinates)), tolerance)
    if (!distance_check$within_tolerance) stop(key, ": stored distances disagree with projected coordinates.", call. = FALSE)
    if (kind == 3 && z$distance_scale != 1)
      stop("W3 cutoff is in metres; an alternative distance scale needs explicit verification.", call. = FALSE)
    design <- e4w_prepare(z$W_raw, rec$id, rec$T, rec$size, geo$region_ids,
      metadata = list(family = rec$family, stored_object = key, definition = descriptions[kind],
        kind = as.integer(kind), parameter = z$param, distance_scale = z$distance_scale,
        distance_units = "metres", constructor_distance_rule = if (kind <= 6)
          "distance_m / distance_scale" else if (kind == 9)
          "inverse distance_m combined with shared boundary" else
          "not used to construct these boundary/contiguity weights",
        radial_cutoff_metres = if (kind == 3) z$param else NULL,
        constructor_source_label = z$constructor_source, source = bundle$source,
        distance_m = z$distance_m),
      tolerance = tolerance)
    comparisons <- list()
    for (form in c("W_row", "W_sym")) {
      .e4w_matrix(z[[form]], paste0(key, "$", form), 94L, geo$region_ids)
      if (is.null(rownames(z[[form]]))) stop(key, ": stored processed matrices must retain order labels.", call. = FALSE)
      comparisons[[form]] <- .e4w_difference(z[[form]], design[[form]], tolerance)
      if (!comparisons[[form]]$within_tolerance)
        stop(key, "$", form, " disagrees with the original transformation of W_raw.", call. = FALSE)
    }
    design$checks$stored_forms <- comparisons
    design$checks$distance_vs_coordinates <- distance_check
    design <- .e4w_attach_geography(design, geo, "GID_2", keep_geometry)
    out[[rec$id]] <- design
  }
  if (length(geographical) && "small" %in% sizes) {
    small <- .e4w_small_designs(geographical, g, geo, bundle,
      small_radial_cutoff_m, keep_geometry, tolerance)
    out <- c(out, small)
  }
  for (id in boundaries) {
    rec <- catalogue[match(id, catalogue$id), , drop = FALSE]
    path_key <- if (id == "original_boundary_94") "boundary94" else "boundary16"
    b <- .e4w_read_rds(files[[path_key]], id)
    .e4w_matrix(b$object, id, rec$n)
    if (is.null(rownames(b$object))) stop(id, ": original regional labels are required.", call. = FALSE)
    design <- e4w_prepare(b$object, id, rec$T, rec$size,
      metadata = list(family = rec$family, stored_object = "standalone RDS matrix",
        definition = "original Experiment 4 boundary input; retain independently of W8",
        source = b$source, weight_construction_parameters = NULL,
        provenance_note = "The matrix carries regional labels but no geometry/constructor metadata."),
      tolerance = tolerance)
    if (!is.null(geo)) design <- .e4w_attach_geography(design, geo, "CC_2", keep_geometry)
    else design$geography <- list(status = "unavailable", geographic_ids = NULL,
      reason = "No geometry file supplied; original matrix labels/order remain available.")
    out[[id]] <- design
  }
  for (id in lattices) {
    side <- if (id == "rook_10x10") 10L else 4L
    rec <- catalogue[match(id, catalogue$id), , drop = FALSE]
    rows <- rep(seq_len(side), each = side); cols <- rep(seq_len(side), times = side)
    ids <- sprintf("r%02d_c%02d", rows, cols)
    design <- e4w_prepare(e4w_rook_lattice(side, side), id, rec$T, rec$size, ids,
      metadata = list(family = rec$family, definition = "original row-major rook lattice",
        rows = side, columns = side, source = list(reference = "original Rmd rook_lattice()")),
      tolerance = tolerance)
    coordinates <- cbind(column = cols, row = rows); rownames(coordinates) <- ids
    design$geography <- list(status = "artificial", geographic_ids = NULL,
      coordinates = coordinates, coordinate_units = "lattice steps", crs = NULL,
      geometry = NULL, geometry_index = NULL,
      role = "synthetic layout; no geographical meaning")
    out[[id]] <- design
  }
  out
}


# Verify the weight transformations against the supplied matrix.
.e4w_validate_design <- function(design) {
  if (!is.list(design) || !identical(design$schema_version, "experiment4_weights_v1"))
    stop("Supply a design returned by e4w_prepare/e4w_load_designs.", call. = FALSE)
  reference <- e4w_prepare(design$W0, design$id, design$T, design$size,
    design$region_ids, tolerance = design$checks$tolerance)
  if (!identical(design$n, reference$n)) stop("Design n is inconsistent with W0.", call. = FALSE)
  for (nm in c("W_row", "W_sym")) {
    .e4w_matrix(design[[nm]], nm, reference$n, reference$region_ids)
    if (!identical(dimnames(design[[nm]]), dimnames(reference[[nm]])) ||
        !.e4w_difference(design[[nm]], reference[[nm]], design$checks$tolerance)$within_tolerance)
      stop("Design ", nm, " no longer agrees with W0.", call. = FALSE)
  }
  invisible(design)
}


# Check numerical invertibility of I - rho W_row for both factors.
e4w_check_sar <- function(design, pairs, rcond_min = 1e-10, stop_on_failure = TRUE) {
  .e4w_validate_design(design)
  .e4w_scalar(rcond_min, "rcond_min", .Machine$double.xmin, 1)
  if (rcond_min >= 1) stop("rcond_min must be less than one.", call. = FALSE)
  if (!is.logical(stop_on_failure) || length(stop_on_failure) != 1L || is.na(stop_on_failure))
    stop("stop_on_failure must be TRUE/FALSE.", call. = FALSE)
  if (!is.data.frame(pairs) || !nrow(pairs) || anyDuplicated(names(pairs)) ||
      !all(c("rhoG", "rhoL") %in% names(pairs))) stop("pairs needs rhoG and rhoL columns.", call. = FALSE)
  for (nm in c("rhoG", "rhoL")) if (!is.numeric(pairs[[nm]]) || is.complex(pairs[[nm]]) || !is.null(dim(pairs[[nm]])) ||
                                      any(!is.finite(pairs[[nm]]))) stop("Invalid ", nm, " coefficients.", call. = FALSE)
  if (any(pairs$rhoG < 0) || any(pairs$rhoL > 0)) stop("Require rhoG>=0 and rhoL<=0.", call. = FALSE)
  rows <- vector("list", 2L * nrow(pairs)); k <- 0L
  for (i in seq_len(nrow(pairs))) for (factor in c("rhoG", "rhoL")) {
    k <- k + 1L; rho <- pairs[[factor]][i]
    M <- diag(design$n) - rho * design$W_row
    result <- tryCatch(list(value = rcond(M, norm = "O"), error = NULL),
      error = function(e) list(value = NA_real_, error = conditionMessage(e)))
    value <- result$value; passed <- is.finite(value) && value >= rcond_min
    reason <- if (!is.null(result$error)) paste("rcond failed:", result$error) else
      if (!is.finite(value)) "non-finite reciprocal condition estimate" else
      if (!passed) "singular or below the declared conditioning threshold" else "passed numerical conditioning check"
    rows[[k]] <- data.frame(design_id = design$id, pair_index = i, factor = factor,
      rhoG = pairs$rhoG[i], rhoL = pairs$rhoL[i], rho = rho, rcond_1 = value,
      rcond_min = rcond_min, within_unit_interval = abs(rho) < 1,
      passed = passed, reason = reason, stringsAsFactors = FALSE)
  }
  result <- do.call(rbind, rows); rownames(result) <- NULL
  if (stop_on_failure && any(!result$passed)) {
    condition <- structure(list(message = paste0(design$id, ": SAR conditioning failed; inspect condition$checks."),
      call = NULL, checks = result), class = c("e4w_sar_condition_error", "error", "condition"))
    stop(condition)
  }
  result
}


# Compare spatial matrices after matching their region labels.
e4w_compare_designs <- function(x, y, tolerance = 1e-10) {
  .e4w_validate_design(x); .e4w_validate_design(y)
  .e4w_scalar(tolerance, "tolerance", 0, 1)
  if (tolerance >= 1) stop("tolerance must be less than one.", call. = FALSE)
  gx <- x$geography$geographic_ids; gy <- y$geography$geographic_ids
  use_geo <- !is.null(gx) && !is.null(gy)
  ix <- if (use_geo) gx else x$region_ids
  iy <- if (use_geo) gy else y$region_ids
  .e4w_ids(ix, x$n, "x comparison IDs"); .e4w_ids(iy, y$n, "y comparison IDs")
  same_set <- x$n == y$n && setequal(ix, iy)
  out <- list(x = x$id, y = y$id, tolerance = tolerance,
    comparison_id_basis = if (use_geo) "verified GID_2 crosswalk" else "primary region IDs",
    comparable = same_set, same_region_set = same_set,
    same_original_order = identical(ix, iy), y_index_in_x_order = NULL,
    matrix_comparisons = NULL, equal_within_tolerance = NA,
    reason = if (same_set) "same region set; explicit comparison alignment below" else
      "different region sets or incompatible identifier systems; no matrix equivalence claimed")
  if (!same_set) return(out)
  index <- match(ix, iy); out$y_index_in_x_order <- index
  out$matrix_comparisons <- lapply(c("W0", "W_row", "W_sym"), function(nm)
    .e4w_difference(x[[nm]], y[[nm]][index, index, drop = FALSE], tolerance))
  names(out$matrix_comparisons) <- c("W0", "W_row", "W_sym")
  out$equal_within_tolerance <- all(vapply(out$matrix_comparisons, `[[`, logical(1), "within_tolerance"))
  out
}
