source("R/gs_diameter_func.R")

#' Add diameter-scaled cell-proximity edges to a GraphSpace object
#'
#' Estimates a representative maximum cell-polygon diameter with
#' [gs_diameter()], multiplies it by `pct`, and uses the resulting distance as
#' the polygon-to-polygon proximity threshold. Edges are added only for pairs
#' included among the `k` nearest node-coordinate candidates.
#'
#' @param gs A `GraphSpace` object whose nodes contain finite numeric `x` and
#'   `y` coordinates and planar `POLYGON` or `MULTIPOLYGON` cell geometries with
#'   finite X and Y coordinates.
#' @param pct A finite, non-negative numeric scalar multiplying the representative
#'   cell diameter. For example, `0.02` uses two percent of the diameter. Values
#'   greater than one are permitted and represent multiples of the diameter.
#' @param k A positive integer smaller than the number of nodes. For each node,
#'   its `k` nearest neighbors in `x`-`y` coordinate space are candidate edge
#'   endpoints. Defaults to `20`.
#' @param all.diam A single non-missing logical value passed to [gs_diameter()].
#'   If `TRUE`, every cell is used to estimate the representative diameter. If
#'   `FALSE`, `pool` cells are sampled unless the object has no more than `pool`
#'   cells. Defaults to `FALSE`.
#' @param pool A positive integer giving the diameter-estimation sample size when
#'   `all.diam = FALSE`. Defaults to `1000`.
#' @param FUN The diameter-summary function. Accepted values are `"mean"`,
#'   `"median"`, `mean`, and `median`; these are resolved explicitly to
#'   [base::mean()] and [stats::median()], respectively. Defaults to
#'   [stats::median()].
#'
#' @return A `GraphSpace` object with qualifying, unique, loop-free edges added.
#'   Existing edges are retained. If no candidate pair qualifies, the input
#'   object is returned unchanged.
#'
#' @details
#' The global proximity threshold is `pct * diameter`, where `diameter` is the
#' mean or median maximum Feret diameter returned by [gs_diameter()]. A candidate
#' pair qualifies when the minimum Euclidean distance between its polygons is no
#' greater than this threshold. The threshold is a total allowed gap; the
#' function does not explicitly buffer the polygons and is not cell-pair-specific.
#'
#' This relative rule is invariant to translation, rotation, and uniform spatial
#' scaling when node coordinates and geometries are transformed consistently and
#' the same cells contribute to the diameter estimate. It is not guaranteed to
#' be invariant to anisotropic scaling. Cropping can also change the estimate by
#' changing the cell population.
#'
#' When `all.diam = FALSE`, random sampling can produce slightly different
#' thresholds and edge sets across calls. Using `all.diam = TRUE` avoids this
#' sampling variation. Candidate selection is also approximate: qualifying pairs
#' can be missed when neither cell is among the other's `k` nearest node
#' coordinates. Increasing `k` reduces this risk at additional computational
#' cost.
#'
#' The function only adds edges; it does not remove existing edges that fail the
#' diameter-scaled rule. Consequently, use an edgeless input when the returned
#' graph must contain only edges defined by this rule. Distances are planar, and
#' longitude/latitude geometries are rejected.
#'
#' @seealso [gs_diameter()], [gs_neighbors()]
#' @export
gs_neighbors_diam <- function(gs, pct = 0.02, k = 20,
                              all.diam = FALSE, pool = 1000,
                              FUN = stats::median) {
  
  # ---- Validate dependencies and inputs -----------------------------------
  packages <- c("RGraphSpace", "FNN", "geos", "sf", "igraph")
  unavailable <- packages[!vapply(packages, requireNamespace, logical(1),
                                  quietly = TRUE)]
  if (length(unavailable)) {
    stop("Required packages could not be loaded: ",
         paste(unavailable, collapse = ", "), call. = FALSE)
  }

  if (!inherits(gs, "GraphSpace")) {
    stop("'gs' must be a GraphSpace object.", call. = FALSE)
  }
  if (!is.numeric(pct) || length(pct) != 1L || !is.finite(pct) || pct < 0) {
    stop("'pct' must be a finite non-negative number.", call. = FALSE)
  }
  if (!is.logical(all.diam) || length(all.diam) != 1L || is.na(all.diam)) {
    stop("'all.diam' must be either TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(pool) || length(pool) != 1L || !is.finite(pool) ||
      pool != floor(pool) || pool < 1L) {
    stop("'pool' must be a positive integer.", call. = FALSE)
  }

  allowed_functions <- list(mean = base::mean, median = stats::median)
  FUN_expression <- substitute(FUN)
  FUN_name <- if (is.symbol(FUN_expression)) {
    as.character(FUN_expression)
  } else {
    NULL
  }
  if (length(FUN_name) == 1L && FUN_name %in% names(allowed_functions)) {
    FUN <- allowed_functions[[FUN_name]]
  } else if (is.character(FUN) && length(FUN) == 1L &&
             FUN %in% names(allowed_functions)) {
    FUN <- allowed_functions[[FUN]]
  }
  if (!identical(FUN, base::mean) &&
      !identical(FUN, stats::median)) {
    stop("FUN must be either mean or median.", call. = FALSE)
  }

  nodes <- RGraphSpace::gs_nodes(gs)
  if (!base::all(c("x", "y") %in% names(nodes)) ||
      !base::all(vapply(list(nodes[["x"]], nodes[["y"]]), function(x) {
        is.numeric(x) && is.null(dim(x)) && base::all(is.finite(x))
      }, logical(1)))) {
    stop("'gs' must have finite numeric node coordinates in 'x' and 'y'.",
         call. = FALSE)
  }
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) ||
      k != floor(k) || k < 1L || k >= nrow(nodes)) {
    stop("'k' must be a positive integer smaller than the number of nodes.",
         call. = FALSE)
  }
  if (!base::any(vapply(nodes, inherits, logical(1), what = "sfc"))) {
    stop("'gs' must have a spatial geometry column for the nodes.",
         call. = FALSE)
  }

  geom <- RGraphSpace::gs_geometry(gs)
  if (!inherits(geom, "sfc") || length(geom) == 0L) {
    stop("'gs' must contain at least one cell geometry.", call. = FALSE)
  }
  if (length(geom) != nrow(nodes)) {
    stop("The number of cell geometries must match the number of nodes.",
         call. = FALSE)
  }
  geometry_types <- as.character(sf::st_geometry_type(geom))
  if (!base::all(geometry_types %in% c("POLYGON", "MULTIPOLYGON"))) {
    stop("Node geometry must consist of POLYGON or MULTIPOLYGON features.",
         call. = FALSE)
  }
  if (isTRUE(sf::st_is_longlat(geom))) {
    stop("Cell geometries must use planar coordinates; longitude/latitude ",
         "coordinates are not supported.", call. = FALSE)
  }
  finite_coordinates <- vapply(geom, function(feature) {
    if (sf::st_is_empty(feature)) {
      return(TRUE)
    }
    geometry_coordinates <- sf::st_coordinates(feature)[
      , c("X", "Y"), drop = FALSE
    ]
    base::all(is.finite(geometry_coordinates))
  }, FUN.VALUE = logical(1))
  if (!base::all(finite_coordinates)) {
    stop("Cell geometries must contain finite X and Y coordinates.",
         call. = FALSE)
  }
  # -------------------------------------------------------------------------
  message("Calculating cell diameters...")
  
  diameter <- gs_diameter(gs = gs, all.diam = all.diam, pool = pool, FUN = FUN)
  message(sprintf("Summarized diameter is %.3f",diameter))
  
  
  if (!is.numeric(diameter) || length(diameter) != 1L ||
      !is.finite(diameter) || diameter < 0) {
    stop("The representative cell diameter must be a finite non-negative number.",
         call. = FALSE)
  }
  
  proximity_threshold <- pct * diameter
  message(sprintf("Proximity threshold = diameter * pct = %.3f",proximity_threshold))
  
  if (!is.finite(proximity_threshold)) {
    stop("The diameter-scaled proximity threshold must be finite.",
         call. = FALSE)
  }
  
  n <- as.double(nrow(nodes))
  if (n > floor(sqrt(2^53))) {
    stop("Too many nodes to encode distinct pairs exactly.", call. = FALSE)
  }

  coords <- cbind(x = nodes[["x"]], y = nodes[["y"]])
  message(sprintf("Filtering by calculating the k-nearest neighbors by cells centroid, k = %i",k))
  nn_index <- FNN::knn.index(coords, k = k, algorithm = "kd_tree")
  block_size <- 200000L
  rows_per_block <- max(1L, block_size %/% k)

  # Keep candidate storage bounded instead of materializing and hashing all
  # n*k pair keys. Within a block, test each unordered pair only once. A pair
  # crossing blocks may be tested twice; deduplicate accepted pairs below.
  # Traversal in row/neighbor-rank order retains the original edge order.
  geom_seg <- geos::as_geos_geometry(geom)
  starts <- seq.int(1L, n, by = rows_per_block)
  accepted <- vector("list", length(starts))
  
  message(sprintf("Testing the cell pairs candidates considering cell boundaries..."))
  for (i in seq_along(starts)) {
    start <- starts[i]
    rows <- seq.int(start, min(start + rows_per_block - 1L, n))
    from <- rep(rows, each = k)
    to <- as.vector(t(nn_index[rows, , drop = FALSE]))
    lo <- pmin(from, to)
    hi <- pmax(from, to)
    keys <- (lo - 1) * n + (hi - 1)
    keep <- which(lo != hi & !duplicated(keys))
    within_distance <- geos::geos_is_within_distance(
      geom_seg[lo[keep]], geom_seg[hi[keep]],
      distance = proximity_threshold
    )
    accepted[[i]] <- keys[keep[which(within_distance)]]
  }
  rm(nn_index, geom_seg, from, to, lo, hi, keys, keep, within_distance)

  keys <- unique(unlist(accepted, use.names = FALSE))
  rm(accepted)
  if (!length(keys)) {
    return(gs)
  }

  vertex_names <- RGraphSpace::gs_vertex_attr(gs, "name")
  edges <- data.frame(
    from = vertex_names[keys %/% n + 1],
    to = vertex_names[keys %% n + 1]
  )
  
  message("Setting edges to the GraphSpace object...")
  
  RGraphSpace::gs_set_edges(x = gs, value = edges, directed = FALSE,
                            simplify = TRUE)
}
