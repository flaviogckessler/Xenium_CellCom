#' Add cell-proximity edges to a GraphSpace object
#'
#' Adds an edge for each candidate pair of cell polygons whose minimum
#' geometric distance is at most `dist`. Candidate pairs are obtained from
#' the `k` nearest node coordinates for every cell, so pairs outside those
#' candidate sets are not evaluated.
#'
#' @param gs A `GraphSpace` object whose nodes contain finite numeric `x` and
#'   `y` coordinates and an `sf` geometry column made up of `POLYGON` or
#'   `MULTIPOLYGON` features.
#' @param dist A finite, non-negative numeric scalar giving the maximum
#'   polygon-to-polygon distance for adding an edge, in the coordinate units
#'   of the node geometries. Defaults to `0.0005`.
#' @param k A positive integer smaller than the number of nodes. For each node,
#'   its `k` nearest neighbors in `x`-`y` coordinate space are considered as
#'   candidate edge endpoints. Defaults to `20`.
#'
#' @return A `GraphSpace` object with qualifying, unique, loop-free edges
#'   added, or the input object unchanged when no candidate pair qualifies.
#'
#' @details
#'   Increasing `k` broadens the candidate search but also increases computational
#'   cost. A qualifying polygon pair may be missed if neither polygon is among
#'   the other's `k` nearest neighbors based on node coordinates.
#'
#'   `dist` is an absolute distance threshold expressed in the coordinate units
#'   of the cell geometries. Two cells are considered neighbors when the distance
#'   between their polygons is no greater than `dist`. This threshold accounts
#'   for small gaps between segmentation polygons, which may not overlap even
#'   when the corresponding cells are biologically adjacent.
#'
#'   Because `dist` is expressed in coordinate units, it is affected by spatial
#'   normalization. If a cropped `GraphSpace` object is normalized, `dist` must
#'   be rescaled to match the normalized geometries.
#'
#' @export
gs_neighbors <- function(gs, dist = 0.0005, k = 20) {
  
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
  if (!is.numeric(dist) || length(dist) != 1L ||
      !is.finite(dist) || dist < 0) {
    stop("'dist' must be a finite non-negative number.", call. = FALSE)
  }

  nodes <- RGraphSpace::gs_nodes(gs)
  if (!all(c("x", "y") %in% names(nodes)) ||
      !all(vapply(list(nodes[["x"]], nodes[["y"]]), function(x) {
        is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
      }, logical(1)))) {
    stop("'gs' must have finite numeric node coordinates in 'x' and 'y'.",
         call. = FALSE)
  }
  if (!is.numeric(k) || length(k) != 1L || !is.finite(k) ||
      k != floor(k) || k < 1L || k >= nrow(nodes)) {
    stop("'k' must be a positive integer smaller than the number of nodes.",
         call. = FALSE)
  }
  if (!any(vapply(nodes, inherits, logical(1), what = "sfc"))) {
    stop("'gs' must have a spatial geometry column for the nodes.",
         call. = FALSE)
  }

  geom <- sf::st_geometry(sf::st_as_sf(nodes))
  polygon_types <- c("POLYGON", "MULTIPOLYGON")
  if (!inherits(geom, c("sfc_POLYGON", "sfc_MULTIPOLYGON")) &&
      !all(sf::st_geometry_type(geom) %in% polygon_types)) {
    stop("Node geometry must consist of POLYGON or MULTIPOLYGON features.",
         call. = FALSE)
  }
  # -------------------------------------------------------------------------

  n <- as.double(nrow(nodes))
  if (n > floor(sqrt(2^53))) {
    stop("Too many nodes to encode distinct pairs exactly.", call. = FALSE)
  }

  coords <- cbind(x = nodes[["x"]], y = nodes[["y"]])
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
      geom_seg[lo[keep]], geom_seg[hi[keep]], distance = dist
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
  # RGraphSpace 1.5.8 checks for existing edges one pair at a time when
  # is.simplified is TRUE, repeatedly resolving names against all vertices.
  # For an edgeless input these checks cannot find anything: the pairs above
  # are already unique and loop-free. Let the public insertion method build
  # and validate the edge table without this redundant simplification pass.
  # Restore the entire parameter list; only this local copy is changed.
  # For inputs with edges retain the standard parallel-edge/attribute policy.
  if (igraph::ecount(RGraphSpace::gs_graph(gs)) == 0L) {
    pars <- gs@pars
    gs@pars$is.simplified <- FALSE
    gs <- RGraphSpace::gs_add_edges(gs, edges)
    gs@pars <- pars
    return(gs)
  }
  RGraphSpace::gs_add_edges(gs, edges)
}
