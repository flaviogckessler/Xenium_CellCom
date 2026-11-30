# Add proximity edges between cell polygons using centroid kNN candidates.

gs_neighbors_ordlist2 <- function(gs, dist = 0.0005, k = 10) {
  
  # ---- Validate dependencies and inputs -----------------------------------
  packages <- c("RGraphSpace", "FNN", "geos", "sf")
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

  # Encode unordered pairs as exact integers stored in doubles. Traverse each
  # row in neighbor-rank order so unique() preserves the original edge order.
  candidate_keys <- numeric(length(nn_index))
  next_key <- 1
  for (start in seq.int(1L, n, by = rows_per_block)) {
    rows <- seq.int(start, min(start + rows_per_block - 1L, n))
    from <- rep(rows, each = k)
    to <- as.vector(t(nn_index[rows, , drop = FALSE]))
    keys <- (pmin(from, to) - 1) * n + (pmax(from, to) - 1)
    end <- next_key + length(keys) - 1
    candidate_keys[seq.int(next_key, end)] <- keys
    next_key <- end + 1
  }
  edge_keys <- unique(candidate_keys)
  rm(candidate_keys, nn_index)

  geom_seg <- geos::as_geos_geometry(geom)
  starts <- seq.int(1L, length(edge_keys), by = block_size)
  accepted <- vector("list", length(starts))
  for (i in seq_along(starts)) {
    start <- starts[i]
    keys <- edge_keys[seq.int(start, min(start + block_size - 1, length(edge_keys)))]
    from <- keys %/% n + 1
    to <- keys %% n + 1
    non_loop <- which(from != to)
    within_distance <- geos::geos_is_within_distance(
      geom_seg[from[non_loop]], geom_seg[to[non_loop]], distance = dist
    )
    accepted[[i]] <- keys[non_loop[which(within_distance)]]
  }

  keys <- unlist(accepted, use.names = FALSE)
  if (!length(keys)) {
    return(gs)
  }

  vertex_names <- RGraphSpace::gs_vertex_attr(gs, "name")
  edges <- data.frame(
    from = vertex_names[keys %/% n + 1],
    to = vertex_names[keys %% n + 1]
  )
  RGraphSpace::gs_add_edges(gs, edges)
}
