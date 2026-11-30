# 'gs_neighbors()' receives a GraphSpace object that do not has edges and has cell segmentation
# polygons in the nodes slot. The function also receives a dist parameter used defien a buffer region
# in the boundart of the cells.

gs_neighbors_ordlist <- function(gs,dist = 0.0005,k = 10){
  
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

  coords <- cbind(x = nodes[["x"]], y = nodes[["y"]])

  nn_index <- FNN::knn.index(data = coords,
                 k = k,
                 algorithm = "kd_tree")
  
  n <- nrow(nn_index)
  k <- ncol(nn_index)
  
  from <- rep(seq_len(n), times = k)
  to   <- as.vector(nn_index)
  
  geom_seg <- geos::as_geos_geometry(geom)
  
  within_distance <- geos::geos_is_within_distance(
    geom1 = geom_seg[from],
    geom2 = geom_seg[to],
    distance = dist) |> 
    matrix(nrow = n,ncol=k)
  
  neighbors <- lapply(
    asplit(nn_index * within_distance, 1),
    function(x) x[x != 0])
  # The 'neighbor_list' is a 'sgbp' list which contains the indices of the intersected 'sf' objects (neighbors)
  
  # Convert the intersect list with a dataframe containing all the neighbor pairs
  
  edges <- data.frame(
    from = rep(seq_along(neighbors), lengths(neighbors)),
    to   = unlist(neighbors, use.names = FALSE))
  
  edges <- unique(data.frame(
    from = pmin(edges$from, edges$to),
    to   = pmax(edges$from, edges$to)
  ))
  edges <- edges[edges$from != edges$to, ]
  
  edges$from <- RGraphSpace::gs_vertex_attr(gs,"name")[edges$from]
  edges$to <- RGraphSpace::gs_vertex_attr(gs,"name")[edges$to]
  
  
  # Adding edges to the GraphSpace object by cell-cell proximity
  gs_neighbors <- gs |> RGraphSpace::gs_add_edges(edges)
  
  return(gs_neighbors)
}
