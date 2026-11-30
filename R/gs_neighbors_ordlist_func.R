# 'gs_neighbors()' receives a GraphSpace object that do not has edges and has cell segmentation
# polygons in the nodes slot. The function also receives a dist parameter used defien a buffer region
# in the boundart of the cells.

gs_neighbors_ordlist <- function(gs,dist = 0.0005,k = 10){
  
  library(FNN)
  library(geos)
  library(sf)
  
  nodes <-gs_nodes(gs)
  coords <- nodes[,c("x","y")]
  
  nn_index <- FNN::knn.index(data = coords,
                 k = k,
                 algorithm = "kd_tree")
  
  n <- nrow(nn_index)
  k <- ncol(nn_index)
  
  from <- rep(seq_len(n), times = k)
  to   <- as.vector(nn_index)
  
  nodes<-st_as_sf(nodes)
  geom_seg <- geos::as_geos_geometry(st_geometry(nodes))
  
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
  
  edges$from <- gs_vertex_attr(gs,"name")[edges$from]
  edges$to <- gs_vertex_attr(gs,"name")[edges$to]
  
  
  # Adding edges to the GraphSpace object by cell-cell proximity
  gs_neighbors <- gs |> gs_add_edges(edges)
  
  return(gs_neighbors)
}
