gs_pintersect <- function(gs,dist=0.0005){
  intersection <- sf::st_intersection(sf::st_geometry(st_as_sf(gs_nodes(gs)[gs_edges(gs)$name1,])) 
                      |> sf::st_buffer(dist),
                      sf::st_geometry(st_as_sf(gs_nodes(gs)[gs_edges(gs)$name2,])) 
                      |> sf::st_buffer(dist),
                      by_element = TRUE) 
  points<- intersection |> st_point_on_surface()
  
  gs_edge_attr(gs, "intersection") <- intersection
  gs_edge_attr(gs, "itersec_p_x") <- sf::st_coordinates(points)[,1]
  gs_edge_attr(gs, "itersec_p_y") <- sf::st_coordinates(points)[,2]
  
  return(gs)
}