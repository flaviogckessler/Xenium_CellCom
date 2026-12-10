#' Estimate a representative cell-polygon diameter
#'
#' Calculates the maximum Euclidean diameter of cell polygons in a
#' `GraphSpace` object and summarizes the cell-level diameters with the mean or
#' median. Diameters can be calculated from all cells or from a random sample.
#'
#' @param gs A `GraphSpace` object containing planar cell geometries represented
#'   by `POLYGON` or `MULTIPOLYGON` features with finite X and Y coordinates.
#' @param all.diam A single non-missing logical value. If `TRUE`, diameters are
#'   calculated for every cell. If `FALSE`, `pool` cells are sampled unless the
#'   object contains no more than `pool` cells, in which case all cells are used.
#' @param pool A positive integer giving the number of cells sampled without
#'   replacement when `all.diam = FALSE`. Defaults to `1000`.
#' @param FUN The function used to summarize the cell-level diameters. Accepted
#'   values are `"mean"`, `"median"`, `mean`, and `median`; these are resolved
#'   explicitly to [base::mean()] and [stats::median()], respectively. Defaults
#'   to [stats::median()].
#'
#' @return A numeric scalar containing the mean or median cell diameter in the
#'   coordinate units of the geometries. Empty geometries are omitted from the
#'   summary. Coordinates normalized before the call produce normalized,
#'   dimensionless diameters.
#'
#' @details
#' For each selected cell, the function computes its convex hull and returns the
#' greatest pairwise Euclidean distance between the unique hull vertices. This
#' is the maximum Feret diameter; for a `MULTIPOLYGON`, it may span separate
#' polygon components. Longitude/latitude geometries are rejected because the
#' distance calculation assumes a planar coordinate system.
#'
#' When `all.diam = FALSE`, sampling uses the current R random-number state and the
#' returned value is a sample-based estimate of the full collection's summary.
#' The function requires the `RGraphSpace` and `sf` packages.
#'
#' @export
gs_diameter <- function(gs, all.diam= FALSE, pool = 1000, FUN = stats::median) {
  
  # ---- Validate dependencies and inputs -----------------------------------
  packages <- c("RGraphSpace", "sf")
  unavailable <- packages[!vapply(packages, requireNamespace, logical(1),
                                  quietly = TRUE)]
  if (length(unavailable)) {
    stop("Required packages could not be loaded: ",
         paste(unavailable, collapse = ", "), call. = FALSE)
  }
  
  if (!(inherits(gs, "GraphSpace") || inherits(gs,"GraphSpaceExperiment"))) {
    stop("'gs' must be a GraphSpace object.", call. = FALSE)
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
  
  # Convert supported bare names and character strings to package functions
  if (length(FUN_name) == 1L && FUN_name %in% names(allowed_functions)) {
    FUN <- allowed_functions[[FUN_name]]
  } else if (is.character(FUN)) {
    FUN <- match.arg(FUN, names(allowed_functions))
    FUN <- allowed_functions[[FUN]]
  }
  
  # Validate function
  if (!identical(FUN, base::mean) &&
      !identical(FUN, stats::median)) {
    stop("FUN must be either mean or median.", call. = FALSE)
  }
  
  #geom <- RGraphSpace::gs_geometry(gs)
  geom <- sf::st_geometry(sf::st_as_sf(RGraphSpace::gs_nodes(gs)))
  if (!inherits(geom, "sfc") || length(geom) == 0L) {
    stop("'gs' must contain at least one cell geometry.", call. = FALSE)
  }
  geometry_types <- as.character(sf::st_geometry_type(geom))
  if (!base::all(geometry_types %in% c("POLYGON", "MULTIPOLYGON"))) {
    stop("Cell geometries must consist of POLYGON or MULTIPOLYGON features.",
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
  
  if(length(geom)<=pool){
    message("The pool is larger than the total number of cells...")
    all.diam = TRUE
  }
  
  if(all.diam){
    message(sprintf("Calculating the diameter of all cells [%i cells] ",length(geom)))
    
    #####################################
    # Calculate convex hulls
    hulls <- sf::st_convex_hull(geom)
    
    # Calculate the diameter of each geometry
    diameters <- vapply(hulls, function(hull) {
      
      if (sf::st_is_empty(hull)) {
        return(NA_real_)
      }
      
      coords <- sf::st_coordinates(hull)[, c("X", "Y"), drop = FALSE]
      coords <- unique(coords)
      
      if (nrow(coords) == 1L) {
        return(0)
      }
      
      max(stats::dist(coords))
      
    }, FUN.VALUE = numeric(1))
    #####################################
  }else{
    message(sprintf("Calculating the diameter of the pooled cells [%i cells] ",pool))
    #set.seed(13)
    geom<-sample(geom, size = pool, replace = FALSE)
    
    #####################################
    # Calculate convex hulls
    hulls <- sf::st_convex_hull(geom)
    
    # Calculate the diameter of each geometry
    diameters <- vapply(hulls, function(hull) {
      
      if (sf::st_is_empty(hull)) {
        return(NA_real_)
      }
      
      coords <- sf::st_coordinates(hull)[, c("X", "Y"), drop = FALSE]
      coords <- unique(coords)
      
      if (nrow(coords) == 1L) {
        return(0)
      }
      
      max(stats::dist(coords))
      
    }, FUN.VALUE = numeric(1))
    #####################################
  }
  # Apply function
  return(FUN(diameters, na.rm = TRUE))
}
