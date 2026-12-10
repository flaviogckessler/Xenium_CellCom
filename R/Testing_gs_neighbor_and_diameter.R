# Install packages
if (!require("BiocManager", quietly = TRUE)){install.packages("BiocManager")}
if (!require("SpatialFeatureExperiment", quietly = TRUE)){BiocManager::install("SpatialFeatureExperiment")}

if (!require("sf", quietly = TRUE)){install.packages("sf")}

if (!require("RGraphSpace", quietly = TRUE)){
  if (!require("remotes", quietly = TRUE)){install.packages("remotes")}
  remotes::install_github("sysbiolab/RGraphSpace", build_vignettes=TRUE)}

# Check versions
if (packageVersion("RGraphSpace") < "1.5.8"){
  message("Need to update 'RGraphSpace' for this vignette")
  remotes::install_github("sysbiolab/RGraphSpace")}

# Load packages
library("RGraphSpace")
library("sf")
library("geos")
library("FNN")
library("SpatialFeatureExperiment")
#################
# Load functions
source("R/gs_diameter_func.R")
source("R/gs_neighbors_diam_func.R")

# Load GS objects
gs_crop4 <- readRDS("data/gs_crop4.rds")
gs_crop3 <- readRDS("data/gs_crop3.rds")
gs_crop2 <- readRDS("data/gs_crop2.rds")
gs_crop1 <- readRDS("data/gs_crop1.rds")

vec_gs <- c(gs_crop1,gs_crop2,gs_crop3,gs_crop4)
#################
df <- data.frame(
  N_nodes = c(length(gs_vertex_attr(gs_crop1)[[1]]),
              length(gs_vertex_attr(gs_crop2)[[1]]),
              length(gs_vertex_attr(gs_crop3)[[1]]),
              length(gs_vertex_attr(gs_crop4)[[1]])),
  Median_diameter = NA,
  N_edges = NA,
  time_diameter = NA,
  time_neighbors = NA,
  row.names = c("gs_crop1", "gs_crop2","gs_crop3","gs_crop4"))
df
#################
# Analyzing gs_diameter() efficiency
for (i in 1:length(vec_gs)) {
  start_time <- Sys.time()
  df[i,]$Median_diameter <- gs_diameter(vec_gs[i][[1]],all.diam = TRUE,FUN = "median")
  end_time <- Sys.time()
  
  # Calculate and store the duration
  duration <- end_time - start_time
  print(duration)
  
  df[i,]$time_diameter <- as.numeric(duration, units = "secs")
}
df
#################
# Analyzing gs_neighbors() efficiency
for (i in 1:length(vec_gs)) {
  start_time <- Sys.time()
  vec_gs[i][[1]] <- gs_neighbors(gs = vec_gs[i][[1]],pct =0.02,k=20,
                                 all.diam = TRUE,pool = 1000,FUN = "median")
  end_time <- Sys.time()
  
  # Calculate and store the duration
  duration <- end_time - start_time
  print(duration)
  
  df[i,]$time_neighbors <- as.numeric(duration, units = "secs")
  df[i,]$N_edges <- length(rownames(gs_edges(vec_gs[i][[1]])))
  print(paste("Number of edges: ",
              length(rownames(gs_edges(vec_gs[i][[1]])))
  ))
}
#########
# Testing functions for uncropped gs:
# gs_diameter()
start_time <- Sys.time()
median_diameter <- gs_diameter(gs,all.diam = TRUE,FUN = "median")
end_time <- Sys.time()

# Calculate and store the duration
duration <- end_time - start_time
sprintf("Total time spent with gs_diameter(): %.3f seconds",as.numeric(duration, units = "secs"))
sprintf("Median diameter: %.8f",median_diameter)

# gs_neighbors()
start_time <- Sys.time()
gs <- gs_neighbors(gs = gs,pct =0.02,k=20,
                               all.diam = TRUE,pool = 1000,FUN = "median")
end_time <- Sys.time()

# Calculate and store the duration
duration <- end_time - start_time
sprintf("Total time spent with gs_neighbors(): %.3f seconds",as.numeric(duration, units = "secs"))
#########