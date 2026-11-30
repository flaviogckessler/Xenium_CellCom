# reference tutorial: https://sysbiolab.github.io/RGraphSpace/articles/nested-geometries.html

# Install packages
if (!require("BiocManager", quietly = TRUE)){install.packages("BiocManager")}
if (!require("SpatialFeatureExperiment", quietly = TRUE)){BiocManager::install("SpatialFeatureExperiment")}

install.packages("rJava", type = "source")
if (!require("RBioFormats", quietly = TRUE)){BiocManager::install("RBioFormats")}
if (!require("sf", quietly = TRUE)){install.packages("sf")}
if (!require("sfarrow", quietly = TRUE)){install.packages("sfarrow")}
if (!require("terra", quietly = TRUE)){install.packages("terra")}

if (!require("RGraphSpace", quietly = TRUE)){
  if (!require("remotes", quietly = TRUE)){install.packages("remotes")}
  remotes::install_github("sysbiolab/RGraphSpace", build_vignettes=TRUE)}

# Check versions
if (packageVersion("RGraphSpace") < "1.5.4"){
  message("Need to update 'RGraphSpace' for this vignette")
  remotes::install_github("sysbiolab/RGraphSpace")}

# Load packages
library("RGraphSpace")
library("SpatialFeatureExperiment")
library("sf")
library("terra")
library("patchwork")
#################
# Batch:
# Download output files in a 'localdir' directory
#wget https://cf.10xgenomics.com/samples/xenium/2.0.0/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE/Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_outs.zip

# Extract the outputs
#unzip Xenium_V1_Human_Colon_Cancer_P2_CRC_Add_on_FFPE_outs.zip
#################

# Set path to data directory
localdir <- "XeniumData/"

# Load data from 'localdir'
sfe <- readXenium(localdir, segmentations = c("cell", "nucleus"), flip = "none")

# Assign unique symbols to rownames
rownames(sfe) <-  make.unique(rowData(sfe)$Symbol)

####################################
# Xenium 'morphology_focus' is a 4-channel fluorescence image:
# [[1]] DAPI                         (nuclei)
# [[2]] ATP1A1 / E-Cadherin / CD45   (cell boundaries)
# [[3]] 18S rRNA                     (cytoplasm)
# [[4]] alphaSMA / Vimentin          (stroma)

# The downloaded image is an OME-TIFF pyramid consisting of four 
# files, each containing multiple resolution levels
bfi <- SpatialExperiment::getImg(sfe, image_id = "morphology_focus")

# Check resolution levels: 
# Smaller index = finer resolution (1L = full, 4L = coarse)
RBioFormats::read.metadata(imgSource(bfi))

# Extract one pyramid level and write it to disk at 4L
# (we used 2L resolution for the plots in this tutorial)
sri <- toSpatRasterImage(bfi, resolution = 4L)

# Read the extracted level as a SpatRaster, keeping the raster 
# data on disk until accessed
r_spat <- terra::rast(imgSource(sri))

# Quick visual check, rotated 90° clockwise. 
# We down-sample BEFORE rotating: Transforming the full-resolution 
# raster can cause a crash or memory overflow.
r_small <- terra::spatSample(r_spat, size = 4e5, 
                             method = "regular", as.raster = TRUE)
terra::plotRGB(terra::trans(terra::flip(r_small, "vertical")),
               r = 3, g = 2, b = 1, stretch = "lin")

####################################
# Creating a GraphSpace object
# Coerce 'SpatialFeatureExperiment' to 'GraphSpace'
gs <- as.GraphSpace(sfe, assay = "counts")

# Attach tissue image and geometries
# Add tissue image
gs_image(gs) <- r_spat

# Micrometers per image pixel, from the image resolution
um_per_px <- terra::xres(r_spat)

# Image pixels per coordinate unit (coordinates are in micrometers)
px_per_um <- 1 / um_per_px
px_per_um

# Scale factor: image pixels per coordinate unit
gs_scale_factor(gs) <- px_per_um

# For this dataset, one coordinate unit is one micrometer
gs_coords_unit(gs) <- c(um = 1) 

# Equivalent shorthand:
# gs_coords_unit(gs) <- "um"

gs
##################################################
# Normalize node coordinates to the image space
# -- this may take a few secs due to the large number of geometries!
gs <- normalizeGraphSpace(gs, mar = 0, norm.geometry = TRUE)

# Rotate to match the tissue image orientation shown above
gs <- rotateGraphSpace(gs, clockwise = TRUE)
##################################################
# Spatial Feature Visualization
# Inspect the data range
# log2(range(gs_fdata(gs)) + 1)

# Set color palette and data range for use across plots
cpal <- hcl.colors(100, palette = "Spectral", rev = T)
data_range <- c(0, 7)

# Set a reusable theme
my_theme <- theme_gspace_coords(theme = "th3", is_norm = TRUE, 
                                xlab = "Tissue coordinates 1", ylab = "Tissue coordinates 2")
##################################################
# Plot uncropped gs
# Plot node-level PIGR expression over the tissue image; 
# a box marks the region of interest
p <- ggplot(gs) + 
  annotation_gspace_image(gs, rgb_channels = c(NA, NA, 3)) + 
  geom_nodespace(mapping = aes(colour = log2(PIGR + 1), 
                               alpha = as.numeric(PIGR > 0)  ), size = 0.3, pch = 19) +
  scale_colour_continuous(palette = cpal, limits = data_range) +
  scale_alpha_identity() + my_theme +
  labs(title = paste0("N° of nodes: ",length(gs_vertex_attr(gs)[[1]]))) +
  annotate("rect", 
           xmin = 0.5, xmax = 0.8, 
           ymin = 0.3, ymax = 0.65, 
           colour = "white", fill = NA, 
           lty = "21", lwd = 1)

p
rm(bfi,e,r_small,r_spat,sfe,sri)
##################################################
# Start cropping
############## 
# CROP 1
##############
# Crop to the marked region and re-normalize coordinates to the new space
gs_crop1 <- cropGraphSpace(gs, 
                           xmin = 0.5, xmax = 0.8, 
                           ymin = 0.3, ymax = 0.65)
gs_crop1 <- normalizeGraphSpace(gs_crop1, mar = 0, norm.geometry = TRUE)
gs_crop1 <- rotateGraphSpace(gs_crop1, clockwise = TRUE)

# Plot the cropped region; a second box marks the next crop
p1 <- ggplot(gs_crop1) + 
  annotation_gspace_image(gs_crop1, rgb_channels = c(NA, NA, 3)) + 
  geom_nodespace(mapping = aes(colour = log2(PIGR + 1), 
                               alpha = as.numeric(PIGR > 0)), size = 0.7, pch = 19) +
  scale_colour_continuous(palette = cpal, limits = data_range) +
  scale_alpha_identity() + my_theme +
  labs(title = paste0("N° of nodes: ",length(gs_vertex_attr(gs_crop1)[[1]]))) +
  annotate("rect", 
           xmin = 0.2, xmax = 0.7, 
           ymin = 0.4, ymax = 0.9, 
           fill = NA, colour = "white", 
           lty = "21", lwd = 1)
#p1
############## 
# CROP 2
##############
# Crop to the smaller region and re-normalize coordinates
gs_crop2 <- cropGraphSpace(gs_crop1, 
                           xmin = 0.2, xmax = 0.7, 
                           ymin = 0.4, ymax = 0.9)
gs_crop2 <- normalizeGraphSpace(gs_crop2, mar = 0, norm.geometry = TRUE)
gs_crop2 <- rotateGraphSpace(gs_crop2, clockwise = TRUE)

p2 <- ggplot(gs_crop2) + 
  geom_sf( aes(geometry = cell_geometry, fill = log2(PIGR + 1) ), 
           colour = adjustcolor("white", 1)) +
  geom_nodespace(colour = "black", size = 0.1, pch = 19) +
  scale_fill_continuous(palette = cpal, limits = data_range) +
  labs(title = paste0("N° of nodes: ",length(gs_vertex_attr(gs_crop2)[[1]]))) +
  my_theme + annotate("rect", 
                      xmin = 0.2, xmax = 0.7, 
                      ymin = 0.2, ymax = 0.7, 
                      fill = NA, colour = "white", 
                      lty = "21", lwd = 1) 
#p2
############## 
# CROP 3
##############
# Crop to the smaller region and re-normalize coordinates
gs_crop3 <- cropGraphSpace(gs_crop2, 
                           xmin = 0.2, xmax = 0.7, 
                           ymin = 0.2, ymax = 0.7)
gs_crop3 <- normalizeGraphSpace(gs_crop3, mar = 0, norm.geometry = TRUE)
gs_crop3 <- rotateGraphSpace(gs_crop3, clockwise = TRUE)

p3 <- ggplot(gs_crop3) + 
  geom_sf( aes(geometry = cell_geometry, fill = log2(PIGR + 1) ), 
           colour = adjustcolor("white", 1)) +
  geom_nodespace(colour = "black", size = 0.1, pch = 19) +
  scale_fill_continuous(palette = cpal, limits = data_range) +
  labs(title = paste0("N° of nodes: ",length(gs_vertex_attr(gs_crop3)[[1]]))) +
  my_theme + annotate("rect", 
                      xmin = 0.2, xmax = 0.6, 
                      ymin = 0.2, ymax = 0.6, 
                      fill = NA, colour = "red", 
                      lty = "21", lwd = 1) 
#p3
############## 
# CROP 4
##############
# Crop to the smaller region and re-normalize coordinates
gs_crop4 <- cropGraphSpace(gs_crop3, 
                           xmin = 0.2, xmax = 0.6, 
                           ymin = 0.2, ymax = 0.6)
gs_crop4 <- normalizeGraphSpace(gs_crop4, mar = 0, norm.geometry = TRUE)
gs_crop4 <- rotateGraphSpace(gs_crop4, clockwise = TRUE)

gs_crop4<-updateGraphSpace(gs_crop4)
p4 <- ggplot(gs_crop4) + 
  geom_sf( aes(geometry = cell_geometry, fill = log2(PIGR + 1) ), 
           colour = adjustcolor("white", 1)) +
  geom_nodespace(colour = "black", size = 0.1, pch = 19) +
  scale_fill_continuous(palette = cpal, limits = data_range) +
  labs(title = paste0("N° of nodes: ",length(gs_vertex_attr(gs_crop4)[[1]])))
#p4
##################################################
saveRDS(gs_crop4, file = "data/gs_crop4.rds")
saveRDS(gs_crop3, file = "data/gs_crop3.rds")
saveRDS(gs_crop2, file = "data/gs_crop2.rds")
saveRDS(gs_crop1, file = "data/gs_crop1.rds")
##################################################
source("R/gs_neighbors_func.R")

df <- data.frame(
  N_nodes = c(length(gs_vertex_attr(gs)[[1]]),
              length(gs_vertex_attr(gs_crop1)[[1]]),
              length(gs_vertex_attr(gs_crop2)[[1]]),
              length(gs_vertex_attr(gs_crop3)[[1]]),
              length(gs_vertex_attr(gs_crop4)[[1]])),
  N_edges = NA,
  time = NA,
  row.names = c("gs", "gs_crop1", "gs_crop2","gs_crop3","gs_crop4"))
df
##################################################
library(dplyr)
prox_threshold <- 0.0005
##################################################
start_time <- Sys.time()
gs_crop4 <- gs_neighbors(gs_crop4,dist = prox_threshold)
end_time <- Sys.time()

# Calculate and store the duration
duration <- end_time - start_time
print(duration)

df["gs_crop4",]$time <- as.numeric(duration, units = "secs")
df["gs_crop4",]$N_edges <- length(rownames(gs_edges(gs_crop4)))
################
start_time <- Sys.time()
gs_crop3 <- gs_neighbors(gs_crop3,dist = prox_threshold)
end_time <- Sys.time()

# Calculate and store the duration
duration <- end_time - start_time
print(duration)

df["gs_crop3",]$time <- as.numeric(duration, units = "secs")
df["gs_crop3",]$N_edges <- length(rownames(gs_edges(gs_crop3)))
################
start_time <- Sys.time()
gs_crop2 <- gs_neighbors(gs_crop2,dist = prox_threshold)
end_time <- Sys.time()

# Calculate and store the duration
duration <- end_time - start_time
print(duration)

df["gs_crop2",]$time <- as.numeric(duration, units = "secs")
df["gs_crop2",]$N_edges <- length(rownames(gs_edges(gs_crop2)))
################
start_time <- Sys.time()
gs_crop1 <- gs_neighbors(gs_crop1,dist = prox_threshold)
end_time <- Sys.time()

# Calculate and store the duration
duration <- end_time - start_time
print(duration)

df["gs_crop1",]$time <- as.numeric(duration, units = "secs")
df["gs_crop1",]$N_edges <- length(rownames(gs_edges(gs_crop1)))
##################################################
df<-df[-1,]

ggplot(df, aes(x = N_nodes, y = time)) +
  geom_line() +
  geom_point() +
  labs(x="N° of nodes", y="Time (s)")

ggplot(df, aes(x = N_nodes, y = N_edges)) +
  geom_line() +
  geom_point() +
  labs(x="N° of nodes", y="N° of edges")

View(gs_crop4@edges)

library(igraph)

df$mean_degree <- c(mean(degree(gs_crop1@graph, mode = "all")),
                    mean(degree(gs_crop2@graph, mode = "all")),
                    mean(degree(gs_crop3@graph, mode = "all")),
                    mean(degree(gs_crop4@graph, mode = "all")))
df

ggplot(df, aes(x = N_nodes, y = mean_degree)) +
  geom_line() +
  geom_point() +
  labs(x="N° of nodes", y="Average degree")
##################################################
source("R/gs_neighbors_ordlist_func.R")
df$time_ordlist <- NA
vec_gs <- c(gs_crop1,gs_crop2,gs_crop3,gs_crop4)

for (i in 1:length(vec_gs)) {
  start_time <- Sys.time()
  vec_gs[i][[1]] <- gs_neighbors_ordlist(vec_gs[i][[1]],dist = prox_threshold,k=10)
  end_time <- Sys.time()
  
  # Calculate and store the duration
  duration <- end_time - start_time
  print(duration)
  
  df[i,]$time_ordlist <- as.numeric(duration, units = "secs")
  print(paste("Number of edges: ",
              length(rownames(gs_edges(vec_gs[i][[1]])))
  ))
}

df_long <- tidyr::pivot_longer(
  df,
  cols = c(time, time_ordlist),
  names_to = "method",
  values_to = "elapsed_time"
)

g<-ggplot(df_long, aes(x = N_nodes, y = elapsed_time, color = method)) +
  geom_point(size = 3) +
  geom_line(linewidth = 0.8) +
  labs(
    x = "Number of nodes",
    y = "Execution time (s)",
    color = "Method"
  ) +
  theme_bw()

ggsave("images/gs_neighbors_optimization.png",g,
       height = 5,width = 6,units = "in",dpi = 120)
##################################################
##################################################
source("R/gs_neighbors_ordlist2_func.R")
source("R/gs_neighbors_ordlist_func.R")
df <- data.frame(
  N_nodes = c(58935, 18449, 4611, 725),
  N_edges = c(132085, 37969, 8727, 866),
  time = c(25781.760335, 2628.632457, 159.129877, 4.954005),
  mean_degree = c(4.482396, 4.116104, 3.785296, 2.388966),
  time_ordlist = c(586.5514205, 62.5188956, 7.7541974, 0.5101702),
  row.names = c("gs_crop1", "gs_crop2", "gs_crop3", "gs_crop4")
)
df$time_ordlist2 <- NA
df
vec_gs <- c(gs_crop1,gs_crop2,gs_crop3,gs_crop4)

#gs_neighbors_ordlist2(gs_crop4,dist=prox_threshold,k=10)

for (i in length(vec_gs):1) {
  start_time <- Sys.time()
  vec_gs[i][[1]] <- gs_neighbors_ordlist2(vec_gs[i][[1]],dist = prox_threshold,k=10)
  end_time <- Sys.time()
  
  # Calculate and store the duration
  duration <- end_time - start_time
  print(duration)
  
  df[i,]$time_ordlist2 <- as.numeric(duration, units = "secs")
  print(paste("Number of edges: ",
              length(rownames(gs_edges(vec_gs[i][[1]])))
  ))
}

df_long <- tidyr::pivot_longer(
  df,
  cols = c(time,time_ordlist,time_ordlist2),
  names_to = "method",
  values_to = "elapsed_time"
)

g<-ggplot(df_long, aes(x = N_nodes, y = elapsed_time, color = method)) +
  geom_point(size = 3) +
  geom_line(linewidth = 0.8) +
  labs(
    x = "Number of nodes",
    y = "Execution time (s)",
    color = "Method"
  ) +
  theme_bw()
g

g2<-ggplot(df_long, aes(x = N_nodes, y = elapsed_time, color = method)) +
  geom_point(size = 3) +
  geom_line(linewidth = 0.8) +
  scale_x_log10() +
  scale_y_log10() +
  labs(
    x = "Number of nodes (log scale)",
    y = "Execution time (s, log scale)",
    color = "Method"
  ) +
  theme_bw()
g+g2

ggsave("images/gs_neighbors_optimization2.png",g+g2,
       height = 5,width = 8,units = "in",dpi = 120)
#################################################
# Testing full dataset
start_time <- Sys.time()
gs_neighbors_ordlist2(gs,dist=prox_threshold,k=5)
end_time <- Sys.time()

# Calculate and store the duration
duration <- end_time - start_time
print(duration)