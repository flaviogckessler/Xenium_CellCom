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
load("data/gs_crop1.RData")
load("data/gs_crop2.RData")
load("data/gs_crop3.RData")
load("data/gs_crop4.RData")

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
ggplot(df, aes(x = N_nodes, y = N_edges)) +
  geom_line() +
  geom_point() +
  labs(x="N° of nodes", y="N° of edges")
##
df_long <- tidyr::pivot_longer(
  df,
  cols = c(time_diameter, time_neighbors),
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
ggsave("images/gs_neighbors__diameter_optimization2.png",g,
       height = 5,width = 6,units = "in",dpi = 120)
#########
# Set color palette and data range for use across plots
cpal <- hcl.colors(100, palette = "Spectral", rev = T)
data_range <- c(0, 7)
# Set a reusable theme
my_theme <- theme_gspace_coords(theme = "th3", is_norm = TRUE, 
                                xlab = "Tissue coordinates 1", ylab = "Tissue coordinates 2")
gs_crop4 <- gs_neighbors(gs_crop4)
#gs_crop3 <- gs_neighbors(gs_crop3,all.diam = TRUE)

g <- ggplot(gs_crop4) +
  geom_sf(mapping = aes(geometry = cellSeg,fill = log2(PIGR + 1))) +
  geom_sf(aes(geometry = nucSeg), alpha = 0.1,
          fill = adjustcolor("black", 0.5), colour = NA) +
  geom_point(data = gs_edges(gs_crop4),
             mapping = aes(x = intersec_p_x, y = intersec_p_y),size=0.7)+
  scale_fill_continuous(palette = cpal, limits = data_range) +
  annotation_gspace_scalebar(box = TRUE,position = "topleft") +
  my_theme+
  labs(title = "Point of physical contact between neighboring cells")
g

p<- ggplot(gs_crop4) +
  geom_sf(mapping = aes(geometry = cellSeg,fill = log2(PIGR + 1))) +
  geom_sf(aes(geometry = nucSeg), alpha = 0.1,
          fill = adjustcolor("black", 0.5), colour = NA) +
  scale_fill_continuous(palette = cpal, limits = data_range) +
  geom_sf(data = st_buffer(gs_edges(gs_crop4)$intersection,dist = 0.0005),
          fill="red",alpha=1)+
  annotation_gspace_scalebar(box = TRUE,position = "topleft") +
  my_theme+
  labs(title = "Intersection of physical contact between neighboring cells")
p
g+p
ggsave("images/DirectNeighbors_Edges_PointOfContact_gscrop4.png",g+p,
       height = 7,width = 15,units = "in",dpi = 120)
#######
from <- gs_edges(gs_crop4)$name1
to <- gs_edges(gs_crop4)$name2

teste <- as.data.frame(sort(rowSums(gs_fdata(gs_crop4)),decreasing = TRUE))
teste$gene <- rownames(teste)

gs_edge_attr(gs_crop4,"CEACAM5") <- gs_fdata(gs_crop4)["CEACAM5",from] + 
  gs_fdata(gs_crop4)["CEACAM5",to]


g<-ggplot(gs_crop4) +
  geom_sf(mapping = aes(geometry = cellSeg)) +
  geom_sf(aes(geometry = nucSeg), alpha = 0.1,
          fill = adjustcolor("black", 0.5), colour = NA) +
  geom_sf(data=gs_edges(gs_crop4),
          mapping = aes(geometry = st_buffer(intersection,dist = 0.002),
                        fill = log2(CEACAM5),
                        alpha = as.numeric(CEACAM5 > 1) ))+
  scale_fill_continuous(palette = cpal, limits = c(1,7)) +
  scale_alpha_identity() +
  annotation_gspace_scalebar(box = TRUE,position = "topleft") +
  my_theme+
  labs(title = "Intersection of physical contact between neighboring cells")
###
from <- gs_edges(gs_crop3)$name1
to <- gs_edges(gs_crop3)$name2

gs_edge_attr(gs_crop3,"CEACAM5") <- gs_fdata(gs_crop3)["CEACAM5",from] + 
  gs_fdata(gs_crop3)["CEACAM5",to]

g<-ggplot(gs_crop3) +
  geom_sf(mapping = aes(geometry = cellSeg)) +
  geom_sf(aes(geometry = nucSeg), alpha = 0.1,
          fill = adjustcolor("black", 0.5), colour = NA) +
  geom_sf(data=gs_edges(gs_crop3),
          mapping = aes(geometry = st_buffer(intersection,dist = 0.002),
                        fill = log2(CEACAM5),
                        alpha = as.numeric(CEACAM5 > 1),
                        color = ifelse(CEACAM5 < 2, NA, "grey50")))+
  scale_fill_continuous(palette = cpal, limits = c(1,7)) +
  scale_color_identity() +
  scale_alpha_identity() +
  annotation_gspace_scalebar(box = TRUE,position = "topleft") +
  my_theme+
  labs(title = "CEACAM5 expression plotted on the intersection of contact")
g
ggsave("images/CEACAM5_Intersection_PointOfContact.png",g,
       height = 7,width = 8,units = "in",dpi = 120)
