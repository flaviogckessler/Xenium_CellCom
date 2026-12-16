# Reference tutorial: https://sysbiolab.github.io/RGraphSpace/articles/spatial-roi-analysis.html

#BiocManager::install("OSTA.data")
#BiocManager::install("VisiumIO")
#BiocManager::install("scrapper")
#BiocManager::install("SingleR")

# Load packages
library("RGraphSpaceExperiment")
library("SingleCellExperiment")
library("scater")
library("SpatialExperiment")
library("OSTA.data")
library("VisiumIO")
library("patchwork")
library("scrapper")
library("SingleR")
library("sf")
##############################################################
# Set original directory
orig_dir <- getwd()
##############################################################
# Load objects
load("data/HD_CCC/gse_spatial_global.RData")

load("data/HD_CCC/gs_spatial_roi1.RData")
load("data/HD_CCC/gs_spatial_roi2.RData")
load("data/HD_CCC/gs_spatial_roi3.RData")
load("data/HD_CCC/gs_spatial_roi4.RData")
##############################################################
##############################################################
# Accessory functions to generate the plots
###########################
# Creating a commom legend
library("cowplot")

legend_data <- data.frame(
  celltype = names(ct_pal)
)

create_shared_legend <- function(
    palette,
    title = "Cell type",
    nrow = 1,
    position = "bottom",
    direction = "horizontal",
    justification = "center",
    key_size = 0.75,
    key_spacing = 0.8,
    title_size = 20,
    title_face = "bold",
    title_margin = 18,
    text_size = 18
) {
  
  legend_data <- data.frame(
    celltype = names(palette)
  )
  
  legend_plot <- ggplot(
    legend_data,
    aes(x = celltype, y = 1, fill = celltype)
  ) +
    geom_tile() +
    scale_fill_manual(
      values = palette,
      limits = names(palette),
      breaks = names(palette),
      name = title,
      drop = FALSE
    ) +
    guides(
      fill = guide_legend(nrow = nrow, byrow = TRUE)
    ) +
    theme_void() +
    theme(
      legend.position = position,
      legend.direction = direction,
      legend.justification = justification,
      legend.key.size = grid::unit(key_size, "cm"),
      legend.key.spacing.x = grid::unit(key_spacing, "cm"),
      legend.title = element_text(
        size = title_size,
        face = title_face,
        margin = margin(r = title_margin)
      ),
      legend.text = element_text(size = text_size)
    )
  
  return(cowplot::get_legend(legend_plot))
}
###########################
# Function to assemble the four ROI plots.
assemble_roi <- function(plots) {
  
  plots <- lapply(plots, function(p) {
    p + theme(
      legend.position = "none",
      axis.title = element_blank(),
      axis.text = element_text(size = 9),
      plot.margin = margin(2, 2, 2, 2)
    )
  })
  
  wrap_plots(
    plots,
    ncol = 2,
    nrow = 2,
    widths = c(1, 1),
    heights = c(1, 1)
  )
}
###########################
# Function to annotate the major panels
tag_panel <- function(plot, tag, size = 20) {
  
  wrap_elements(panel = plot) +
    labs(title = tag) +
    theme(
      plot.title = element_text(
        size = size,
        face = "bold",
        colour = "black",
        hjust = 0,
        margin = margin(b = 8)
      ),
      plot.title.position = "panel",
      plot.margin = margin(5, 5, 5, 5)
    )
}
###########################
# Main function of assemble
assemble_pathway <- function(df_plots, pathway, global_plot,
                             shared_legend,
                             widths = c(1, 1),
                             heights = c(1, 1, 0.12),
                             tag_size = 20) {
  
  # Select the pathway
  df_sub <- df_plots[df_plots$pathway == pathway, ]
  
  # Order the ROIs
  roi_order <- paste0("gse_roi", 1:4)
  
  stopifnot(
    nrow(df_sub) == 4,
    setequal(df_sub$obj_id, roi_order)
  )
  
  df_sub <- df_sub[match(roi_order, df_sub$obj_id), ]
  
  # Assemble the major panels without legends
  panelA <- global_plot +
    theme(legend.position = "none")
  
  panelB <- assemble_roi(df_sub$comm)
  panelC <- assemble_roi(df_sub$outgoing)
  panelD <- assemble_roi(df_sub$incoming)
  
  # Define the figure layout
  design <- "
  AB
  CD
  EE
  "
  
  # Assemble the final figure
  figure <- tag_panel(panelA, "A", tag_size) +
    tag_panel(panelB, "B - Cell Communication", tag_size) +
    tag_panel(panelC, "C - Outgoing Signals", tag_size) +
    tag_panel(panelD, "D - Incoming Signals", tag_size) +
    wrap_elements(full = shared_legend) +
    plot_layout(
      design = design,
      widths = widths,
      heights = heights
    )
  
  return(figure)
}
###########################
# Highlighting the chosen pathways
library(ggplot2)
library(grid)
library(gtable)
highlight_row <- function(p, ymin, ymax,
                          colour = "red",
                          lwd = 2,
                          lty = "21",
                          radius = 2,
                          width = 1,
                          padding = 2) {
  
  # Validate input coordinates
  stopifnot(length(ymin) == length(ymax))
  stopifnot(all(ymin < ymax))
  
  # Retrieve the y-axis limits
  yrange <- ggplot_build(p)$layout$panel_params[[1]]$y.range
  
  # Convert ggplot into a graphical table
  g <- ggplotGrob(p)
  
  # Identify all plotting panels and left axes
  panels <- g$layout[grepl("^panel($|-)", g$layout$name), ]
  axes <- g$layout[grepl("^axis-l($|-)", g$layout$name), ]
  
  # Determine the overall boundaries
  left   <- min(c(panels$l, axes$l))
  right  <- max(panels$r)
  top    <- min(panels$t)
  bottom <- max(panels$b)
  
  # Insert one rectangle for each pair of coordinates
  for (i in seq_along(ymin)) {
    
    ycenter <- (mean(c(ymin[i], ymax[i])) - yrange[1]) /
      diff(yrange)
    
    height <- (ymax[i] - ymin[i]) / diff(yrange)
    
    rectangle <- grid::roundrectGrob(
      x = grid::unit(0.5, "npc"),
      y = grid::unit(ycenter, "npc"),
      width = grid::unit(width, "npc") -
        grid::unit(padding, "mm"),
      height = grid::unit(height, "npc"),
      r = grid::unit(radius, "mm"),
      gp = grid::gpar(
        fill = NA,
        col = colour,
        lwd = lwd,
        lty = lty
      )
    )
    
    g <- gtable::gtable_add_grob(
      g,
      grobs = rectangle,
      t = top,
      b = bottom,
      l = left,
      r = right,
      z = Inf,
      clip = "off",
      name = paste0("highlight_row_", i)
    )
  }
  
  return(g)
}
##############################################################
##############################################################
# Set a reusable theme
my_theme <- theme_gspace_coords(theme = "th3", is_norm = TRUE, 
                                xlab = "Tissue coordinates 1", 
                                ylab = "Tissue coordinates 2")

# Set cell type colors
types <- c("Tumor", "Endothelial", "Fibroblast", "Myeloid", 
           "B cells", "T cells", "Intestinal Epithelial", "Smooth Muscle",
           "Neuronal", "Unassigned")
ct_pal <- c(palette.colors(9, "Paired"), "grey")
ct_pal <- setNames(ct_pal, types)

##########
tag_figure <- function(figure, tag) {
  wrap_elements(full = figure) +
    labs(tag = tag) +
    theme(
      plot.tag = element_text(
        size = 20,
        face = "bold",
        colour = "black"
      ),
      plot.tag.position = "topleft"
    )
}
############################################################
# CROPS
############################################################
# Establishing roi areas:
roi <- data.frame(
  label = c(2,1,4,3),
  xmin = c(0.05, 0.65, 0.80, 0.55),
  xmax = c(0.20, 0.80, 0.95, 0.70),
  ymin = c(0.30, 0.65, 0.20, 0.30),
  ymax = c(0.45, 0.80, 0.35, 0.45)
)

roi$xcenter <- (roi$xmin + roi$xmax) / 2
roi$ycenter <- (roi$ymin + roi$ymax) / 2

# Plot the cropped region; a second box marks a smaller region for a closer crop
# Plot each node at its position in the tissue
p <- ggplot(gse) +
  annotation_gspace_image(gse, opacity = 0.5) +
  geom_nodespace(mapping = aes(color = celltype), size = 0.1, pch = 19) +
  geom_sf(aes(geometry = cellseg, fill = celltype), 
          colour = "white",show.legend = TRUE) +
  scale_color_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_rect(data = roi,
            aes(xmin = xmin, xmax = xmax,ymin = ymin, ymax = ymax),
            inherit.aes = FALSE,fill = NA,colour = "white",
            linetype = "21",linewidth = 1) +
  geom_text(data = roi,
            aes(x = xcenter, y = ycenter, label = label),
            inherit.aes = FALSE,size = 8,fontface = "bold",colour = "white")+
  my_theme

p
##############################################################
q1 <- ggplot(gse_roi1) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 1),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

q2 <- ggplot(gse_roi2) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 2),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

q3 <- ggplot(gse_roi3) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 3),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

q4 <- ggplot(gse_roi4) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 4),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

design <- "AABC 
AADE"

figureA_body <- (
  p + q1 + q2 + q3 + q4 +
    plot_layout(
      design = design,
      widths = c(1, 1, 1, 1),
      heights = c(1, 1)
    )
) &
  scale_fill_manual(
    values = ct_pal,
    limits = names(ct_pal),
    breaks = names(ct_pal),
    name = "Cell type",
    drop = FALSE
  ) &
  theme(legend.position = "none")

legend_A <- create_shared_legend(
  palette = ct_pal,
  key_size = 0.6,
  key_spacing = 0.55,
  title_size = 17,
  title_margin = 15,
  text_size = 15
)

figureA <- (
  wrap_elements(full = figureA_body) /
    wrap_elements(full = legend_A)
) +
  plot_layout(heights = c(1, 0.05))

figureA
saveRDS(figureA, file = "images/CCC/figureA_1.rds",compress = FALSE)

ggsave("images/CCC/VisiumHD_CRC_crops.png",figureA,
       height = 10,width = 20,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_crops.tiff",figureA,
       height = 11,width = 20,units = "in",dpi = 320,compression = "lzw")
rm(p,q1,q2,q3,q4)
gc()
############################################################
# Cell-cell communication 
############################################################
# Load reticulate, the R <-> Python bridge
library("reticulate")
library("anndataR")

# Stop early if Python was already started in this session with another environment
if (py_available(initialize = FALSE)) {
  stop("Python is already running in this session. Restart R and run this chunk first.")
}

# Set the python environment
# Use reticulate's managed environment
Sys.setenv(RETICULATE_PYTHON = "managed")

# Declare Python and packages: COMMOT and NumPy 1.x (COMMOT breaks on NumPy 2)
py_require(c("commot", "numpy<2"), python_version = "3.10")

# Load LR database
# Check Python is in use
py_config()

# Check that commot is importable (should print TRUE)
print(py_module_available("commot"))

# Import COMMOT into R (used to retrieve LR interactions from CellChatDB)
ct <- reticulate::import("commot")

# Retrieve LR interactions from CellChatDB
db <- ct$pp$ligand_receptor_database(
  species = "human", 
  database = "CellChat", 
  signaling_type = NULL)

names(db) <- c("ligand", "receptor", "pathway", "type")

nrow(db)
head(db)
db |> 
  dplyr::filter(type == "Secreted Signaling") |> 
  dplyr::pull(pathway) |> 
  unique() |>
  sort()

# Select a pathway
# Share of cells expressing the ligand and the receptor of each LR pair,
# overall and per cell type (a cell expresses a gene with at least 1 count)
lr_stats <- lrExpression(gse, lr = db, group = "celltype", min_count = 1)

# Secreted signaling pathways only
lr_stats_secreted <- lr_stats[lr_stats$type == "Secreted Signaling", ]

# Pathways: share of all cells expressing the ligand and the receptor
p1 <- lrExpressionPlot(lr_stats_secreted, level = "pathway") +
  theme(legend.position = "bottom",legend.direction = "horizontal")
# Pathways: share of each cell type expressing the ligands and receptors
p2 <- lrExpressionPlot(lr_stats_secreted, level = "pathway", view = "group")+
  guides(colour = guide_legend(nrow = 1),
    size = guide_legend(nrow = 1))+
  theme(legend.position = "bottom",legend.direction = "horizontal")

p1_highlighted <- highlight_row(
  p1,ymin = c(8.5, 10.5),ymax = c(9.5, 11.5),
  colour = "firebrick2",lwd = 1.5,lty = "solid",radius = 1.5,width = 1,padding = 2)

p2_highlighted <- highlight_row(
  p2,ymin = c(8.5, 10.5),ymax = c(9.5, 11.5),
  colour = "firebrick2",lwd = 1.5,lty = "solid",radius = 1.5,width = 1,padding = 2)

figureB <- wrap_elements(full = p1_highlighted) +
  wrap_elements(full = p2_highlighted) +
  plot_layout(widths = c(1, 2))
figureB
# Save figureB
saveRDS(figureB, file = "images/CCC/figureB_1.rds",compress = FALSE)

ggsave("images/CCC/VisiumHD_CRC_pathways.png",figureB,
       height = 9,width = 16,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_pathways.tiff",figureB,
       height = 9,width = 16,units = "in",dpi = 320,compression = "lzw")
rm(p1,p2,p1_highlighted,p2_highlighted)
gc()
#####################
# Which cell types produce and receive TGFb signals in this ROI?
pathway1 <- "SPP1"
pathway2 <- "VEGF"
#####################
# SPP1
db_question1 <- db[db$pathway==pathway1,]
nrow(db_question1)
# Parse ligand and receptor genes
parse_genes <- function(x, genes) {
  intersect(unique(unlist(strsplit(x, "_"))), genes)
}
ligands <- parse_genes(db_question1$ligand, rownames(gse))
receptors <- parse_genes(db_question1$receptor, rownames(gse))

# Check ligand expression
p1 <- plotDots(gse, features = ligands, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Ligands")

# Check receptor expression
p2 <- plotDots(gse, features = receptors, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Receptors")

#p1 + p2
#####################
# VEGF
db_question2 <- db[db$pathway==pathway2,]
nrow(db_question2)
# Parse ligand and receptor genes
parse_genes <- function(x, genes) {
  intersect(unique(unlist(strsplit(x, "_"))), genes)
}
ligands <- parse_genes(db_question2$ligand, rownames(gse))
receptors <- parse_genes(db_question2$receptor, rownames(gse))

# Check ligand expression
p3 <- plotDots(gse, features = ligands, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Ligands")

# Check receptor expression
p4 <- plotDots(gse, features = receptors, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Receptors")

#(p1 + p2) / (p3 + p4)
######################
# Figure C
plots <- list(p1, p2, p3, p4)

max_average <- max(
  sapply(plots, function(p) max(p$data$Average, na.rm = TRUE))
)

max_detected <- max(
  sapply(plots, function(p) max(p$data$NumDetected, na.rm = TRUE))
)

row_label <- function(label, size = 14) {
  wrap_elements(
    panel = textGrob(
      label,
      rot = 90,
      gp = gpar(
        fontsize = size,
        fontface = "bold",
        col = "black")))
}

common_scales <- list(
  scale_colour_viridis_c(
    name = "Average expression",
    limits = c(0, max_average)
  ),
  scale_size_continuous(
    name = "Cells expressing",
    limits = c(0, max_detected),
    labels = scales::label_percent(accuracy = 1),
    range = c(1, 6)
  ),
  guides(
    colour = guide_colourbar(order = 1),
    size = guide_legend(order = 2)))

design <- "
ABC
DEF
"

figureC <- (
  row_label("SPP1 pathway") +
    (p1 + common_scales) +
    (p2 + common_scales) +
    row_label("VEGF pathway") +
    (p3 + common_scales) +
    (p4 + common_scales) +
    plot_layout(
      design = design,
      widths = c(0.08, 1, 1),
      guides = "collect"
    )
) &
  theme(
    legend.position = "right",
    legend.box = "vertical"
  )

figureC
# saving figure C
ggsave("images/CCC/VisiumHD_CRC_figureC_1.png",figureC,
       height = 8,width = 8,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_figureC_1.tiff",figureC,
       height = 8,width = 8,units = "in",dpi = 320,compression = "lzw")
rm(p1,p2,p3,p4)
gc()
######################
figureA <- tag_figure(figureA, "A")
figureB <- tag_figure(figureB, "B")
figureC <- tag_figure(figureC, "C")

bottom_row <- (figureB | figureC) +
  plot_layout(widths = c(0.72, 0.36))

figure1 <- (figureA / bottom_row) +
  plot_layout(heights = c(0.62, 0.38))

figure1
# Save figureC
#saveRDS(figureC, file = "images/CCC/figureC_1.rds",compress = FALSE)

ggsave("images/CCC/VisiumHD_CRC_figure1.png",figure1,
       height = 23,width = 25,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_figure1.tiff",figure1,
       height = 23,width = 25,units = "in",dpi = 320,compression = "lzw")
############################################################
# Cell-cell communication Inference
############################################################
# Signaling range, in the units of the coordinates 
# (here micrometers)
dis_thr <- 250

l_crops <- list(
  gse_roi1 = gse_roi1,
  gse_roi2 = gse_roi2,
  gse_roi3 = gse_roi3,
  gse_roi4 = gse_roi4
)

pathways <- c(pathway1, pathway2)

# Creates an 8-row tibble (each of the 4 objects replicated for each pathway)
library(tidyr)
df <- expand_grid(
  pathway = pathways,
  obj_id = names(l_crops)
)

df$large_obj <- unname(l_crops[df$obj_id])
rm(l_crops)
df$large_obj[2]
df$pathway[1]
#############################################################
#############################################################
#############################################################
for (k in 1:length(df$obj_id)){
  # Build AnnData: log-expression and coordinates
  ad <- AnnData(
    X = Matrix::t(logcounts(df$large_obj[[k]])),
    obsm = list(spatial = gs_coords(df$large_obj[[k]], unit = "um"))
  )
  ad <- ad$as_ReticulateAnnData()
  
  
  
  # Run COMMOT
  ct$tl$spatial_communication(ad,
                              database_name = "CellChatDB",
                              dis_thr = dis_thr,  
                              df_ligrec = db[db$pathway==df$pathway[[k]],],
                              heteromeric = TRUE,
                              pathway_sum = TRUE,
                              heteromeric_rule = "min",
                              heteromeric_delimiter = "_")
  # Add results to GraphSpaceExperiment
  # Run information recorded by COMMOT
  info <- ad$uns[["commot-CellChatDB-info"]]
  
  # COMMOT run: signaling range (µm), LR pairs, database and pathway
  metadata(df$large_obj[[k]])$commot <- list(
    dis_thr = info$distance_threshold,
    lr_pairs = info$df_ligrec,
    database = "CellChatDB",
    pathway = df$pathway[[k]])
  
  # Sender and receiver scores of each cell, per LR pair and for the pathway
  df$large_obj[[k]]$sender <- ad$obsm$`commot-CellChatDB-sum-sender`
  df$large_obj[[k]]$receiver <- ad$obsm$`commot-CellChatDB-sum-receiver`
  head(colnames(df$large_obj[[k]]$sender))
  
  # Next, we store the cell-to-cell signals, one matrix for the pathway and one for each LR pair used.
  # LR pairs used by COMMOT: those with all genes in the data
  lr <- metadata(df$large_obj[[k]])$commot$lr_pairs
  
  # Cell-to-cell signals, senders (rows) to receivers (columns):
  # one matrix for the pathway, and one per LR pair
  for (x in c(df$pathway[[k]], paste(lr$ligand, lr$receptor, sep = "-"))) {
    colPair(df$large_obj[[k]], x) <- ad$obsp[[paste0("commot-CellChatDB-", x)]]
  }
  head(colPairNames(df$large_obj[[k]]))
  
  # Signals sent from cell to cell for the pathway: senders (rows) to receivers (columns)
  P <- colPair(df$large_obj[[k]], df$pathway[[k]], asSparse = TRUE)
  
  # One row per signal: sender (i), receiver (j) and signal (x)
  e <- Matrix::summary(P)
  
  # Strongest 5% of signals, including self-signals
  e <- e[e$x > quantile(e$x, 0.95), ]
  
  # Set edges from sender to receiver
  gs_set_edges(df$large_obj[[k]], directed = TRUE, 
               simplify = FALSE) <- data.frame(
                 from = colnames(df$large_obj[[k]])[e$i],
                 to = colnames(df$large_obj[[k]])[e$j],
                 weight = e$x,
                 sender_type = df$large_obj[[k]]$celltype[e$i],
                 receiver_type = df$large_obj[[k]]$celltype[e$j])
  
}
#############################################################
# Total number of edges included for each gse object in each pathway
df$Nedges <- NA
for (k in 1:length(df$obj_id)){
  print(paste0("Number of edges from ",df$obj_id[[k]],
               " in the ",df$pathway[[k]]," pathway ",": ",gs_ecount(df$large_obj[[k]])))
  df$Nedges[k] <- gs_ecount(df$large_obj[[k]])
}
#############################################################
#############################################################
# The graph now holds the signals as directed, weighted edges
gs_graph(df$large_obj[[8]])

library(Matrix)
#############################################################
#############################################################
for (k in 1:length(df$obj_id)){
  #############################################################
  # Direction of outgoing signals
  #############################################################
  # Signals sent from cell to cell for the pathway: senders (rows) to receivers (columns)
  P <- colPair(df$large_obj[[k]], df$pathway[[k]], asSparse = TRUE)
  
  # Outgoing vector of each cell (dx, dy): an offset from the cell toward its
  # receivers, each weighted by the signal it gets, so that the cells
  # receiving most of the signal pull the direction more
  xy <- gs_coords(df$large_obj[[k]])
  v <- as.matrix(P %*% xy) - rowSums(P) * xy
  colnames(v) <- c("dx", "dy")
  
  # Store the outgoing vectors as cell data
  df$large_obj[[k]]$outgoing_vector <- as.data.frame(v)
  
  # Maximum possible magnitude of each outgoing vector
  # (as if all receivers were on one side)
  #--- One row per signal: sender (i), receiver (j) and signal (x)
  s <- Matrix::summary(P)
  #--- Distance from each sender to its receiver
  d <- sqrt(rowSums((xy[s$j, ] - xy[s$i, ])^2))
  #--- Reach of each cell: total signal sent x distance
  reach <- rowSums(sparseMatrix(s$i, s$j, x = s$x * d, dims = dim(P)))
  
  # Actual magnitude and coherence
  #--- Magnitude of each outgoing vector
  mag <- sqrt(rowSums(v^2))
  #--- Coherence (0 to 1): actual / maximum magnitude;
  #--- NaN for cells that send nothing
  coh <- mag / reach
  
  # Arrow of each sending cell, pointing the same way as v
  #--- Arrow length, from squared coherence (stresses one-sided senders)
  len <- scales::rescale(coh^2, to = c(0.01, 0.04))
  #--- How far the arrow tip lies from the cell, in x (ax) and in y (ay),
  #--- stored with the outgoing vectors
  df$large_obj[[k]]$outgoing_vector$ax <- len * v[, 1] / mag
  df$large_obj[[k]]$outgoing_vector$ay <- len * v[, 2] / mag
  
  #############################################################
  # Direction of Incoming signals
  #############################################################
  # Incoming vector of each cell (rdx, rdy): as the outgoing vector, with
  # senders and receivers swapped; it points toward the cell's senders
  w <- as.matrix(Matrix::t(P) %*% xy) - colSums(P) * xy
  colnames(w) <- c("rdx", "rdy")
  df$large_obj[[k]]$incoming_vector <- as.data.frame(w)
  
  # Coherence and arrows, as for the outgoing vectors
  #--- Reach of each cell: total signal received x distance
  reach_r <- colSums(sparseMatrix(s$i, s$j, x = s$x * d, dims = dim(P)))
  #--- Coherence (0 to 1); NaN for cells that receive nothing
  mag_r <- sqrt(rowSums(w^2))
  coh_r <- mag_r / reach_r
  #--- Arrow length, from squared coherence
  len_r <- scales::rescale(coh_r^2, to = c(0.01, 0.04))
  #--- How far the arrow tail lies from the cell (rax, ray)
  df$large_obj[[k]]$incoming_vector$rax <- len_r * w[, 1] / mag_r
  df$large_obj[[k]]$incoming_vector$ray <- len_r * w[, 2] / mag_r
}
#############################################################
#############################################################
# Plotting cell-cell communication
#############################################################
df_plots <- df |> dplyr::select(-large_obj)

df_plots$comm     <- vector("list", nrow(df))
df_plots$outgoing <- vector("list", nrow(df))
df_plots$incoming <- vector("list", nrow(df))
df_plots

for (k in 1:length(df$obj_id)){
  ##############################
  # Exploring the communication
  # Signals over the cell outlines, colored by sending cell type
  df_plots$comm[[k]] <- ggplot(df$large_obj[[k]]) +
    geom_sf(aes(geometry = cellseg, fill = celltype),
            colour = "white", lwd = 0.2, alpha = 0.2) +
    geom_edgespace(aes(colour = sender_type), linewidth = 0.3,
                   curve = 0.2, arrow_size = 0.5) +
    scale_fill_manual(values = ct_pal, guide = "none") +
    scale_colour_manual(values = ct_pal, name = "Sender type") +
    annotation_gspace_scalebar(box = TRUE,position = "bottomleft") + 
    guides(colour = guide_legend(override.aes = list(linewidth = 2))) +
    geom_label(data = data.frame(x = 0.03, y = 0.97, 
                                 label = substr(df$obj_id[[k]], nchar(df$obj_id[[k]]), nchar(df$obj_id[[k]]))),
               aes(x = x, y = y, label = label),inherit.aes = FALSE,
               colour = "white",fill="grey65",size = 8,fontface = "bold",
               hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
    my_theme
  #############################################################
  # Plotting direction of cell comunication
  #############################################################
  # Net direction of outgoing signals from each sending cell
  df_plots$outgoing[[k]] <- ggplot(df$large_obj[[k]]) +
    geom_sf(aes(geometry = cellseg, fill = celltype), 
            colour = "white", lwd = 0.2) +
    geom_segment(aes(x, y, xend = x + ax, yend = y + ay), 
                 colour = "black", arrow = arrow(length = unit(0.2, "cm")), 
                 linewidth = 0.5, na.rm = TRUE) +
    scale_fill_manual(values = ct_pal, name = "Cell type") +
    #labs(title = paste("Net direction of outgoing", df$pathway[[k]], "signals")) +
    annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
    geom_label(data = data.frame(x = 0.03, y = 0.97, 
                                 label = substr(df$obj_id[[k]], nchar(df$obj_id[[k]]), nchar(df$obj_id[[k]]))),
               aes(x = x, y = y, label = label),inherit.aes = FALSE,
               colour = "white",fill="grey65",size = 8,fontface = "bold",
               hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
    my_theme
  
  # Net direction of incoming signals at each receiving cell
  df_plots$incoming[[k]] <- ggplot(df$large_obj[[k]]) +
    geom_sf(aes(geometry = cellseg, fill = celltype), 
            colour = "white", lwd = 0.2) +
    geom_segment(aes(x + rax, y + ray, xend = x, yend = y), 
                 colour = "black", arrow = arrow(length = unit(0.2, "cm")), 
                 linewidth = 0.5, na.rm = TRUE) +
    scale_fill_manual(values = ct_pal, name = "Cell type") +
    #labs(title = paste("Net direction of incoming", df$pathway[[k]], "signals")) +
    annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
    geom_label(data = data.frame(x = 0.03, y = 0.97, 
                                 label = substr(df$obj_id[[k]], nchar(df$obj_id[[k]]), nchar(df$obj_id[[k]]))),
               aes(x = x, y = y, label = label),inherit.aes = FALSE,
               colour = "white",fill="grey65",size = 8,fontface = "bold",
               hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
    my_theme
}
df_plots
#############################################################
#############################################################
# Arranging plots
#############################################################
#############################################################
# Global plot
p <- ggplot(gse) +
  annotation_gspace_image(gse, opacity = 0.5) +
  geom_nodespace(mapping = aes(color = celltype), size = 0.1, pch = 19) +
  geom_sf(aes(geometry = cellseg, fill = celltype), 
          colour = "white",show.legend = TRUE) +
  scale_color_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_rect(data = roi,
            aes(xmin = xmin, xmax = xmax,ymin = ymin, ymax = ymax),
            inherit.aes = FALSE,fill = NA,colour = "white",
            linetype = "21",linewidth = 1) +
  geom_text(data = roi,
            aes(x = xcenter, y = ycenter, label = label),
            inherit.aes = FALSE,size = 8,fontface = "bold",colour = "white")+
  my_theme

p_global <- p +
  scale_fill_manual(
    values = ct_pal,
    limits = names(ct_pal),
    name = "Cell type",
    drop = FALSE
  ) +
  guides(
    colour = "none",
    fill = guide_legend(nrow = 2)
  ) +
  theme(legend.position = "bottom")
rm(p)
#############################################################
#############################################################
legend_23 <- create_shared_legend(
  palette = ct_pal,
  title = "Cell type",
  nrow = 1,
  key_size = 0.75,
  key_spacing = 0.8,
  title_size = 20,
  title_face = "bold",
  title_margin = 18,
  text_size = 18
)
# Final figures for SPP1 and VEGF pathways
# SPP1 pathway
figure2 <- assemble_pathway(
  df_plots = df_plots,
  pathway = "SPP1",
  global_plot = p_global,
  shared_legend = legend_23,
  widths = c(1, 1),
  heights = c(1, 1, 0.05),
  tag_size = 20
)

# VEGF pathway
figure3 <- assemble_pathway(
  df_plots = df_plots,
  pathway = "VEGF",
  global_plot = p_global,
  shared_legend = legend_23,
  widths = c(1, 1),
  heights = c(1, 1, 0.05),
  tag_size = 20
)
#############################################################
# Saving figures
#saveRDS(figureA, file = "images/CCC/figureA_1.rds",compress = FALSE)
# Figure 2
ggsave("images/CCC/VisiumHD_CRC_SPP1_fig2t.png",figure2,
       height = 21,width = 21,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_SPP1_fig2.tiff",figure2,
       height = 21,width = 21,units = "in",dpi = 320,compression = "lzw")
# Figure 2
ggsave("images/CCC/VisiumHD_CRC_VEGF_fig3.png",figure3,
       height = 21,width = 21,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_VEGF_fig3.tiff",figure3,
       height = 21,width = 21,units = "in",dpi = 320,compression = "lzw")
#############################################################
# Save the region of interest
#for (k in 1:length(df$obj_id)){
#  gs_save <- df$large_obj[[k]]
#  filename <- paste0("data/HD_CCC/",df$obj_id[[k]],"_",df$pathway[[k]],"_edges.RData")
#  save(gs_save, file = filename)
#}
