# Check versions
if (packageVersion("RGraphSpace") < "1.5.8"){
  message("Need to update 'RGraphSpace' for this vignette")
  remotes::install_github("sysbiolab/RGraphSpace")
}
if (!requireNamespace("RGraphSpaceExperiment", quietly = TRUE)){
  remotes::install_github("sysbiolab/RGraphSpaceExperiment")
}
if (!require("BiocManager", quietly = TRUE)){install.packages("BiocManager")}
if (!require("scater", quietly = TRUE)){BiocManager::install("scater")}
if (!require("pheatmap", quietly = TRUE)){install.packages("pheatmap")}
##################################################
# Load packages
library("RGraphSpaceExperiment")
library("SpatialExperiment")
library("patchwork")
library("scater")
library("pheatmap")
##################################################

# Download the demonstration data
url <- paste0("https://github.com/sysbiolab/RGraphSpace-data/releases/download/",
              "v1/gs_spatial_roi2.RData")
f <- tempfile(fileext = ".RData")
download.file(url, f, mode = "wb")

# Load 'gse_roi2'
load(f)

gse_roi2
####################################################
# Size of the ROI (width and height), in millimeters
gs_coords_extent(gse_roi2, unit = "mm")

# Set a reusable theme
my_theme <- theme_gspace_coords(theme = "th3", is_norm = TRUE, 
                                xlab = "Tissue coordinates 1", ylab = "Tissue coordinates 2")

# Set cell type colors
types <- c("Tumor", "Endothelial", "Fibroblast", "Myeloid", 
           "B cells", "T cells", "Intestinal Epithelial", "Smooth Muscle",
           "Neuronal", "Unassigned")
ct_pal <- c(palette.colors(9, "Paired"), "grey")
ct_pal <- setNames(ct_pal, types)
####################################################
# Fill each segmented shape by cell type
p <- ggplot(gse_roi2) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #geom_nodespace(colour = "grey50", size = 0.1, pch = 19) +
  scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE) +
  my_theme

p
####################################################
# Load reticulate, the R <-> Python bridge
library("reticulate")
if (!requireNamespace("anndataR", quietly = TRUE)) {
  BiocManager::install("anndataR")
}
library("anndataR")

# Stop early if Python was already started in this session with another environment
if (py_available(initialize = FALSE)) {
  stop("Python is already running in this session. Restart R and run this chunk first.")
}

# Declare Python and packages: COMMOT and NumPy 1.x (COMMOT breaks on NumPy 2)
py_require(c("commot", "numpy<2"), python_version = "3.10")
####################################################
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
####################################################
# Which cell types produce and receive TGFb signals in this ROI?
pathway <- "TGFb"
db_question <- db[db$pathway==pathway,]
nrow(db_question)

# Parse ligand and receptor genes
parse_genes <- function(x, genes) {
  intersect(unique(unlist(strsplit(x, "_"))), genes)
}
ligands <- parse_genes(db_question$ligand, rownames(gse_roi2))
receptors <- parse_genes(db_question$receptor, rownames(gse_roi2))

# Check ligand expression
p1 <- plotDots(gse_roi2, features = ligands, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Check receptor expression
p2 <- plotDots(gse_roi2, features = receptors, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p1 + p2
####################################################
# Build AnnData: log-expression and coordinates
ad <- AnnData(
  X = Matrix::t(logcounts(gse_roi2)),
  obsm = list(spatial = gs_coords(gse_roi2, unit = "um"))
)
ad <- ad$as_ReticulateAnnData()

# Signaling range, in the units of the coordinates 
# (here micrometers)
dis_thr <- 250

# Run CCC
ct$tl$spatial_communication(ad,
                            database_name = "CellChatDB",
                            dis_thr = dis_thr,  
                            df_ligrec = db_question,
                            heteromeric = TRUE,
                            pathway_sum = TRUE,
                            heteromeric_rule = "min",
                            heteromeric_delimiter = "_")
####################################################
# Add CCC inference results to colData
gse_roi2$sender <- ad$obsm$`commot-CellChatDB-sum-sender`
gse_roi2$receiver <- ad$obsm$`commot-CellChatDB-sum-receiver`

colnames(gse_roi2$sender)
####################################################
# Signals sent from cell to cell for the pathway: senders (rows) to receivers (columns)
P <- ad$obsp[[paste0("commot-CellChatDB-", pathway)]]
e <- Matrix::summary(P)

# Strongest 5% of signals between different cells
e <- e[e$i != e$j & e$x > quantile(e$x, 0.95), ]

# Set edges from sender to receiver
gs_set_edges(gse_roi2, directed = TRUE) <- data.frame(
  from = colnames(gse_roi2)[e$i],
  to = colnames(gse_roi2)[e$j],
  weight = e$x,
  sender_type = gse_roi2$celltype[e$i],
  receiver_type = gse_roi2$celltype[e$j])

# The graph now holds the signals as directed, weighted edges
gs_graph(gse_roi2)
####################################################
# Signals over the cell outlines, colored by sending cell type
p1 <- ggplot(gse_roi2) +
  geom_sf(aes(geometry = cellseg, fill = celltype),
          colour = "white", lwd = 0.2, alpha = 0.2) +
  geom_edgespace(aes(colour = sender_type), linewidth = 0.3,
                 curve = 0.2, arrow_size = 0.5) +
  scale_fill_manual(values = ct_pal, guide = "none") +
  scale_colour_manual(values = ct_pal, name = "Sender type") +
  annotation_gspace_scalebar(box = TRUE) + 
  guides(colour = guide_legend(override.aes = list(linewidth = 2))) +
  my_theme

p1
p + p1
####################################################
# Number of connections between cell types: senders (rows) to receivers (columns)
links <- table(gs_edges(gse_roi2)[, c("sender_type", "receiver_type")])

p <- ggplot(as.data.frame(links), 
            aes(receiver_type, sender_type, fill = Freq)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = Freq), size = 3, colour = "white") +
  scale_fill_viridis_c(option = "H", end = 0.75, name = "Connections") +
  labs(title = paste(pathway, "signaling between cell types"),
       x = "Receiver cell type", y = "Sender cell type") +
  coord_fixed() + theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

p
####################################################
# Cell type
cl <- droplevels(gse_roi2$celltype)

# Mean sender and receiver score per cell type (rows) and LR pair/pathway (columns)
s_score_mean <- rowsum(gse_roi2$sender, cl) / as.vector(table(cl))
r_score_mean <- rowsum(gse_roi2$receiver, cl) / as.vector(table(cl))

# Drop the "total" column: with one pathway, it equals the pathway sum
s_score_mean <- s_score_mean[, colnames(s_score_mean) != "s-total-total"]
r_score_mean <- r_score_mean[, colnames(r_score_mean) != "r-total-total"]

# Heatmap of LR pairs (rows) across cell types (columns)
pheatmap(t(s_score_mean), main = "sender")

# Heatmap of LR pairs (rows) across cell types (columns)
pheatmap(t(r_score_mean), main = "receiver")
####################################################
if (!require("CCPlotR", quietly = TRUE)){BiocManager::install("CCPlotR")}
library("CCPlotR")

# Remove the "s-" / "r-" prefixes so both share column names
colnames(s_score_mean) <- sub("^s-", "", colnames(s_score_mean))
colnames(r_score_mean) <- sub("^r-", "", colnames(r_score_mean))

# LR pairs only (drop pathway)
lr <- grep("-", colnames(s_score_mean), value = TRUE)

# One row per LR pair, source and target cell types
df <- expand.grid(lr = lr,
                  source = rownames(s_score_mean),
                  target = rownames(r_score_mean),
                  stringsAsFactors = FALSE)

# Split LR pair names into ligand and receptor
df$ligand <- sub("-.*", "", df$lr)
df$receptor <- sub("^[^-]*-", "", df$lr)

# Interaction score: average of the source's sender and 
# the target's receiver means
df$score <- s_score_mean[cbind(df$source, df$lr)] + 
  r_score_mean[cbind(df$target, df$lr)]
df$score <- df$score / 2

# Top 5% of interactions
df_top <- df[df$score > quantile(df$score, 0.95), ]

# Circos plot of cell-cell interactions
cc_circos(df_top)
####################################################
# Spatial maps of sending and receiving
library("rlang")

# Set color palette for the scores
cpal <- hcl.colors(100, palette = "Spectral", rev = TRUE)

# Set sender/receiver names
sender <- paste("s", pathway, sep="-")
receiver <- paste("r", pathway, sep="-")

p1 <- ggplot(gse_roi2) + 
  geom_sf( aes(geometry = cellseg, fill = !!sym(sender),
               alpha = as.numeric(!!sym(sender) > 0)), 
           colour = "white", lwd = 0.5) +
  #geom_nodespace(colour = "grey70", size = 0.1, pch = 19) +
  annotation_gspace_scalebar(box = TRUE) +
  scale_fill_continuous(palette = cpal, 
                        limits = c(0, 2), oob = scales::squish, 
                        name = paste(pathway, "sender")) +
  scale_alpha_identity() + my_theme

p2 <- ggplot(gse_roi2) + 
  geom_sf( aes(geometry = cellseg, fill = !!sym(receiver),
               alpha = as.numeric(!!sym(receiver) > 0)), 
           colour = "white", lwd = 0.5) +
  #geom_nodespace(colour = "grey70", size = 0.1, pch = 19) +
  annotation_gspace_scalebar(box = TRUE) +
  scale_fill_continuous(palette = cpal, 
                        limits = c(0, 2), oob = scales::squish, 
                        name = paste(pathway, "receiver")) +
  scale_alpha_identity() + my_theme

p1 + p2
####################################################
# Direction of signaling
# Signals sent from cell to cell for the pathway: senders (rows) to receivers (columns)
P <- ad$obsp[[paste0("commot-CellChatDB-", pathway)]]

# Signal vector of each cell (dx, dy): an offset from the cell toward its
# receivers, each weighted by the signal it gets, so that the cells
# receiving most of the signal pull the direction more
xy <- gs_coords(gse_roi2)
v <- as.matrix(P %*% xy) - Matrix::rowSums(P) * xy
colnames(v) <- c("dx", "dy")

# Store the signal vectors as cell data
gse_roi2$signal_vector <- v

# Coherence: 1 = all receivers on one side, 0 = balanced around the cell
#--- One row per signal: sender (i), receiver (j) and signal (x)
s <- Matrix::summary(P)
#--- Distance from each sender to its receiver
d <- sqrt(rowSums((xy[s$j, ] - xy[s$i, ])^2))
#--- Total signal x distance of each cell: the maximum magnitude of its signal vector
reach <- Matrix::rowSums(Matrix::sparseMatrix(s$i, s$j, x = s$x * d, dims = dim(P)))

# Arrows on the sending cells: direction of the signal vector, with
# magnitude stretched over the observed coherence range
#--- Senders only: cells that send nothing, or only to themselves, have reach = 0
ok <- reach > 0
#--- Coherence of each sender (0 to 1): magnitude of v relative to its maximum
coh <- sqrt(rowSums(v[ok, ]^2)) / reach[ok]
#--- Direction vector of each sender: v divided by its magnitude
u <- v[ok, ] / sqrt(rowSums(v[ok, ]^2))
#--- Arrow magnitude, from squared coherence (stresses strongly one-sided senders)
len <- scales::rescale(coh^2, to = c(0.01, 0.04))
#--- Arrows from each cell (x, y): direction u, magnitude len
dir <- data.frame(x = xy[ok, 1], y = xy[ok, 2],
                  xend = xy[ok, 1] + len * u[, 1],
                  yend = xy[ok, 2] + len * u[, 2])

# Direction of signaling from each sending cell
p <- ggplot(gse_roi2) +
  geom_sf(aes(geometry = cellseg, fill = celltype), 
          colour = "white", lwd = 0.2) +
  geom_segment(data = dir, aes(x, y, xend = xend, yend = yend), 
               colour = "black", arrow = arrow(length = unit(0.2, "cm")), 
               linewidth = 0.5, inherit.aes = FALSE) +
  scale_fill_manual(values = ct_pal, name = "Cell type") +
  labs(title = paste("Direction of", pathway, "signaling")) +
  annotation_gspace_scalebar(box = TRUE) +
  my_theme

p
####################################################
####################################################
####################################################
