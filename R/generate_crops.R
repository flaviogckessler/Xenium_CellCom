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

if (!requireNamespace("RGraphSpaceExperiment", quietly = TRUE)){
  remotes::install_github("sysbiolab/RGraphSpaceExperiment")
}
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
library("RGraphSpaceExperiment")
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
# Creating a GraphSpaceExperiment object
# Create a GraphSpaceExperiment from the SpatialFeatureExperiment
gse <- GraphSpaceExperiment(sfe)

# Attach tissue image and geometries
# Add tissue image
gs_image(gse) <- r_spat

# Micrometers per image pixel, from the image resolution
um_per_px <- terra::xres(r_spat)

# Image pixels per coordinate unit (coordinates are in micrometers)
px_per_um <- 1 / um_per_px
px_per_um

# Scale factor: image pixels per coordinate unit
gs_scale_factor(gse) <- px_per_um

# For this dataset, one coordinate unit is one micrometer
gs_coords_unit(gse) <- c(um = 1) 

# Equivalent shorthand:
# gs_coords_unit(gs) <- "um"

gse
##################################################
# Normalize node coordinates to the image space
# -- this may take a few secs due to the large number of geometries!
gse <- normalizeGraphSpace(gse, mar = 0, norm.geometry = TRUE)

# Rotate to match the tissue image orientation shown above
gse <- rotateGraphSpace(gse, clockwise = TRUE)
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
rm(bfi,e,r_small,r_spat,sfe,sri)
##################################################
# Start cropping
############## 
# CROP 1
##############
# Crop to the marked region and re-normalize coordinates to the new space
gs_crop1 <- cropGraphSpace(gse, 
                           xmin = 0.5, xmax = 0.8, 
                           ymin = 0.3, ymax = 0.65)
gs_crop1 <- normalizeGraphSpace(gs_crop1, mar = 0, norm.geometry = TRUE)
gs_crop1 <- rotateGraphSpace(gs_crop1, clockwise = TRUE)
############## 
# CROP 2
##############
# Crop to the smaller region and re-normalize coordinates
gs_crop2 <- cropGraphSpace(gs_crop1, 
                           xmin = 0.2, xmax = 0.7, 
                           ymin = 0.4, ymax = 0.9)
gs_crop2 <- normalizeGraphSpace(gs_crop2, mar = 0, norm.geometry = TRUE)
gs_crop2 <- rotateGraphSpace(gs_crop2, clockwise = TRUE)
############## 
# CROP 3
##############
# Crop to the smaller region and re-normalize coordinates
gs_crop3 <- cropGraphSpace(gs_crop2, 
                           xmin = 0.2, xmax = 0.7, 
                           ymin = 0.2, ymax = 0.7)
gs_crop3 <- normalizeGraphSpace(gs_crop3, mar = 0, norm.geometry = TRUE)
gs_crop3 <- rotateGraphSpace(gs_crop3, clockwise = TRUE)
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
############## 
# Save the regions of interest (crops)
##############
# Materialize assays
counts(gs_crop1) <- methods::as(counts(gs_crop1), "dgCMatrix")

if ("logcounts" %in% SummarizedExperiment::assayNames(gs_crop1)) {
  logcounts(gs_crop1) <-
    methods::as(logcounts(gs_crop1), "dgCMatrix")
}

# Remove the RGraphSpace image
# gs_image(gs_crop1) <- NULL is not supported by its setter
stopifnot("image" %in% methods::slotNames(gs_crop1))
methods::slot(gs_crop1, "image") <- NULL
methods::slot(gs_crop1, "canvas") <- NULL

# The object is no longer normalized relative to an image
pars <- methods::slot(gs_crop1, "pars")
pars$image.space <- FALSE
methods::slot(gs_crop1, "pars") <- pars


# Remove inherited SpatialExperiment images, if present
if (methods::is(gs_crop1, "SpatialExperiment") &&
    nrow(SpatialExperiment::imgData(gs_crop1)) > 0L) {
  gs_crop1 <- SpatialExperiment::rmvImg(
    gs_crop1,
    sample_id = TRUE,
    image_id = TRUE
  )
}

# Confirm that the object is valid and image-free
stopifnot(is.null(RGraphSpace::gs_image(gs_crop1)))
methods::validObject(gs_crop1)

# Save
save(gs_crop1,file = "data/gs_crop1.RData",compress = "xz")
#load("data/gs_crop1.RData")
###
counts(gs_crop2) <- methods::as(counts(gs_crop2), "dgCMatrix")

if ("logcounts" %in% SummarizedExperiment::assayNames(gs_crop2)) {
  logcounts(gs_crop2) <-
    methods::as(logcounts(gs_crop2), "dgCMatrix")
}

# Remove the RGraphSpace image
# gs_image(gs_crop2) <- NULL is not supported by its setter
stopifnot("image" %in% methods::slotNames(gs_crop2))
methods::slot(gs_crop2, "image") <- NULL
methods::slot(gs_crop2, "canvas") <- NULL

# The object is no longer normalized relative to an image
pars <- methods::slot(gs_crop2, "pars")
pars$image.space <- FALSE
methods::slot(gs_crop2, "pars") <- pars


# Remove inherited SpatialExperiment images, if present
if (methods::is(gs_crop2, "SpatialExperiment") &&
    nrow(SpatialExperiment::imgData(gs_crop2)) > 0L) {
  gs_crop2 <- SpatialExperiment::rmvImg(
    gs_crop2,
    sample_id = TRUE,
    image_id = TRUE
  )
}

# Confirm that the object is valid and image-free
stopifnot(is.null(RGraphSpace::gs_image(gs_crop2)))
methods::validObject(gs_crop2)

# Save
save(gs_crop2,file = "data/gs_crop2.RData",compress = "xz")
###
counts(gs_crop3) <- methods::as(counts(gs_crop3), "dgCMatrix")

if ("logcounts" %in% SummarizedExperiment::assayNames(gs_crop3)) {
  logcounts(gs_crop3) <-
    methods::as(logcounts(gs_crop3), "dgCMatrix")
}

# Remove the RGraphSpace image
# gs_image(gs_crop3) <- NULL is not supported by its setter
stopifnot("image" %in% methods::slotNames(gs_crop3))
methods::slot(gs_crop3, "image") <- NULL
methods::slot(gs_crop3, "canvas") <- NULL

# The object is no longer normalized relative to an image
pars <- methods::slot(gs_crop3, "pars")
pars$image.space <- FALSE
methods::slot(gs_crop3, "pars") <- pars


# Remove inherited SpatialExperiment images, if present
if (methods::is(gs_crop3, "SpatialExperiment") &&
    nrow(SpatialExperiment::imgData(gs_crop3)) > 0L) {
  gs_crop3 <- SpatialExperiment::rmvImg(
    gs_crop3,
    sample_id = TRUE,
    image_id = TRUE
  )
}

# Confirm that the object is valid and image-free
stopifnot(is.null(RGraphSpace::gs_image(gs_crop3)))
methods::validObject(gs_crop3)

# Save
save(gs_crop3,file = "data/gs_crop3.RData",compress = "xz")
###

counts(gs_crop4) <- methods::as(counts(gs_crop4), "dgCMatrix")

if ("logcounts" %in% SummarizedExperiment::assayNames(gs_crop4)) {
  logcounts(gs_crop4) <-
    methods::as(logcounts(gs_crop4), "dgCMatrix")
}

# Remove the RGraphSpace image
# gs_image(gs_crop4) <- NULL is not supported by its setter
stopifnot("image" %in% methods::slotNames(gs_crop4))
methods::slot(gs_crop4, "image") <- NULL
methods::slot(gs_crop4, "canvas") <- NULL

# The object is no longer normalized relative to an image
pars <- methods::slot(gs_crop4, "pars")
pars$image.space <- FALSE
methods::slot(gs_crop4, "pars") <- pars


# Remove inherited SpatialExperiment images, if present
if (methods::is(gs_crop4, "SpatialExperiment") &&
    nrow(SpatialExperiment::imgData(gs_crop4)) > 0L) {
  gs_crop4 <- SpatialExperiment::rmvImg(
    gs_crop4,
    sample_id = TRUE,
    image_id = TRUE
  )
}

# Confirm that the object is valid and image-free
stopifnot(is.null(RGraphSpace::gs_image(gs_crop4)))
methods::validObject(gs_crop4)

# Save
save(gs_crop4,file = "data/gs_crop4.RData",compress = "xz")