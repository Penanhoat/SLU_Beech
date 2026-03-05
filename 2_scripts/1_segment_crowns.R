# 04/03/2026 - AP
# Goal: Read the tif from Maia and segment into individual crown 
# Output: the list of the shapefiles of the crowns. 
# --> To be given to Hendrik to redo the field inventory and matching with the classified trees (as healthy or not healthy) 

# 0 - libraries ####
library(dplyr)
library(data.table)
library(lidR)
library(raster)
library(sf)
library(terra)
library(parallel)

# 1 - Read the tif ####
# path of the maia output
dir1 = "../../multispectral/4_orthomosaic/"
tif_path = "../../multispectral/4_orthomosaic/20250712DalbySoederskog.tif"

# Utils ####
## Function 1 ####
mini_funk = function(trees){
  # Function that gives from a list of segmented trees 
  # as raster the list of the polygons 
  list_unique = unique(trees$green[])
  lapply(list_unique, function(tid, trees){
    ifel(trees == tid, tid, NA) %>%
      terra::as.polygons() %>%
      st_as_sf()
  }, trees) %>% bind_rows()
}

## Function 2 ####
trees_wrap = function(raster0, WS){
  inputs = fread("2_scripts/1.2_inputs_segmentation.txt")
  MAX_CR = inputs$MAX_CR[1]
  TH_CR = inputs$TH_CR[1]
  
  # Use the lidR implemented algorithms to detect the tree tops with a moving window of size WS
  ttops = locate_trees(raster0, algorithm = lmf(ws = WS))
  
  # Use the dalponte lidR-implemented watershed algorithm to detect the entire tree crown 
  trees = dalponte2016(chm = raster0, treetops = ttops, max_cr = MAX_CR, th_cr = TH_CR)()
  
  # reformat the segmented trees to a list of crown sf
  cm = mini_funk(trees) %>% 
    mutate(area = st_area(geometry)) %>% st_concave_hull(ratio = 1) %>% st_cast("MULTILINESTRING")
  
  # return
  list(ttops = ttops, trees = trees, cm = cm, ws = WS)
}


# Function for Individual Tree Crown (ITC) segmentation from orthomosaic
screening <- function(
    tif_path, 
    output_shp = "tree_crowns.shp",
    min_crown_area = 0.5, 
    buffer_dist = 2.0) {
  
  # 1 - Read the total drone flight area ####
  cat("Loading 9-band orthomosaic...\n")
  ortho0 <- rast(tif_path)
  
  # Create a subset in the middle of the area with a radius of 25 meters to visualize the results
  bbox = st_bbox(ortho0)
  
  subset = st_point(x = c((bbox[1] + bbox[3])/2, (bbox[2] + bbox[4])/2)) %>% st_buffer(25)
  ortho <- crop(ortho0, subset)
  
  plot(ortho)
  plotRGB(ortho)
  
  # 2 - Rename and identify the bands   ####
  ids = fread("2_scripts/1.1_bands_id")
  
  ## Green ##
  green <- ortho[[ids$id[ids$Band_name == "green"]]]
  names(green) <- "green"
  
  ## Red ##
  red <- ortho[[ids$id[ids$Band_name == "red"]]]
  names(red) <- "red"
  
  ## blue ##
  blue = ortho[[ids$id[ids$Band_name == "blue"]]]
  names(blue) = "blue"
  
  ## NIR ##
  NIR <- ortho[[ids$id[ids$Band_name == "NIR1"]]]
  names(NIR) <- "NIR1"
  
  ## NDVI ##
  NDVI = (NIR-red) / (NIR + red)
  names(NDVI ) = "green"
  plot(NDVI)
  # tranform sto be used as Z value equivalent
  NDVI_norm = NDVI * 35
  
  ## GLI ##
  GLI = ((green - red) + (green - blue))/((green + red) + (green + blue))
  plot(GLI)
  # tranform sto be used as Z value equivalent
  GLI_norm = GLI * 45
  
  cat("Detecting tree tops (local maxima)...\n")
  
  # 3 - Tree top detection ####
  # Tune the parameters: 
  ## 3.1 - Use the green band to segment ####
  seg_green_ws5 = trees_wrap(green, WS = 5)
  seg_green_ws10 = trees_wrap(green, WS = 10)
  seg_green_ws15 = trees_wrap(green, WS = 15)
  seg_green_ws20 = trees_wrap(green, WS = 20)
  seg_green_ws25 = trees_wrap(green, WS = 25)
  
  ## 3.2 - Use the NDVI band to segment ####
  seg_ndvi_ws5 = trees_wrap(NDVI, WS = 5)
  seg_ndvi_ws10 = trees_wrap(NDVI_norm, WS = 10)
  seg_ndvi_ws15 = trees_wrap(NDVI_norm, WS = 15)
  seg_ndvi_ws20 = trees_wrap(NDVI_norm, WS = 20)
  seg_ndvi_ws25 = trees_wrap(NDVI_norm, WS = 25)
  
  ## 3.3 - Use the GLI band to segment ####
  seg_gli_ws5 = trees_wrap(GLI_norm, WS = 5)
  seg_gli_ws10 = trees_wrap(GLI_norm, WS = 10)
  seg_gli_ws15 = trees_wrap(GLI_norm, WS = 15)
  seg_gli_ws20 = trees_wrap(GLI_norm, WS = 20)
  seg_gli_ws25 = trees_wrap(GLI_norm, WS = 25)
  
  # 4 - Vizualize and compare ####
  par(mfrow = c(3, 5))
  # green 
  plot(green); plot(seg_green_ws5$cm, add = T, col = "white")
  plot(green); plot(seg_green_ws10$cm, add = T, col = "white")
  plot(green); plot(seg_green_ws15$cm, add = T, col = "white")
  plot(green); plot(seg_green_ws20$cm, add = T, col = "white")
  plot(green); plot(seg_green_ws25$cm, add = T, col = "white")

  # NDVI 
  plot(NDVI); plot(seg_ndvi_ws5$cm, add = T, col = "white")
  plot(NDVI); plot(seg_ndvi_ws10$cm, add = T, col = "white")
  plot(NDVI); plot(seg_ndvi_ws15$cm, add = T, col = "white")
  plot(NDVI); plot(seg_ndvi_ws20$cm, add = T, col = "white")
  plot(NDVI); plot(seg_ndvi_ws25$cm, add = T, col = "white")
  
  # GLI 
  plot(GLI); plot(seg_gli_ws5$cm, add = T, col = "white")
  plot(GLI); plot(seg_gli_ws10$cm, add = T, col = "white")
  plot(GLI); plot(seg_gli_ws15$cm, add = T, col = "white")
  plot(GLI); plot(seg_gli_ws20$cm, add = T, col = "white")
  plot(GLI); plot(seg_gli_ws25$cm, add = T, col = "white")
  
}
