# 04/03/2026 - AP
# Goal: Read the tif from Maia and segment into individual crown 
# Output: the list of the shapefiles of the crowns. 

# 0 - libraries ####
library(dplyr)
library(data.table)
library(lidR)
library(raster)
library(sf)
library(terra)

# 1 - Read the tif ####
# path of the maia output
dir1 = "../../multispectral/4_orthomosaic/"
tif_path = "../../multispectral/4_orthomosaic/20250712DalbySoederskog.tif"

# read the raster 
tif1 = raster::raster(tif_path)

# segment into crowns using lidR
ttops <- locate_trees(tif1, lmf(ws = 5))

plot(tif1[,1:3], col = height.colors(50))
plot(sf::st_geometry(ttops), add = TRUE, pch = 3)

# 1 ------------
library(terra)
library(lidR)
library(sf)
library(RcppCWB)  # For efficient local maxima
library(parallel)
library(doParallel)

# Function for Individual Tree Crown (ITC) segmentation from orthomosaic
segment_crowns_from_tif <- function(tif_path, output_shp = "tree_crowns.shp", 
                                    green_band_idx = 3, min_crown_area = 0.5, 
                                    buffer_dist = 2.0, ncores = detectCores() - 1) {
  
  cat("Loading 9-band orthomosaic...\n")
  ortho <- rast(tif_path)
  if (nlyr(ortho) != 10){ stop("Expected 10-band TIFF")}
  
  # Auto-detect green band (highest NDVI-like signal for vegetation)
  if (is.null(green_band_idx)) {
    cat("Auto-detecting green band...\n")
    # Compute simple NDVI proxies for band pairs to find vegetation signal
    ndvi_proxy <- function(r, nir) {
      (nir - r) / (nir + r + 1e-6)
    }
    # Assume NIR in bands 4-7, test common RGB+NIR configs
    proxies <- sapply(1:3, function(red) sapply(4:7, function(nir) 
      global(ndvi_proxy(ortho[[red]], ortho[[nir]]), fun = "mean", na.rm = TRUE)))
    
    green_band_idx <- which.max(sapply(1:3, function(g) 
      mean(c(global(ndvi_proxy(ortho[[g]], ortho[[4]]), 
                    global(ndvi_proxy(ortho[[g]], ortho[[5]]))), na.rm = TRUE)))
      cat(sprintf("Detected green band: %d (NDVI proxy = %.3f)\n", 
                  green_band_idx, max(proxies)))
  }
  
  green <- ortho[[green_band_idx]]
  names(green) <- "green"
  
  cat("Detecting tree tops (local maxima)...\n")
  
  # Efficient local maxima detection with parallel processing
  cl <- makeCluster(ncores)
  registerDoParallel(cl)
  
  # Window-based local maxima (3x3 for 6cm res = ~18cm search radius)
  tree_tops <- foreach(px_window = c(3,5), .combine = rbind, .packages = c("terra")) %dopar% {
    focal(green, w = matrix(1, px_window, px_window), fun = "max", na.rm = TRUE, pad = TRUE)
  }
  
  # Find strict local maxima (pixel > all 8 neighbors)
  is_max <- green > focal(green, w = matrix(1,3,3), fun = "max", na.rm = TRUE, pad = TRUE)
  tree_tops <- terra::as.points(green[is_max], na.rm = TRUE)
  tree_tops$z <- 1  # Seed value for watershed
  
  stopCluster(cl)
  
  cat(sprintf("Found %d tree top candidates\n", nrow(tree_tops)))
  
  # Filter small/spurious tops by local green intensity
  green_vals <- terra::extract(green, tree_tops, method = "simple")[,2]
  tree_tops <- tree_tops[green_vals > quantile(green_vals, 0.75, na.rm = TRUE), ]
  cat(sprintf("Filtered to %d high-confidence tree tops\n", nrow(tree_tops)))
  
  # Convert to raster seeds for watershed (with buffer to avoid edge effects)
  seeds <- rasterize(tree_tops, green, field = "z")
  
  # Watershed segmentation using green band intensity
  cat("Running watershed segmentation...\n")
  crowns_rast <- terra::watershed(green * -1, seeds, mask = TRUE)  # Invert for distance
  
  # Remove small crowns (min 0.5m² at 6cm res = ~1400 pixels)
  crown_areas <- freq(crowns_rast)
  valid_crowns <- crown_areas$value[crown_areas$count > min_crown_area / (0.06^2)]
  crowns_mask <- classify(crowns_rast, cbind(setdiff(1:maxval(crowns_rast), valid_crowns), NA))
  crowns_rast <- mask(crowns_rast, crowns_mask)
  
  # Vectorize to polygons + smooth boundaries
  cat("Vectorizing crowns...\n")
  crowns_poly <- as.polygons(crowns_rast, dissolve = TRUE)
  
  # Buffer/smooth for realistic crown shapes (2m outward then 1m inward)
  crowns_sf <- st_as_sf(crowns_poly) %>%
    st_buffer(dist = buffer_dist) %>%
    st_buffer(dist = -buffer_dist * 0.5) %>%
    st_intersection(st_as_sfc(green))  # Clip to image bounds
  
  # Add crown ID and area
  crowns_sf$Crown_ID <- 1:nrow(crowns_sf)
  crowns_sf$Crown_Area_m2 <- st_area(crowns_sf) / 10000  # Convert to m²
  
  # Write shapefile
  st_write(crowns_sf, output_shp, delete_dsn = TRUE, quiet = TRUE)
  
  cat(sprintf("Saved %d tree crowns to %s\n", nrow(crowns_sf), output_shp))
  return(crowns_sf)
}
}
# Usage
# crowns <- segment_crowns_from_tif("your_orthomosaic.tif", green_band_idx = 2)  # Specify if known
