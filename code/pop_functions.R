## functions to extract country-specific gridded population estimates from WorldPop
## CCT (edited by pav)
## 2026-03-18

## function to retrieve gridded population data for user-specified country
get_pop_index <- function(...,
                          pop_path = file.path(
                            str_replace(Sys.getenv("HOME"), "Documents", "data/chikv"),
                            "worldpop", "global_pop_2026_CN_1km_R2025A_UA_v1.tif"
                          ),
                          res_km = 5) {
  
  suppressPackageStartupMessages({
    require(tidyverse)
    require(terra)
    require(sf)
    require(rnaturalearth)
    require(stringr)
  })
  
  country <- c(...)

  # --- 1) Country boundary ---
  boundary_sf <- tryCatch({
    rnaturalearth::ne_countries(
      country     = country,
      scale       = "large",
      returnclass = "sf"
    )
  }, error = function(e) {
    message("ne_countries() failed for: ", country, " — ", e$message)
    sf::st_sf(geometry = sf::st_sfc())
  })
  
  # fallback — ISO code lookup
  if (nrow(boundary_sf) == 0) {
    message("Trying ISO code lookup for: ", country)
    iso2 <- countrycode::countrycode(country,
                                     origin      = "country.name",
                                     destination = "iso2c")
    all_countries <- rnaturalearth::ne_countries(scale       = "large",
                                                 returnclass = "sf")
    boundary_sf <- all_countries |>
      dplyr::filter(iso_a2 == iso2)
  }
  
  if (nrow(boundary_sf) == 0) {
    stop("Could not find country boundary for: ", country)
  }
  
  boundary_vect <- terra::vect(boundary_sf)
  
  # --- 2) Load WorldPop raster ---
  # 1km^2 gridded population estimates from WorldPop for 2026
  pop_raster <- terra::rast(pop_path)
  
  # --- 3) Ensure projections match ---
  if (terra::crs(pop_raster) != terra::crs(boundary_vect)) {
    message("Transforming country boundary to match raster CRS...")
    boundary_vect <- terra::project(boundary_vect, terra::crs(pop_raster))
  }
  
  # --- 4) Crop then mask to country boundary ---
  pop_cropped <- terra::crop(pop_raster, boundary_vect)
  pop_masked  <- terra::mask(pop_cropped, boundary_vect)
  
  # --- 5) Build ~res_km grid ---
  # Resolution converted from km to degrees using 111 km/degree (equator approximation).
  # This is accurate at the equator; grid cells will be slightly smaller in area
  # at higher latitudes but is acceptable for 5km grids.
  resolution_deg <- res_km / 111
  grid <- terra::rast(boundary_vect, resolution = resolution_deg)
  
  # --- 6) Resample to res_km grid ---
  # method = "sum" is correct for population counts: sums all 1km cells within each 5km cell
  pop_count <- terra::resample(pop_masked, grid, method = "sum")
  
  # Ensure any NaN values produced during resampling are treated as NA
  pop_count[is.nan(pop_count)] <- NA
  
  # Mask again after resampling to clean up any edge cells outside boundary
  pop_count <- terra::mask(pop_count, boundary_vect)
  
  # --- 7) Derive population layers ---
  
  # Normalized count: proportion of total population in each cell (sums to 1)
  pop_norm <- pop_count / terra::global(pop_count, "sum", na.rm = TRUE)[[1]]
  
  # Population density: people per km^2
  # cellSize() accounts for slight variation in cell area by latitude
  cell_areas <- terra::cellSize(pop_count, unit = "km")
  pop_den    <- pop_count / cell_areas
  
  # Normalized density: min-max scaled 0-1 for consistency with wealth_index
  # and attractiveness index when overlaying later
  pop_min      <- as.numeric(terra::global(pop_den, "min", na.rm = TRUE))
  pop_max      <- as.numeric(terra::global(pop_den, "max", na.rm = TRUE))
  pop_den_norm <- (pop_den - pop_min) / (pop_max - pop_min)
  
  # --- 8) Combine all layers ---
  pop <- c(pop_count, pop_norm, pop_den, pop_den_norm)
  names(pop) <- c("pop_count", "pop_norm", "pop_density", "pop_density_norm")
  
  return(pop)
}