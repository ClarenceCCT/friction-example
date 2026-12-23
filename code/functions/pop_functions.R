## functions to extract country-specific gridded population estimates from WorldPop
## CCT (edited by pav)
## 2026-03-18

## function to retrieve gridded population data for user-specified country
get_pop_index <- function(...,
                          pop_path = file.path(
                            str_replace(Sys.getenv("HOME"), "Documents", "data/chikv"),
                            "worldpop", "global_pop_2026_CN_1km_R2025A_UA_v1.tif"
                          )) {
  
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
  
}
