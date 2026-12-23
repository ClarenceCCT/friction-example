## custom functions for using MalariaAtlas layers
## CCT
## 2026-12-22

## function to overlay health facility access and population
## downloads data on travel time to healthcare for a specific country in 1km cells
## overlays population data, filtering out areas with 0 population

get_hc_access <- function(country_name) {
  
  # convert country name to 2-letter code
  #country_code <- countrycode::countrycode(country_name, origin = "country.name", destination = "iso2c")
  
  # download country boundary and level-1 administrative boundaries
  boundary <- rnaturalearth::ne_countries(country = country_name, scale = "large", returnclass = "sf")
  boundary_adm1 <- rnaturalearth::ne_states(country = country_name, returnclass = "sf")
  
  # download healthcare access data
  hc_access <- malariaAtlas::getRaster(dataset_id = "Accessibility__202001_Global_Motorized_Travel_Time_to_Healthcare", 
                                                    shp = boundary)
  
  # get population data
  pop_path <- file.path(
    str_replace(Sys.getenv("HOME"), "Documents", "data/chikv"),
    "worldpop", "global_pop_2026_CN_1km_R2025A_UA_v1.tif"
  )
  
  pop_raster <- terra::rast(pop_path)
  
  # ensure projections match
  boundary_vect <- terra::vect(boundary)
  
  if (terra::crs(pop_raster) != terra::crs(boundary_vect)) {
    message("Transforming country boundary to match raster CRS...")
    boundary_vect <- terra::project(boundary_vect, terra::crs(pop_raster))
  }
  
  pop_cropped <- terra::crop(pop_raster, boundary_vect)
  pop_masked  <- terra::mask(pop_cropped, boundary_vect)
  names(pop_masked) <- c("pop_count")
  
  # ensure that the two rasters share the same grid
  pop_masked <- terra::resample(pop_masked, hc_access, method = "near")  
  
  # keep travel time only where population > 0
  hc_access2 <- terra::ifel(pop_masked$pop_count > 0 & !is.na(pop_masked$pop_count), hc_access, NA)
  
  # calculate proportion of population in each cell
  pop_prop <- pop_masked$pop_count / terra::global(pop_masked$pop_count, "sum", na.rm = TRUE)[[1]]
  
  # create output raster with 2 layers for population
  final_raster <- c(pop_masked, pop_prop, hc_access2)
  names(final_raster) <- c("pop_count", "pop_p", "hc_time")
  
  # list object
  result_list <- list(
    raster = final_raster,
    boundary = boundary,
    boundary_adm1 = boundary_adm1
  )
  
  return(result_list)
  
}

################################################################################
## FUNCTION TO CALCULATE % OF POPULATION WITHIN A CERTAIN RADIUS THAT CAN ACCESS 
## HEALTH FACILITY WITHIN A GIVEN TIMEFRAME
################################################################################
access_by_ring <- function(travel_time, pop, coord, radii_km, thresholds_min = c(60, 120, 360)) {
  
  require(terra)
  
  # --- checks ---------------------------------------------------------------
  if (!compareGeom(travel_time, pop, stopOnError = FALSE))
    stop("travel_time and pop must be on the same grid; resample one to the other first.")
  stopifnot(length(coord) == 2, all(radii_km > 0), all(thresholds_min > 0))
  
  radii_km       <- sort(unique(radii_km))
  thresholds_min <- sort(unique(thresholds_min))
  inner_km       <- c(0, head(radii_km, -1))
  
  # Only count population in cells that have a travel time
  pop <- mask(pop, travel_time)
  
  # --- ring polygons (annuli) ----------------------------------------------
  pt <- vect(matrix(coord, nrow = 1, dimnames = list(NULL, c("lon", "lat"))),
             crs = "EPSG:4326")                       # coord = c(lon, lat)
  
  discs <- lapply(radii_km, function(r) buffer(pt, width = r * 1000, quadsegs = 90))
  rings <- lapply(seq_along(discs), function(i) {
    if (i == 1) discs[[i]] else erase(discs[[i]], discs[[i - 1]])
  })
  rings <- do.call(rbind, rings)                      # row i = ring i
  
  # --- one raster layer per quantity ---------------------------------------
  within <- lapply(thresholds_min, function(th) ifel(travel_time <= th, pop, 0))
  stk <- do.call(c, c(list(pop), within))
  names(stk) <- c("pop", paste0("within_", thresholds_min))
  
  # --- extract, weighting partly covered cells by the covered fraction -----
  vals <- extract(stk, rings, exact = TRUE)           # ID, layers, fraction
  sums <- sapply(names(stk), function(l)
    tapply(vals[[l]] * vals$fraction, vals$ID, sum, na.rm = TRUE))
  sums <- matrix(sums, nrow = length(radii_km), dimnames = list(NULL, names(stk)))
  
  # --- tidy output ---------------------------------------------------------
  out <- do.call(rbind, lapply(seq_along(thresholds_min), function(j) {
    data.frame(
      ring            = paste0(inner_km, "-", radii_km, " km"),
      inner_km        = inner_km,
      outer_km        = radii_km,
      threshold_min   = thresholds_min[j],
      pop_ring        = sums[, "pop"],
      pop_accessible  = sums[, paste0("within_", thresholds_min[j])]
    )
  }))
  out$prop_accessible <- ifelse(out$pop_ring > 0, out$pop_accessible / out$pop_ring, NA)
  rownames(out) <- NULL
  out
}
