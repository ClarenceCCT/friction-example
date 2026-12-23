## custom functions to calculate travel time to airports
## CCT
## 2026-12-22

get_airport_access <- function(country_name, airport_codes) {
  
  require(dplyr)
  
  # download country boundary and level-1 administrative boundaries
  boundary <- rnaturalearth::ne_countries(country = country_name, scale = "large", returnclass = "sf")
  boundary_adm1 <- rnaturalearth::ne_states(country = country_name, returnclass = "sf")
  
  # download airport coordinates
  my_airports <- read.csv(curl::curl("https://davidmegginson.github.io/ourairports-data/airports.csv")) |> 
    janitor::clean_names() |> 
    dplyr::filter(iata_code %in% airport_codes)
  
  airport_coords <- cbind(my_airports$longitude_deg[1], my_airports$latitude_deg[1])

  # download friction map
  friction <- malariaAtlas::getRaster(dataset_id = "Accessibility__202001_Global_Motorized_Friction_Surface", 
                                      shp = boundary)
  
  # identify which cell airport is in and give it a friction value of -1 to allow identification
  airport_cells <- terra::cellFromXY(friction, airport_coords)
  stopifnot(!anyNA(airport_cells))   # all points must fall within the raster
  
  friction[airport_cells] <- -1
  
  # calculate access time
  access <- terra::costDist(friction, target = -1, scale = 1, maxiter = 500) 
  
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
  pop_masked <- terra::resample(pop_masked, access, method = "near")  
  
  # keep travel time only where population > 0
  access2 <- terra::ifel(pop_masked$pop_count > 0 & !is.na(pop_masked$pop_count), access, NA)
  
  ################################################################################
  ## POPULATION-WEIGHTED ACCESSIBILITY INDEX
  ################################################################################
  ## calculate inverse travel time
  inv_access <- 1 / access2
  
  ## deal with Inf values
  ## for airport cells, travel time can be 0 and inverse Inf, set to 1/(travel time + 1)
  c(
    inf = global(is.infinite(inv_access), "sum", na.rm = TRUE)[[1]],
    na  = global(is.na(inv_access), "sum")[[1]],
    ok  = global(is.finite(inv_access), "sum", na.rm = TRUE)[[1]]
  )
  
  inv_access[is.infinite(inv_access)] <- 1 / (access + 1)
  
  ## multiply cell population by inverse travel time
  pop_match <- resample(pop_masked, inv_access, method = "near") # ensure extents match
  access_idx <- inv_access * pop_match
  
  ## normalized index (all cells sum to 1)
  access_idx_norm <- access_idx / global(access_idx, "sum", na.rm = TRUE)[[1]]
  
  ## estimate proportion of travellers within certain radii of airport
  my_radii <-  seq(10, 200, 10)
  
  travel_radius <- radius_proportions(
    radii_km       = my_radii,
    index_raster   = access_idx_norm,
    airport_code   = airport_codes,
    airport_coords = airport_coords
  )
  
  ## output
  final_raster <- c(access, access2, inv_access, access_idx, access_idx_norm)
  names(final_raster) <- c("time_to_apt", "time_to_apt_pop", "inv_time", "inv_timeXpop", "access_idx_norm")
  
  results_list <- list(
    raster = final_raster,
    boundary = boundary,
    boundary_adm1 = boundary_adm1,
    travel_radius = travel_radius
  )
  
  return(results_list)
  
}

################################################################################
## FUNCTION TO SUM INDEX VALUES FOR A RANGE OF RADII FROM AIRPORT
################################################################################
## function
radius_proportions <- function(airport_code, radii_km, index_raster, airport_coords) {
  
  radii_km <- sort(unique(radii_km))
  
  pt <- vect(airport_coords, crs = "EPSG:4326")
  
  props <- vapply(radii_km, function(r) {
    buf  <- buffer(pt, width = r * 1000, quadsegs = 90)   # width in metres
    vals <- extract(index_raster, buf, exact = TRUE)       # ID, <layer>, fraction
    sum(vals[[2]] * vals$fraction, na.rm = TRUE)
  }, numeric(1))
  
  dat <- dplyr::tibble(
    airport    = airport_code,
    radius_km  = radii_km,
    prop_cumul = props,
    pct_cumul    = round(props * 100, 1)
  )
  
  dat <- dat |> 
    mutate(
      prop = if_else(row_number() == 1, prop_cumul, prop_cumul - lag(prop_cumul))
    )
}      

################################################################################
## FUNCTION TO GET COORDINATES FOR SPECIFIC AIRPORTS
################################################################################

get_airport_coords <- function(airport_codes) {

  # download airport coordinates  
  my_airports <- read.csv(curl::curl("https://davidmegginson.github.io/ourairports-data/airports.csv")) |> 
    janitor::clean_names() |> 
    dplyr::filter(iata_code %in% airport_codes)
  
  airport_coords <- my_airports |> 
    dplyr::select(id, name, iso_country, iata_code, longitude_deg, latitude_deg)
  
  return(airport_coords)
  
}
