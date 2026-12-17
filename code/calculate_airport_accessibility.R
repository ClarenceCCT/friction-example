## code to estimate proportion of travellers originating from a radius of certain distance from 
## user-defined airport 
## CCT
## 2026-12-14

################################################################################
## PRELIMINARIES
################################################################################
## load libraries
require(tidyverse)
require(here)
require(rnaturalearth)
require(sf)
require(terra)
require(tidyterra)
require(scico)
require(jsonlite)
require(countrycode)
require(extrafont)

options(scipen = 99)


################################################################################
## LOAD DATA
################################################################################
## shape file for South Africa
#my_country <- "South Africa"

boundary <- ne_countries(country = my_country, scale = "large", returnclass = "sf")

## define airports
#airport_codes <- c("JNB")

my_airports <- read.csv(curl::curl("https://davidmegginson.github.io/ourairports-data/airports.csv")) |> 
  janitor::clean_names() |> 
  filter(iata_code %in% airport_codes)

airport_coords <- cbind(my_airports$longitude_deg[1], my_airports$latitude_deg[1])

################################################################################
## GET FRICTION MAP
################################################################################
friction <- malariaAtlas::getRaster(dataset_id = "Accessibility__202001_Global_Motorized_Friction_Surface", 
                                    shp = boundary)
#autoplot(friction)

f <- friction[[1]]

# points: two-column matrix of lon/lat for your destinations
cells <- terra::cellFromXY(f, airport_coords)
stopifnot(!anyNA(cells))   # all points must fall within the raster

f[cells] <- -1             # flag destinations with a value friction never takes

access <- terra::costDist(f, target = -1, scale = 1, maxiter = 500)

#plot(access)
#points(airports)

################################################################################
## GET POPULATION DATA
################################################################################
## get list of datasets for South Africa from worldpop.org
## the Global2 (R2025A) series has annual estimates for 2015 to 2030.
# year <- 2026   # any year from 2015 to 2030
# country_code <- countrycode(my_country, origin = "country.name", destination = "iso3c") 
# country_code2 <- str_to_lower(country_code)
# 
# url <- sprintf(
#   "https://data.worldpop.org/GIS/Population/Global_2015_2030/R2025A/%d/%s/v1/1km_ua/constrained/%s_pop_%d_CN_1km_R2025A_UA_v1.tif",
#   year, country_code, country_code2, year
# )
# 
# ## download temporary file
# outfile <- sprintf("%s_pop_%d_1km.tif", country_code2, year)
# 
# options(timeout = 3600)
# download.file(url, outfile, mode = "wb")
# 
# ## load from temporary file
# pop <- rast(outfile)
# 
# ## set common CRS and crop to country boundary
# co <- project(vect(boundary), crs(pop))
# pop_co <- mask(crop(pop, co), co)

## plot
#plot(pop_co)

################################################################################
## GET POPULATION DATA: USING DOWNLOADED TIF FILE
################################################################################
## use custom function to get population data for country
pop <- get_pop_index(my_country)

## set common CRS and crop to country boundary
co <- project(vect(boundary), crs(pop))
pop_co <- mask(crop(pop, co), co)


################################################################################
## POPULATION-WEIGHTED ACCESSIBILITY INDEX
################################################################################
## calculate inverse travel time
inv_access <- 1 / access

## deal with Inf values
## for airport cells, travel time can be 0 and inverse Inf, set to 1/(travel time + 1)
c(
  inf = global(is.infinite(inv_access), "sum", na.rm = TRUE)[[1]],
  na  = global(is.na(inv_access), "sum")[[1]],
  ok  = global(is.finite(inv_access), "sum", na.rm = TRUE)[[1]]
)

inv_access[is.infinite(inv_access)] <- 1 / (access + 1)

## multiply cell population by inverse travel time
pop_match <- resample(pop_co, inv_access, method = "near") # ensure extents match
access_idx <- inv_access * pop_match

## normalized index (all cells sum to 1)
access_idx_norm <- access_idx / global(access_idx, "sum", na.rm = TRUE)[[1]]

plot_title <- paste0(my_country, ": ", airport_codes, " airport")
plot_subtitle <- paste0("Estimated proportion of air travellers originating from each 1km cell")

travel_map_1km <- ggplot() +
  geom_spatraster(data = access_idx_norm, show.legend = TRUE) +
  scale_fill_scico(palette = "acton", direction = -1, na.value = "white") +
  geom_spatvector(data = boundary, fill = NA, colour = "black", linewidth = 0.5) +
  theme_minimal() +
  labs(
    title = plot_title,
    subtitle = plot_subtitle,
    fill = ""
  ) +
  theme(
    text = element_text(family = "Lato"),
    panel.grid = element_blank()
  )

################################################################################
## SUM INDEX VALUES WITHIN DEFINED RADIUS OF AIRPORT
################################################################################
## create spatial vector for airport coordinates
pt <- vect(airport_coords, crs = "EPSG:4326")

## set radius
radius_m <- my_radius # in metres
buf <- buffer(pt, width = radius_m, quadsegs = 90) 
# note that buffer measures width in metres along Earth's surface (not degrees)
# quadsegs determins the number of linear segments used to approximate each quarter of a circle
# e.g. quadsegs = 90 means a polygon of 4 * 90 = 360 sides is used to approximate a circle of radius = radius_m

## extract dataframe of values within radius - for cells at the boundary, values are proportionate to fraction within radius
vals <- extract(access_idx_norm, buf, exact = TRUE) # columns: ID, <layer>, fraction

## calculate proportion of travel expected to be accounted for by population within radius
radius_prop <- sum(vals[[2]] * vals$fraction, na.rm = TRUE)
travel_p <- paste0(as.character(round(radius_prop * 100, 1)), "%")
radius_km <- radius_m / 1000
print(paste0(travel_p, " of air travellers estimated to originate from within a " , radius_km, " radius of ", airport_codes, " airport")) # 85% of travel expected within 100km of JNB (75% within 50km)

################################################################################
## FUNCTION TO SUM INDEX VALUES FOR A RANGE OF RADII FROM AIRPORT
################################################################################
## function
radius_proportions <- function(airport_coords, radii_km, index_raster,
                               airport_code = NA_character_) {
  
  stopifnot(nrow(airport_coords) == 1,      # one airport per call
            all(radii_km > 0))
  
  radii_km <- sort(unique(radii_km))
  
  pt <- vect(airport_coords, crs = "EPSG:4326")
  
  props <- vapply(radii_km, function(r) {
    buf  <- buffer(pt, width = r * 1000, quadsegs = 90)   # width in metres
    vals <- extract(index_raster, buf, exact = TRUE)       # ID, <layer>, fraction
    sum(vals[[2]] * vals$fraction, na.rm = TRUE)
  }, numeric(1))
  
  data.frame(
    airport    = airport_code,
    radius_km  = radii_km,
    proportion = props,
    percent    = round(props * 100, 1)
  )
}      

## example use
my_radii <-  c(10, 20, 50, 100, 200)

res <- radius_proportions(
  airport_coords = airport_coords,
  radii_km       = my_radii,
  index_raster   = access_idx_norm,
  airport_code   = airport_codes
)

res

travel_plot <- res |> 
  ggplot(aes(x = radius_km, y = percent)) +
  geom_point(size = 4, shape = 1, fill = "white", col = "black") +
  geom_line(size = 0.75, col = "gray50") +
  labs(
    x = "Radius from airport",
    y = "Estimated percentage of travellers"
  ) +
  theme_minimal() +
  theme(
    text = element_text(family = "Lato"),
    axis.text = element_text(size = 12),
    axis.title.x = element_text(size = 16, margin = margin(t = 15)),
    axis.title.y = element_text(size = 16, margin = margin(r = 15))
  )

## plot of cumulative traveller % as a function of distance
travel_plot

## One buffer polygon per radius, stacked into a single SpatVector
rings <- do.call(rbind, lapply(my_radii, function(r) {
  pt <- vect(airport_coords, crs = "EPSG:4326")
  b <- buffer(pt, width = r * 1000, quadsegs = 90)   # width in metres
  b$radius_km <- r
  b
}))
rings$percent <- res$percent[match(rings$radius_km, res$radius_km)]

## Label positions: top of each circle (1 degree of latitude is about 111.32 km)
# lab_df <- data.frame(
#   lon     = geom(pt)[1, "x"],
#   lat     = geom(pt)[1, "y"] + res$radius_km / 111.32,
#   percent = res$percent,
#   label   = paste0(res$radius_km, " km: ", res$percent, "%")
# )
# labels <- vect(lab_df, geom = c("lon", "lat"), crs = "EPSG:4326", keepgeom = FALSE)

## Place each label on its circle at a chosen bearing (0 = north, 180 = south)
ctr      <- crds(pt)[1, ]
bearings <- rep(c(0, 180), length.out = nrow(res))   # alternate top / bottom

lab_df <- data.frame(
  lat = ctr["y"] + res$radius_km * cos(bearings * pi / 180) / 111.32,
  lon = ctr["x"] + res$radius_km * sin(bearings * pi / 180) /
    (111.32 * cos(ctr["y"] * pi / 180)),
  label = paste0(res$radius_km, " km: ", res$percent, "%"),
  vjust = ifelse(bearings == 0, -0.4, 1.4)   # text above the top, below the bottom
)

## Map
## Draw largest radius first so smaller rings sit on top
rings <- rings[order(rings$radius_km, decreasing = TRUE), ]

p <- ggplot() +
  geom_spatvector(data = boundary, fill = "grey95", colour = "black", linewidth = 0.5) +
  geom_spatvector(data = rings, aes(fill = percent), colour = "black", linewidth = 0.5) +
  geom_spatvector(data = pt, colour = "black", size = 1) +
  geom_label(data = lab_df, aes(x = lon, y = lat, label = label, vjust = vjust),
             size = 3, linewidth = 0, fill = alpha("white", 0.7)) +
  scale_fill_scico(palette = "acton", limits = c(0, 100),
                   name = "% of travellers\nwithin radius") +
  theme_minimal() +
  theme(panel.grid = element_blank())

p
