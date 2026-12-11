## example travel time to Johannesburg airport
## CCT
## 2026-12-10

################################################################################
## PRELIMINARIES
################################################################################
## load libraries
require(tidyverse)
require(here)
require(rnaturalearth)
require(sf)
require(terra)

options(scipen = 99)


################################################################################
## LOAD DATA
################################################################################
## shape file for South Africa
my_country <- "South Africa"

boundary <- ne_countries(country = my_country, scale = "large", returnclass = "sf")

## define airports
airport_codes <- c("JNB")

my_airports <- read.csv(curl::curl("https://davidmegginson.github.io/ourairports-data/airports.csv")) |> 
  janitor::clean_names() |> 
    filter(iata_code %in% airport_codes)

airport_coords <- cbind(my_airports$longitude_deg[1], my_airports$latitude_deg[1])

################################################################################
## GET FRICTION MAP
################################################################################
friction <- malariaAtlas::getRaster(dataset_id = "Accessibility__202001_Global_Motorized_Friction_Surface", 
                                    shp = boundary)
autoplot(friction)


f <- friction[[1]]

# points: two-column matrix of lon/lat for your destinations
cells <- terra::cellFromXY(f, airport_coords)
stopifnot(!anyNA(cells))   # all points must fall within the raster

f[cells] <- -1             # flag destinations with a value friction never takes

access <- terra::costDist(f, target = -1, scale = 1, maxiter = 500)

plot(access)
points(airports)

## CONTINUE HERE: NEED TO ADD POPULATION LAYER AND CREATE TRAVEL PROPENSITY INDEX (E.G. POPULATION * 1/TRAVEL TIME)
