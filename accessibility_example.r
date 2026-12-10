## ----------------------------------------------------------------------------------------------------------------------
## accessibility_example.r
## Author: Amelia Bertozzi-Villa, Institute for Disease Modeling and University of Oxford
## Date: April 27th 2018
## Description: Example useage of MAP's malariaAtlas package and friction surface to find travel time to the nearest 
##               big mountain in Colorado State. Adapted from Dan Weiss' script at
##               https://map.ox.ac.uk/research-project/accessibility_to_cities/
##
## Citation: D.J. Weiss, A. Nelson, H.S. Gibson, W. Temperley, S. Peedell, A. Lieber, M. Hancher, E. Poyart, S. Belchior,
##           N. Fullman, B. Mappin, U. Dalrymple, J. Rozier, T.C.D. Lucas, R.E. Howes, L.S. Tusting, S.Y. Kang, E. Cameron,
##           D. Bisanzio, K.E. Battle, S. Bhatt, and P.W. Gething. A global map of travel time to cities to assess 
##           inequalities in accessibility in 2015. (2018). Nature. doi:10.1038/nature25181.
## ----------------------------------------------------------------------------------------------------------------------------

rm(list=ls())

## Packages
library(gdistance)
library(abind)
library(rje)
library(ggplot2)
library(malariaAtlas)
library(future)
library(sf)

## Plot defaults
theme_set(theme_minimal(base_size=14))

## Directories
main.dir <- "./"
setwd(main.dir)

## Input Files
points.filename <- "peaks.csv"

## Output Files
T.filename <- 'transmission.matrix.rds'
T.GC.filename <- 'geocorrected.transition.matrix.rds'
output.raster.filename <- 'travel.times.tif'


## Shapefile

##----------------------------------------------------------------
#  Use malariaAtlas to download a shapefile for Colorado state 
# (currently not working, see issue 32 on the malariaAtlas github https://github.com/malaria-atlas-project/malariaAtlas)
# USA.shp <- malariaAtlas::getShp(ISO = "USA", admin_level = "admin1")
# analysis.shp <- USA.shp[USA.shp@data$name=="Colorado",]
# plot(analysis.shp, main="Shape for Clipping")
##----------------------------------------------------------------

# Until the above bug is fixed: use the GADM shapefiles added to this repo to access the Colorado state shapefile

USA.shp <- readRDS("gadm36_USA_1_sp.rds")
analysis.shp <- USA.shp[USA.shp@data$NAME_1=="Colorado",]
plot(analysis.shp, main="Shape for Clipping")
analysis_sf <- st_as_sf(analysis.shp)
st_crs(analysis_sf) <- 4326

## Friction:

# Extract friction surface, clipped to shapefile
friction <- malariaAtlas::getRaster(dataset_id = "Accessibility__202001_Global_Motorized_Friction_Surface", 
                                    shp = analysis_sf)
autoplot(friction)

## Create travel cost matrix from friction surface using terra
airports <- cbind(lon = c(-104.6732, -104.7008),
                  lat = c(39.8617, 38.8058))

f <- friction[[1]]

# points: two-column matrix of lon/lat for your destinations
cells <- terra::cellFromXY(f, airports)
stopifnot(!anyNA(cells))   # all points must fall within the raster

f[cells] <- -1             # flag destinations with a value friction never takes

access <- terra::costDist(f, target = -1, scale = 1, maxiter = 500)

plot(access)
points(airports)



