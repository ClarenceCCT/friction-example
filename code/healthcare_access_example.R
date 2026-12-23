## sample code to estimate access time to healthcare
## CCT
## 2026-12-21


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
require(patchwork)

options(scipen = 99)

source(here("code", "pop_functions.R"))


################################################################################
## LOAD DATA
################################################################################
## shape file for South Africa
my_country <- "Canada"

boundary <- ne_countries(country = my_country, scale = "large", returnclass = "sf")

#plot(boundary)

################################################################################
## GET ACCESS TO HEALTHCARE MAP
################################################################################
hc_access <- malariaAtlas::getRaster(dataset_id = "Accessibility__202001_Global_Motorized_Travel_Time_to_Healthcare", 
                                    shp = boundary)
#autoplot(friction)

f <- hc_access[[1]]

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

#autoplot(pop_co)

## mask cells with non-zero population
# 1. Check that the two rasters share the same grid
compareGeom(hc_access, pop_co, stopOnError = FALSE)

pop_co <- resample(pop_co, hc_access, method = "near")  

# 2. Keep travel time only where population > 0
hc_access2 <- ifel(pop_co$pop_count > 0 & !is.na(pop_co$pop_count), hc_access, NA)
#plot(hc_access2)

## calculate proportion of population in each cell
pop_prop <- pop_co$pop_count / global(pop_co$pop_count, "sum", na.rm = TRUE)[[1]]

################################################################################
## PLOT
################################################################################
access_plot <- ggplot() +
  geom_spatraster(data = hc_access2, show.legend = TRUE) +
  scale_fill_scico(palette = "acton", direction = -1, na.value = "white", transform = "log10") +
  geom_spatvector(data = boundary, fill = NA, colour = "black", linewidth = 0.5) +
  theme_minimal() +
  labs(
    #title = plot_title,
    #subtitle = plot_subtitle,
    fill = "Travel time to health facility"
  ) +
  theme(
    text = element_text(family = "Lato"),
    panel.grid = element_blank()
  )
  
pop_plot <- ggplot() +
  geom_spatraster(data = pop_prop, show.legend = TRUE) +
  scale_fill_scico(palette = "lipari", direction = -1, na.value = "white") +
  geom_spatvector(data = boundary, fill = NA, colour = "black", linewidth = 0.5) +
  theme_minimal() +
  labs(
    #title = plot_title,
    #subtitle = plot_subtitle,
    fill = "Proportion of population"
  ) +
  theme(
    text = element_text(family = "Lato"),
    panel.grid = element_blank()
  )

pop_plot + access_plot

## CONTINUE HERE
## CALCULATE CUMULATIVE DISTRIBUTION? WHAT % OF POPULATION IS WITHIN X MINUTES OF A HEALTH FACILITY?
## BY PROVINCE/TERRITORY
## 
