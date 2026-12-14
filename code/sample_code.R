## code to estimate proportion of travellers originating from a radius of certain distance from 
## user-defined airport 
## calls calculate_airport_accessibility.R
## CCT
## 2026-12-14

#################################################################################
## DEFINE PARAMETERS
#################################################################################
## user defines 3 parameters:
## source country
## airport code (3-letter IATA code)
## radius from airport in metres
## note: if >1 airport code specified, code calculates travel time to most easily accessible airport
## but does not specify which airport that is

my_country <- "Ethiopia"
airport_codes <- "ADD"
my_radius <- 100000

#################################################################################
## CALL SCRIPT
#################################################################################
source(here::here("code", "calculate_airport_accessibility.R"))
