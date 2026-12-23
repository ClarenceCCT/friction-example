my_country <- "Ethiopia"
my_airport <- "ADD"

et_access <- get_hc_access(my_country)

et_airport <- get_airport_access(my_country, my_airport)

## plot healthcare access
hc_plot <- ggplot() +
  geom_spatraster(data = et_access$raster$hc_time, show.legend = TRUE) +
  scale_fill_scico(palette = "acton", direction = -1, na.value = "white", transform = "log10") +
  geom_spatvector(data = et_access$boundary_adm1, fill = NA, colour = "gray50", linewidth = 0.75) +
  geom_spatvector(data = et_access$boundary, fill = NA, colour = "black", linewidth = 0.5) +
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

## plot airport access
apt_plot <- ggplot() +
  geom_spatraster(data = et_airport$raster$access_idx_norm, show.legend = TRUE) +
  scale_fill_scico(palette = "acton", direction = -1, na.value = "white") +
  geom_spatvector(data = et_airport$boundary_adm1, fill = NA, colour = "gray50", linewidth = 0.75) +
  geom_spatvector(data = et_airport$boundary, fill = NA, colour = "black", linewidth = 0.5) +
    theme_minimal() +
  labs(
    #title = plot_title,
    #subtitle = plot_subtitle,
    fill = "Estimated proportion of air travellers from cell"
  ) +
  theme(
    text = element_text(family = "Lato"),
    panel.grid = element_blank()
  )

## radius plot
radius_plot <- ggplot(data = et_airport$travel_radius, aes(x = radius_km, y = prop)) +
  geom_point(col = "black") +
  geom_line(col = "maroon") +
  scale_x_continuous(limits = c(0, 200), breaks = seq(0, 200, 20)) +
  labs(
    x = "Distance from airport (km)",
    y = "Proportion of travellers"
  ) +
  theme_minimal() +
  theme(
    text = element_text(family = "Lato"),
    axis.text = element_text(size = 10),
    axis.title.x = element_text(size = 14, margin = margin(t = 10)),
    axis.title.y = element_text(size = 14, margin = margin(r = 10))
  )

apt_plot + hc_plot

(apt_plot + hc_plot) /
  (radius_plot + plot_spacer())

#################################################################################
## CALCULATE WHAT % OF POPULATION CAN REACH HEALTHCARE WITHIN X MINUTES
#################################################################################
## download population data
#et_pop <- get_pop_index(my_country)

## get airport coordinates
airport_dat <- get_airport_coords(my_airport) 

airport_coords <- c(airport_dat$longitude_deg[[1]], airport_dat$latitude_deg[[1]])

access_rings <- access_by_ring(
  travel_time    = et_access$raster$hc_time,
  pop            = et_access$raster$pop_count,
  coord          = airport_coords,      # lon, lat
  radii_km       = c(10, 20, 50, 100),
  thresholds_min = c(60, 120, 360)             # 1 h, 2 h, 6 h
)

## plot
my_palette <- scico::scico(4, palette = "lipari", begin = 0.2, end = 0.7)

ring_plot <- ggplot(access_rings, aes(x = threshold_min /60, y = prop_accessible,
                colour = ring, group = ring)) +
  geom_line(size = 1) + 
  geom_point(size = 1) +
  scale_y_continuous(limits = c(0.5, 1), breaks = seq(0.5, 1, 0.1)) +
  scale_x_continuous(limits = c(0, 6), breaks = seq(0, 6, 1)) +
  scale_colour_manual(values = my_palette) +
  labs(x = "Motorized travel time to health facility (hours)", y = "Proportion with access",
       colour = "Distance from airport") +
  theme_minimal() +
  theme(
    text = element_text(family = "Lato"),
    axis.text = element_text(size = 10),
    axis.title.x = element_text(size = 14, margin = margin(t = 15)),
    axis.title.y = element_text(size = 14, margin = margin(r = 15))
  )

(apt_plot + hc_plot) /
  (radius_plot + ring_plot)
