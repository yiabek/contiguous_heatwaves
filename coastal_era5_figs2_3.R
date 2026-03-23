library(broom)
library(tidyverse)
library(ggplot2)
library(lubridate)
library(corrplot)
library(ggh4x)
library(cowplot)
library(ggridges)
library(geosphere)
library(zoo)
library(slider)
library(purrr)
library(trend)
library(dplyr)
library(ggpubr)
library(egg)
library(sp)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(lwgeom)
library(units)
library(scales)


##### ************ DETRENDED DATA ************ ###
### COMMENT OUT WHEN CALCULATING TRENDS
# Input filename
t2m_fn <- "~/Documents/record_smashers/csv/cc3d_Tmax_2sig_19401201_20241130_detrended_stitched_era5test.csv"

## Output filenames
writename_long <- "/Users/yiannabekris/Documents/record_smashers/csv/char_t2m_2sigera5_19400101_20241231_long_dt_cc3d_updated_fix.csv"
writename_wide <- "/Users/yiannabekris/Documents/record_smashers/csv/chars_t2m_2sigpera5_100k_19400301_20241130_dt_cc3d_updated_fix.csv"
writename_avgs <- "/Users/yiannabekris/Documents/record_smashers/csv/chars_t2m_2sigera5_100k_19400301_20241130_peak_avgs_dt_phase_cc3d_updated_fix.csv"

# ## Shapefiles for ocean and land
land_path <- "/Users/yiannabekris/Documents/record_smashers/scripts/ne_110m_land/ne_110m_land.shp"
ocean_path <- "/Users/yiannabekris/Documents/record_smashers/scripts/ne_110m_ocean/ne_110m_ocean.shp"

land_data <- st_read(land_path)
ocean_data <- st_read(ocean_path)

## Set heatwave duration
min_heatwave_duration = 3

### =========================================== ###
### ========= COASTAL BUFFER CREATION ========= ###
### =========================================== ###

# Linking to GEOS 3.11.1, GDAL 3.6.2, PROJ 9.1.1; sf_use_s2() is TRUE
sf_extSoftVersion()

# sf_use_s2(FALSE) # world as flat, 2-D!
sf_use_s2(FALSE) # world as flat, 2-D!

# Spherical geometry (s2) switched off
st_point(c(170, 0)) |>
  st_sfc(crs = 4326) |>
  st_buffer(units::set_units(15, degrees)) |>  # degrees!
  st_wrap_dateline(options = c("WRAPDATELINE=YES", "DATELINEOFFSET=180")) |>
  plot()

### This one works
robin = CRS("+proj=robin +lon_0=0 +x_0=0 +y_0=0 +ellps=WGS84 +datum=WGS84 +units=m +no_defs")

ROI = ne_countries(returnclass = 'sf') %>%
  st_combine() %>%
  st_transform(robin)

#get coastline data
coast<-rnaturalearth::ne_coastline(scale = 110,
                                   returnclass = "sf")

#cleanup coastline
coast<-sf::st_union(coast)
coast<-sf::st_make_valid(coast)
coast<-sf::st_wrap_dateline(coast)

#create a buffered shape using terra's buffer
c_buffer<-terra::vect(coast)
terra::crs(c_buffer)<-"epsg:4326"
c_buffer<-terra::buffer(c_buffer, 
                        width = 150000 #150 km in meters
)

c_buffer<-sf::st_as_sf(c_buffer)

#plot results
ggplot2::ggplot()+ theme_bw() +
  ggplot2::geom_sf(data = c_buffer,
                   fill = "lightBlue")+
  ggplot2::geom_sf(data = coast,
                   fill = "grey")

## Create map with latitude lines
# Robinson projection (Robinson is not part of EPSG, so we use its PROJ string)
# Define projection
robinson_crs <- "+proj=robin +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

# Climate zone label positions (longitude, latitude, label)
zone_labels <- data.frame(
  lon = c(-165, -168, -168, -180, -180),
  lat = c(0, 40, -40, 70, -70),
  label = c("Tropics", "Temperate", "Temperate", "Polar", "Polar")
)

# Convert to sf and reproject
zone_labels_sf <- st_as_sf(zone_labels, coords = c("lon", "lat"), crs = 4326)
zone_labels_sf <- st_transform(zone_labels_sf, crs = robinson_crs)

# Reproject your original shapes
c_buffer_proj <- st_transform(c_buffer, crs = robinson_crs)
coast_proj <- st_transform(coast, crs = robinson_crs)

# Define latitude lines
lat_lines <- st_sfc(
  st_linestring(matrix(c(-180, 23.5, 180, 23.5), ncol = 2, byrow = TRUE)),
  st_linestring(matrix(c(-180, -23.5, 180, -23.5), ncol = 2, byrow = TRUE)),
  st_linestring(matrix(c(-180, 65, 180, 65), ncol = 2, byrow = TRUE)),
  st_linestring(matrix(c(-180, -65, 180, -65), ncol = 2, byrow = TRUE)),
  crs = 4326
) %>% st_transform(crs = robinson_crs)

# Final plot
ggplot() +
  theme_void() +
  geom_sf(data = c_buffer_proj, fill = "lightblue") +
  geom_sf(data = coast_proj, fill = "black") +
  geom_sf(data = lat_lines, color = "grey", linetype = "dashed") +
  geom_sf_text(data = zone_labels_sf, aes(label = label), size = 4, fontface = "bold") +
  coord_sf(crs = robinson_crs) +
  labs(title = "Coastal Buffer and Latitudinal Zones")


### =============================================================== ###
### CALCULATE LAND, COASTAL, AND OCEAN AREA FOR WEIGHTING FREQUENCY ###
### =============================================================== ###

# Equal-area projection (World Cylindrical Equal Area)
crs_equal_area <- "+proj=cea +lon_0=0 +lat_ts=30 +datum=WGS84 +units=m +no_defs"

land_data_proj <- st_transform(land_data, crs = crs_equal_area)
ocean_data_proj <- st_transform(ocean_data, crs = crs_equal_area)

## Area in square kilometers
land_area_km2 <- sum(st_area(land_data_proj))
ocean_area_km2 <- sum(st_area(ocean_data_proj))

## Coastal buffer projection
c_buffer_proj <- st_transform(c_buffer, crs = st_crs(land_data_proj))

## Plot to make sure it's correct
ggplot2::ggplot()+ theme_bw() +
  ggplot2::geom_sf(data = c_buffer_proj,
                   fill = "lightBlue")+
  ggplot2::geom_sf(data = coast,
                   fill = "grey")

## Coastal buffer area in sq m
buffer_area_m2 <- st_area(c_buffer_proj)

# Define latitudinal bands (in WGS84)
tropics <- st_as_sfc(st_bbox(c(xmin = -180, xmax = 180, ymin = -23.5, ymax = 23.5), crs = 4326))
temp_north <- st_as_sfc(st_bbox(c(xmin = -180, xmax = 180, ymin = 23.5, ymax = 65), crs = 4326))
temp_south <- st_as_sfc(st_bbox(c(xmin = -180, xmax = 180, ymin = -65, ymax = -23.5), crs = 4326))
polar_north <- st_as_sfc(st_bbox(c(xmin = -180, xmax = 180, ymin = 65, ymax = 90), crs = 4326))
polar_south <- st_as_sfc(st_bbox(c(xmin = -180, xmax = 180, ymin = -90, ymax = -65), crs = 4326))

# Combine into single zones
temperate <- st_union(temp_north, temp_south)
polar <- st_union(polar_north, polar_south)

# Transform to equal area
tropics_proj <- st_transform(tropics, crs_equal_area)
temperate_proj <- st_transform(temperate, crs_equal_area)
polar_proj <- st_transform(polar, crs_equal_area)


## Load CSVs with data
t2m_df <- read_csv(t2m_fn)

## Delineate column names and add them to each dataframe
column_names <- c('Date','Label','Extent','Land Extent',
                  'Event Land Fraction','CI',
                  'Intensity', 'Peak Intensity',
                  'Centroid Latitude','Centroid Longitude',
                  'Peak Latitude','Peak Longitude','Duration')

colnames(t2m_df) <- column_names

## Remove the "background blob" which will have an intensity < 2
event_char <- t2m_df %>%
  filter(Label != 0)

## Convert extent from sq km to 1000 sq km
event_char[["Extent"]] <- event_char[["Extent"]] / 1000
event_char[["Land Extent"]] <- event_char[["Land Extent"]] / 1000

## Read in ENSO data from NOAA
nino_fn <- "/Users/yiannabekris/Documents/record_smashers/csv/oni_phase_by_rolling_non_5.csv"
nino_oni <- read.csv(nino_fn, head = TRUE, sep=",")

# Convert the Date column to POSIXct format
nino_oni <- nino_oni %>%
  mutate(time = as.POSIXct(time, format = "%Y-%m-%d"))

### Create month, year, and day columns
nino_oni <- nino_oni %>%
            mutate(Year = lubridate::year(time),
                 Month = lubridate::month(time))

## Convert December to the following year, so it is clustered with
## the following January and February
nino_oni <- nino_oni %>% mutate(
  Year = ifelse(
    Month == 12, Year + 1, Year
  )
)

## Rename other columns so they are no longer abbreviations
nino_oni <- nino_oni %>%
    rename(
    Index = oni
  )

## Remove January and February 1950 because there is no December 1949,
## and remove December 2023 (which will be 2024 in data)
nino_oni <- nino_oni %>%
  filter(
      !Year %in% c(2025)
  )

## Add a "Season" column that can be used for joins
nino_oni_sub <- nino_oni %>%
  mutate(
    Season = case_when(
      Month %in% c(6, 7, 8)  ~ "JJA" ,
      Month %in% c(9, 10, 11)  ~ "SON"  ,
      Month %in% c(12, 1, 2)  ~ "DJF"  ,
      Month %in% c(3, 4, 5) ~ "MAM"
    )
  )

## Create a temporary "Phase" column for counts
nino_oni_phase <- nino_oni_sub %>% 
  mutate(Phase = case_when(
    Index > 0.5 ~ 'Positive',
    Index < -0.5 ~ 'Negative',
    TRUE ~ 'Neutral'
  ))

## Identify breaks
nino_oni_phase <- nino_oni_phase %>%
  mutate(grouped = cumsum(lag(Phase, default = first(Phase)) != Phase))

## Count occurrences of each value within groups
phase_counts <- nino_oni_phase %>%
  group_by(grouped) %>%
  mutate(Phase_Count = n()) %>%
  ungroup() %>%
  select(-grouped)

## Now find where the "Positive" and "Negative" phases occur
## for 5 consecutive months to identify the "real" phases
phase_counts <- phase_counts %>%
  mutate(New = case_when(
    (Phase == "Neutral") | (Phase_Count < 5) ~ "Neutral",
    (Phase == "Positive") & (Phase_Count > 4) ~ "Positive",
    (Phase == "Negative") & (Phase_Count > 4) ~ "Negative",
  ))

## Replace phase column
enso_idxs <- phase_counts %>%
  select(-Phase, -Phase_Count) %>%
  rename("Phase" = "New")

enso_idxs <- enso_idxs %>%
  select(Phase, Season, Month, Year, Index)

# enso_idxs <- enso_idxs %>%
#   filter(
#     Year > 1939
#   )

# Convert the Date column to POSIXct format
event_char <- event_char %>%
  mutate(Date = as.POSIXct(Date, format = "%m/%d/%Y"))

## Convert to date
event_char[["Date"]] <- as.Date(event_char[["Date"]])

## Create a sequence of dates to fill between days without heatwaves
start_date <- as.Date("1940-12-01")
end_date <- as.Date("2024-11-30")
all_dates <- seq(start_date, end_date, by="day")
all_dates <- all_dates[!(month(all_dates) == 2 & day(all_dates) == 29)]

## Use the 'complete()' function to fill in the missing dates
event_char_filled <- event_char %>%
  complete(Date = all_dates)


event_char_filled <- event_char_filled %>%
  group_by(Label) %>%
  mutate(
    start_date = min(Date),  # Get the event start date
    Year = year(start_date),
    Month = month(start_date),
    Year = ifelse(Month == 12, Year + 1, Year),  # Adjust year if December
    Season = case_when(
      Month %in% c(6, 7, 8) ~ "JJA",
      Month %in% c(9, 10, 11) ~ "SON",
      Month %in% c(12, 1, 2) ~ "DJF",
      Month %in% c(3, 4, 5) ~ "MAM"
    )
  ) %>%
  ungroup() %>%
  select(-start_date)  # Remove the temporary column

event_char_filled <- event_char_filled %>%
  filter(
    !Year %in% c(1939, 2025)
  )


### ==================================================================== ###
### ============ ADDING HEATWAVE GROUPS AND CHARACTERISTICS ============ ###
### ==================================================================== ###
## ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ ##

## Delineate heatwave types based on centroid location
## Create two new columns "Max Latitude" and "Max Longitude"
## Find row with max Peak Intensity 
event_char_filled <- event_char_filled %>%
  group_by(Label) %>% na.omit() %>%
  mutate(
    `Max Latitude` = `Centroid Latitude`[which.max(`Peak Intensity`)],
    `Max Longitude` = `Centroid Longitude`[which.max(`Peak Intensity`)]
  ) %>%
  ungroup()

# Convert the points dataframe to an sf object (if not already done)
points_sf <- st_as_sf(event_char_filled, coords = c("Max Longitude", "Max Latitude"), crs = 4326)

# Set the projected CRS (Robinson)
projected_crs <- st_crs("+proj=robin +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs")

# Transform the coordinates of both points and the land, ocean, and buffer geometries into the same CRS
points_projected <- st_transform(points_sf, crs = projected_crs)
buffer_projected <- st_transform(c_buffer, crs = projected_crs)
land_projected <- st_transform(land_data, crs = projected_crs)
ocean_projected <- st_transform(ocean_data, crs = projected_crs)

# Now check which points are inside the buffer (coastal points)
points_within_buffer <- st_intersects(points_projected, buffer_projected)

# Classify points as 'Coastal' if inside the buffer
event_char_filled[["Heatwave Type"]] <- ifelse(lengths(points_within_buffer) > 0, "Coastal", NA)
# Now check which points are on land
points_on_land <- st_intersects(points_projected, land_projected)

# Classify points as 'Land' if inside the land geometry
event_char_filled[["Heatwave Type"]][is.na(event_char_filled[["Heatwave Type"]]) & lengths(points_on_land) > 0] <- "Terrestrial"

# Now check which points are on ocean
points_on_ocean <- st_intersects(points_projected, ocean_projected)

# Classify points as 'Ocean' if inside the ocean geometry
event_char_filled[["Heatwave Type"]][is.na(event_char_filled[["Heatwave Type"]]) & lengths(points_on_ocean) > 0] <- "Marine"


# Filter out points that are inside the buffer
points_inside_buffer <- points_sf[lengths(points_within_buffer) > 0, ]

### ===================== MORE DEFINITIONS ===================== ###
## Categorize each event type by latitudinal zone
event_char_filled <- event_char_filled %>%
  mutate(`Latitudinal Zone` = case_when(
    `Max Latitude` >= -23.5 & `Max Latitude` <= 23.5 ~ 'Tropics',
    `Max Latitude` < -23.5 & `Max Latitude` >= -65 ~ 'Temperate',
    `Max Latitude` > 23.5 & `Max Latitude` <= 65 ~ 'Temperate',
    `Max Latitude` < -65 ~ 'Polar',
    `Max Latitude` >  65 ~ 'Polar'
  )
  )

## Find the heatwave hemisphere
event_char_filled <- event_char_filled %>%
  mutate(Hemisphere = case_when(
    `Centroid Latitude` >  0 ~ "Northern",
    `Centroid Latitude` <= 0 ~ "Southern"
  ))

## Create a "Global Season" column
event_char_filled <- event_char_filled %>%
  mutate(
    `Global Season` = case_when(
      (Hemisphere == "Northern" & Season %in% c("DJF")) ~ "Winter",
      (Hemisphere == "Southern" & Season %in% c("JJA")) ~ "Winter",
      (Hemisphere == "Northern" & Season %in% c("MAM")) ~ "Spring",
      (Hemisphere == "Southern" & Season %in% c("SON")) ~ "Spring",
      (Hemisphere == "Northern" & Season %in% c("JJA")) ~ "Summer",
      (Hemisphere == "Southern" & Season %in% c("DJF")) ~ "Summer",
      (Hemisphere == "Northern" & Season %in% c("SON")) ~ "Fall",
      (Hemisphere == "Southern" & Season %in% c("MAM")) ~ "Fall"
    )
  )

### =============== CALCULATE CHARACTERISTICS =============== ### 
### =================== CALCULATE DURATION =================== ###
duration_df <- event_char_filled %>%
  group_by(Label) %>%
  mutate(Duration = n())

## Ensure duration is only stored in one row for multiday events
duration_df <- duration_df %>%
  na.omit() %>%
  group_by(Label) %>%
  mutate(distinct_duration = ifelse(row_number() == which.min(Duration), Duration, NA)) %>%
  ungroup()

duration_df <- duration_df %>%
  rename("Distinct Duration" = "distinct_duration")

## Calculate "Concurrence"
concurrence_prep <- duration_df %>%
  group_by(Date, `Heatwave Type`) %>%
  mutate(Concurrence = n()) %>%
  ungroup()

concurrence_df <- concurrence_prep %>%
  group_by(Date, `Heatwave Type`) %>%
  mutate(distinct_concurrence = ifelse(row_number() == which.min(Concurrence), Concurrence, NA)) %>%
  ungroup()

event_df <- concurrence_df %>%
  select(-Concurrence) %>%
  rename("Concurrence" = "distinct_concurrence")

## Join ENSO and event data frames together
event_char_filled <- event_df %>% distinct()

## Set heatwave duration
min_heatwave_duration = 3

## Ensure there are only events which are 3 days or longer
event_char_filled <- event_char_filled %>%
  filter(
    Duration >= min_heatwave_duration
  )

## Remove "Duration" because it repeats
event_char_filled <- event_char_filled %>%
  select(-Duration)

## Rename "Distinct Duration" as "Duration"
event_char_filled <- event_char_filled %>%
  rename(Duration = `Distinct Duration`)


## Create a "Period" category
event_char_filled <- event_char_filled %>%
  mutate(
    Period = case_when(
      Year < 1990 ~ "1940-1989",
      Year >= 1990 ~ "1990-2024"
    )
  )

## Remove duplicates
event_char_filled <- event_char_filled %>%
  distinct()

## Make a copy for joing ENSO data
event_char_filled_copy <- event_char_filled

## Join ENSO data to event data
event_char_filled <- left_join(
  event_char_filled, enso_idxs,
  by = c(
    "Month", "Year", "Season"
  )
)

## Make a longer dataframe so the data are "tidy"
events_longer <- event_char_filled %>% pivot_longer(
  cols = c('Extent',
           'Intensity','Peak Intensity',
           'Duration',
           'Concurrence',
  ),
  names_to = "Metric",
  values_to = "Quantity"
)

event_avgs <- event_char_filled %>%
  group_by(Label, `Heatwave Type`, `Latitudinal Zone`) %>%
  summarise(`Peak Extent` = max(Extent, na.rm=TRUE),
            `Mean Intensity` = mean(Intensity, na.rm=TRUE),
            `Peak Intensity` = max(`Peak Intensity`, na.rm=TRUE),
            `Peak Latitude` = median(`Max Latitude`, na.rm=TRUE),
            `Peak Longitude` = median(`Max Longitude`, na.rm=TRUE),
            `Duration` = mean(Duration, na.rm=TRUE)) %>%
  ungroup()


## Save CSV
write.csv(event_char_filled, writename_wide)
write.csv(event_avgs, writename_avgs)
write.csv(events_longer, writename_long)

event_avgs <- event_avgs %>% pivot_longer(
  cols = c('Peak Extent',
           'Mean Intensity','Peak Intensity',
           'Duration'),
  names_to = "Metric",
  values_to = "Quantity"
)

events_avgs <- event_avgs %>%
  filter(
    Metric %in% c(
      'Peak Intensity', 'Duration',
      'Peak Extent', 'Mean Intensity'
    ) 
  ) %>%
  distinct(Metric, Label, `Heatwave Type`, `Latitudinal Zone`, Quantity) %>%
  select(Metric, Label, `Heatwave Type`, `Latitudinal Zone`, Quantity)


### ====================================== ###
### ============== PLOTTING ============== ###
### ====================================== ###
### ++++++++++++ FIGURE 1 ++++++++++++++++ ###
## Levels for plotting facets
season_levs <- c('MAM', 'JJA', 'SON', 'DJF')
global_season_levs <- c('Spring', 'Summer', 'Fall', 'Winter')
zone_levs <- c('Tropics', 'Temperate', 'Polar')
type_levs <- c('Terrestrial','Coastal','Marine')

## Change columns to factors
events_avgs[["Heatwave Type"]] <- factor(events_avgs[["Heatwave Type"]],
                                      levels=type_levs)

events_avgs[["Latitudinal Zone"]] <- factor(events_avgs[["Latitudinal Zone"]],
                                         levels=zone_levs)


### ==================================== ###
### ============= FIGURE 2 ============= ###
### ==================================== ###
facet_labs <- c(
  "Peak Extent\n(1000 km²)", "Duration\n(days)", "Peak Intensity\n(σ)",
  "Mean Intensity\n(σ)"
)

names(facet_labs) <- c("Peak Extent","Duration", "Peak Intensity",
                       "Mean Intensity"
)

### Plotting
### Annual plots
pw <- events_avgs %>%
  group_by(Metric, `Latitudinal Zone`) %>%
  reframe({
    out <- pairwise.wilcox.test(Quantity, `Heatwave Type`, p.adjust.method = "BH")
    broom::tidy(out) %>% filter(is.finite(p.value))
  }) %>%
  ungroup() %>%
  mutate(label = cut(p.value, c(-Inf,.001,.01,.05,Inf),
                     labels = c("***","**","*","n.s.")))

# keep only significant pairs (no bracket if n.s.)
pw_sig <- pw %>% filter(label != "n.s.")

# ----- 2) Compute bracket x-positions inside each season (dodge offsets) -----
# numeric x for seasons
lat_pos <- tibble(`Latitudinal Zone` = levels(events_avgs$`Latitudinal Zone`),
                  x0 = seq_along(`Latitudinal Zone`))

# offsets for the 3 types inside a dodged boxplot (tweak if your dodge/width differ)
offset_map <- c(Terrestrial = -0.27, Coastal = 0, Marine = 0.27)

# base y per facet + stagger tiers if multiple brackets
facet_y <- events_avgs %>%
  group_by(Metric, `Latitudinal Zone`) %>%
  summarise(y0 = quantile(Quantity, 0.99, na.rm = TRUE), .groups = "drop")

pw_plot_sig <- pw_sig %>%
  left_join(lat_pos, by = "Latitudinal Zone") %>%
  left_join(facet_y, by = c("Metric","Latitudinal Zone")) %>%
  group_by(Metric, `Latitudinal Zone`) %>%
  arrange(group1, group2, .by_group = TRUE) %>%
  mutate(
    # numeric x inside the dodged group:
    xmin = x0 + unname(offset_map[group1]),
    xmax = x0 + unname(offset_map[group2]),
    # raise brackets (increase 0.12 if still too low)
    tier = row_number(),
    y.position = y0 * (1 + 0.3 * tier)
  ) %>%
  ungroup()

duration_plot_sig <- pw_plot_sig %>%
  filter(Metric == "Duration") %>%
  mutate(
    y.position = case_when(
      tier == 1 ~ 2.2,
      tier == 2 ~ 2.4, 
      tier == 3 ~ 2.6,
      TRUE ~ 95
    )
  )


duration_plot <- ggplot(events_avgs %>%
                          filter(
                            Metric %in% c('Duration')
                          ), aes(x=`Latitudinal Zone`, y=Quantity, color=`Heatwave Type`)) +
  geom_boxplot(aes(fill=`Heatwave Type`)) + 
  scale_fill_manual(values = c("burlywood","darkseagreen3","lightskyblue"),
                    name = "Heatwave Type") +
  scale_color_manual(values = c("darkorange4","darkgreen","darkblue"),
                     name = "Heatwave Type") +
  facet_grid(
    rows = vars(Metric),
    # cols = vars(`Latitudinal Zone`),
    labeller = labeller(Metric = facet_labs),
    switch = "y"
  ) + #coord_trans(y = "log10") +
  stat_pvalue_manual(
    duration_plot_sig %>% filter(Metric == "Duration"),
    xmin = "xmin", xmax = "xmax",
    y.position = "y.position", 
    label = "label",
    tip.length = 0.01, bracket.size = 0.6, size = 4
  ) +
  scale_y_log10() + #, limits = c(3, 100)) +
  labs(x="") + ylab('') + #ylim(3, 100) +
  theme_bw() + theme(strip.background=element_blank()) +
  theme(strip.text=element_text(color="black", size = 16),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 14),
        strip.text.y = element_text(size = 16),
        axis.ticks.x = element_blank(),
        legend.text = element_text(size = 18),
        legend.title = element_text(size = 18),
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        title=element_text(size = 14, face = "bold")) +
  theme(plot.title = element_text(hjust = 0.5, size = 19),
        legend.position = "none") +
  theme(strip.placement = "outside")


extent_plot_sig <- pw_plot_sig %>%
  filter(Metric == "Peak Extent") %>%
  mutate(
    y.position = case_when(
      tier == 1 ~ 4.5,   # 5e+04
      tier == 2 ~ 4.7,   # 6e+04  
      tier == 3 ~ 4.9,   # 7e+04
    )
  )

### ======= EXTENT PLOT ======= ###
extent_plot <- ggplot(events_avgs %>%
                        filter(
                          #!Metric %in% c('CI','Daily Count','Zone Count')
                          Metric %in% c('Peak Extent')
                        ), aes(x=`Latitudinal Zone`, y=Quantity, color=`Heatwave Type`)) +
  geom_boxplot(aes(fill=`Heatwave Type`)) + 
  scale_fill_manual(values = c("burlywood","darkseagreen3","lightskyblue"),
                    name = "Heatwave Type") +
  scale_color_manual(values = c("darkorange4","darkgreen","darkblue"),
                     name = "Heatwave Type") +
  facet_grid(
    rows = vars(Metric),
    scales = "free_y",
    labeller = labeller(Metric = facet_labs),
    switch = "y"
  ) +
  stat_pvalue_manual(
    extent_plot_sig %>% filter(Metric == "Peak Extent"),
    xmin = "xmin", xmax = "xmax",               # numeric positions we computed
    y.position = "y.position",
    label = "label",
    tip.length = 0.01, bracket.size = 0.6, size = 4
  ) + scale_y_log10() +
  labs(x="") + ylab('') +
  theme_bw() + theme(strip.background=element_blank()) +
  theme(strip.text=element_text(color="black", size = 16),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 14),
        strip.text.y = element_text(size = 16),
        strip.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14),
        title=element_text(size = 14, face = "bold"),
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        legend.position = "none") +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(strip.placement = "outside")

int_plot_sig <- pw_plot_sig %>%
  filter(Metric == "Mean Intensity") %>%
  mutate(
    # Use original scale values - NO log10 transformation
    y.position = case_when(
      tier == 1 ~ 3.5,   # First bracket at 70 days
      tier == 2 ~ 3.6,   # Second bracket at 80 days  
      tier == 3 ~ 3.7,   # Third bracket at 90 days
      TRUE ~ 95
    )
  )

### ======= INTENSITY PLOT ======= ###
intensity_plot <- ggplot(events_avgs %>%
                           filter(
                             Metric %in% c('Mean Intensity')
                           ), aes(x=`Latitudinal Zone`, y=Quantity, color=`Heatwave Type`)) +
  geom_boxplot(aes(fill=`Heatwave Type`)) + 
  scale_fill_manual(values = c("burlywood","darkseagreen3","lightskyblue"),
                    name = "Heatwave Type") +
  scale_color_manual(values = c("darkorange4","darkgreen","darkblue"),
                     name = "Heatwave Type") +
  facet_grid(
    rows = vars(Metric),
    # cols = vars(`Latitudinal Zone`),
    labeller = labeller(Metric = facet_labs),
    switch = "y"
  ) +
  stat_pvalue_manual(
    int_plot_sig %>% filter(Metric == "Mean Intensity"),
    xmin = "xmin", xmax = "xmax",               # numeric positions we computed
    y.position = "y.position",
    label = "label",
    tip.length = 0.01, bracket.size = 0.6, size = 4
  ) +
  labs(x="") + ylab('') + # ylim(2, 3.5) +
  theme_bw() + theme(strip.background=element_blank()) +
  theme(strip.text=element_text(color="black", size = 16),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 14),
        strip.text.y = element_text(size = 16),
        strip.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14),
        title=element_text(size = 14, face = "bold"),
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        legend.position = "none") +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(strip.placement = "outside")


peak_plot_sig <- pw_plot_sig %>%
  filter(
    Metric == "Peak Intensity"
  ) %>% mutate(y.position = case_when(
    tier == 1 ~ 9,   # First bracket at 70 days
    tier == 2 ~ 9.5,   # Second bracket at 80 days  
    tier == 3 ~ 10,   # Third bracket at 90 days
    TRUE ~ 95
  )
  )

### ======= PEAK INTENSITY PLOT ======= ###
peak_intensity_plot_2 <- ggplot(events_avgs %>%
                                filter(
                                  Metric %in% c('Peak Intensity')
                                ), aes(x=`Latitudinal Zone`, y=Quantity, color=`Heatwave Type`)) +
  geom_boxplot(aes(fill=`Heatwave Type`)) + 
  scale_fill_manual(values = c("burlywood","darkseagreen3","lightskyblue"),
                    name = "Heatwave Type") +
  scale_color_manual(values = c("darkorange4","darkgreen","darkblue"),
                     name = "Heatwave Type") +
  facet_grid(
    rows = vars(Metric),
    # cols = vars(`Latitudinal Zone`),
    labeller = labeller(Metric = facet_labs),
    switch = "y"
  ) + stat_pvalue_manual(
    peak_plot_sig %>% filter(Metric == "Peak Intensity"),
    xmin = "xmin", xmax = "xmax",               # numeric positions we computed
    y.position = "y.position",
    label = "label",
    tip.length = 0.01, bracket.size = 0.6, size = 4
  ) +
  labs(x="", y="") + #ylim(2, 10) +
  coord_cartesian(ylim = c(2, 10)) +
  theme_bw() + theme(strip.background=element_blank()) +
  theme(strip.text=element_text(color="black", size = 16),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 14),
        axis.text.y = element_text(size = 14),
        strip.text.y = element_text(size = 16),
        strip.text.x = element_blank(),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14),
        title=element_text(size = 16, face = "bold"),
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        legend.position = "bottom") +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(strip.placement = "outside")



annual_boxplots <- ggarrange(
  duration_plot,
  extent_plot,
  intensity_plot,
  peak_intensity_plot_2,
  nrow=4
)

ggsave("/Users/yiannabekris/Documents/record_smashers/figures/annual_boxplots_cc3d_1940_2024_noylim.png", annual_boxplots,
       width=7, height=10, bg="white", units="in")


boxplot_stats <- events_avgs %>%
  filter(
    Metric %in% c('Peak Extent', 'Duration', 'Extent', 'Peak Intensity', 'Mean Intensity')
  ) %>%
  group_by(Metric, `Latitudinal Zone`, `Heatwave Type`) %>%
  summarise(
    min = min(Quantity, na.rm = TRUE),
    Q1 = quantile(Quantity, 0.25, na.rm = TRUE),  # First quartile (25th percentile)
    median = median(Quantity, na.rm = TRUE),     # Median (50th percentile)
    Q3 = quantile(Quantity, 0.75, na.rm = TRUE),  # Third quartile (75th percentile)
    max = max(Quantity, na.rm = TRUE),
    .groups = "drop"
  )


### ==================================== ###
### ============= FIGURE 3 ============= ###
### ==================================== ###
## First create ENSO dataframe
events_enso <- left_join(
  event_char_filled_copy, enso_idxs,
  by = c(
    "Month", "Year", "Season"
  )
)

events_enso <- events_enso %>%
  filter(
    Year > 1939
  )



enso_freq <- events_enso %>%
  filter(Phase != "Neutral") %>%
  group_by(Year, Month, Phase, `Heatwave Type`, `Latitudinal Zone`) %>%
  summarize(`ENSO Frequency` = n()) %>%
  ungroup()



events_enso <- left_join(events_enso, enso_freq,
                         by = c("Year", "Month", "Phase",
                                "Heatwave Type", "Latitudinal Zone"))


### +++++++++++ ENSO Boxplots +++++++++++ ###
event_avgs_phases <- events_enso %>%
  group_by(Label, `Heatwave Type`, `Latitudinal Zone`, Phase) %>%
  summarise(`Peak Extent` = max(Extent, na.rm=TRUE),
            `Mean Intensity` = mean(Intensity, na.rm=TRUE),
            `Peak Intensity` = max(`Peak Intensity`, na.rm=TRUE),
            `Peak Latitude` = median(`Max Latitude`),
            `Peak Longitude` = median(`Max Longitude`),
            `Duration` = mean(Duration, na.rm=TRUE)) %>%
  ungroup()

## NO NEUTRAL
# Filter out 'Neutral' phase
events_no_neut <- event_avgs_phases %>%
  filter(Phase != "Neutral")


# Annual frequency by year/zone/type/phase
enso_freq_norm1 <- enso_freq %>%
  group_by(Year, `Latitudinal Zone`, `Heatwave Type`, Phase) %>%
  summarise(`Annual Frequency` = sum(`ENSO Frequency`, na.rm = TRUE), .groups = "drop") %>%
  filter(Phase != "Neutral")

# Fraction of each year that is in each ENSO phase
phase_months <- nino_oni_phase %>%
  group_by(Phase, Year) %>%
  summarise(`Phase Fraction` = n() / 12, .groups = "drop") %>%
  filter(Phase != "Neutral")

# Normalize
enso_freq_norm <- enso_freq_norm1 %>%
  left_join(phase_months, by = c("Year", "Phase")) %>%
  mutate(
    `Annual Frequency` = `Annual Frequency` / `Phase Fraction`
  )

# 
# events_no_neut <- enso_freq %>%
#   left_join(events_no_neut, by=c("Year", "Heatwave Type", "Phase", "Latitudinal Zone"))

## Aggregate heatwaves for max, min, and mean characteristics
enso_avgs <- events_no_neut %>% pivot_longer(
  cols = c(#'Annual Frequency',
           'Peak Extent',
           'Mean Intensity',
           'Peak Intensity',
           'Duration'),
  names_to = "Metric",
  values_to = "Quantity"
)


# Perform Wilcox test for each group
mw_test <- enso_avgs %>%
  group_by(Metric, `Latitudinal Zone`, `Heatwave Type`) %>%
  summarise(
    pval = tryCatch({
      wilcox.test(Quantity ~ Phase, data = cur_data(), exact = FALSE)[["p.value"]]
    }, error = function(e) NA), # Handle errors gracefully
    .groups = 'drop'
  )

mw_test <- mw_test %>%
  na.omit() %>%
  mutate(
    sig = case_when(
      pval <= 0.001 ~ "***",
      pval <= 0.01  ~ "**",
      pval <= 0.05  ~ "*",
      TRUE          ~ ""
    )
  )


mw_test[["Phase"]] <- 'Positive'

# Perform Wilcox test for each group
mw_test_freq <- enso_freq_norm %>%
  group_by(`Latitudinal Zone`, `Heatwave Type`) %>%
  summarise(
    pval = tryCatch({
      wilcox.test(`Annual Frequency` ~ Phase, data = cur_data(), exact = FALSE)[["p.value"]]
    }, error = function(e) NA), # Handle errors gracefully
    .groups = 'drop'
  )


mw_test_freq <- mw_test_freq %>%
  na.omit() %>%
  mutate(
    sig = case_when(
      pval <= 0.001 ~ "***",
      pval <= 0.01  ~ "**",
      pval <= 0.05  ~ "*",
      TRUE          ~ ""
    )
  )

mw_test_freq[["Phase"]] <- 'Positive'

# Define custom levels and labels for Heatwave Type
type_levs <- c("Terrestrial", "Coastal","Marine")
heatwave_type_labs <- c("Terrestrial", "Coastal", "Marine")
names(heatwave_type_labs) <- type_levs

# Define custom levels for Phase
phase_levs <- c('Positive', 'Negative')

# Apply factor levels to the data
enso_avgs[["Phase"]] <- factor(enso_avgs[["Phase"]], levels = phase_levs)
enso_avgs[["Latitudinal Zone"]] <- factor(enso_avgs[["Latitudinal Zone"]], levels = zone_levs)
enso_avgs[["Heatwave Type"]] <- factor(enso_avgs[["Heatwave Type"]], levels = type_levs)
mw_test[["Heatwave Type"]] <- factor(mw_test[["Heatwave Type"]], levels = type_levs)
enso_freq_norm[["Phase"]] <- factor(enso_freq_norm[["Phase"]], levels = phase_levs)
enso_freq_norm[["Latitudinal Zone"]] <- factor(enso_freq_norm[["Latitudinal Zone"]], levels = zone_levs)
enso_freq_norm[["Heatwave Type"]] <- factor(enso_freq_norm[["Heatwave Type"]], levels = type_levs)
mw_test_freq[["Heatwave Type"]] <- factor(mw_test_freq[["Heatwave Type"]], levels = type_levs)

# Define custom labels for Metric
facet_labs <- c("Duration\n(days)", "Annual Frequency\n(Daily Events)",
                "Peak Extent\n(1000 km²)", "Peak Intensity\n(σ)", "Intensity\n(σ)")

names(facet_labs) <- c("Duration", "Annual Frequency", "Peak Extent", "Peak Intensity", "Mean Intensity")


### VERTICAL VERSION
## FREQUENCY PLOT
freq_enso_test <- ggplot(enso_freq_norm, aes(x=`Latitudinal Zone`, y=`Annual Frequency`, color=Phase)) +
  geom_boxplot(aes(fill=Phase)) + 
  scale_color_manual(values = c("firebrick4", "blue3"),
                     name = "Phase") +
  scale_fill_manual(values = c("lightsalmon", "steelblue2"),
                    name = "Phase") +
  facet_grid2(cols=vars(`Heatwave Type`),
  ) +
  labs(x="") + ylab('Annual Frequency\n(Daily Events)') +
  scale_y_log10() +
  coord_cartesian(ylim = c(30, 2500)) +
  geom_text(
    data = mw_test_freq,
    aes(x = `Latitudinal Zone`, y = Inf, label = sig),
    hjust = 0.5, vjust = 1.2, size = 8, alpha=0.8, fontface='bold', color="black"
  ) +
  theme_bw() +
  theme(strip.text=element_text(color="black", size = 12),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 12),
        legend.text = element_text(size = 12),
        strip.text.y = element_text(size=12),
        strip.text.x = element_text(size=12, face="bold"),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(face = "plain", size = 12),
        title=element_text(size = 12, face = "bold"),
        legend.title = element_text(size = 12),
        legend.position = "none",
        strip.placement = "outside",
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        strip.background=element_blank())


duration_enso <- ggplot(enso_avgs %>%
                          filter(
                            Metric %in% c('Duration'),
                          ), aes(x=`Latitudinal Zone`, y=`Quantity`, color=Phase)) +
  geom_boxplot(aes(fill=Phase)) + 
  scale_color_manual(values = c("firebrick4", "blue3"),
                     name = "Phase") +
  scale_fill_manual(values = c("lightsalmon", "steelblue2"),
                    name = "Phase") +
  facet_grid2(cols=vars(`Heatwave Type`),
              rows=vars(Metric),
              switch = "y",
              # # scales='free',
              # independent = "y",
              labeller = labeller(Metric = facet_labs,
                                  `Heatwave Type` = heatwave_type_labs)) +
  labs(x="") + ylab('') + #ylim(0, 1) +
  scale_y_log10() +
  coord_cartesian(ylim = c(3, 100)) +
  geom_text(
    data = mw_test %>% filter(
      Metric %in% c('Duration'),
    ),
    aes(x = `Latitudinal Zone`, y = Inf, label = sig),
    hjust = 0.5, vjust = 1.2, size = 8, alpha=0.8, color="black"
  ) +
  theme_bw() +
  theme(strip.text=element_text(color="black", size = 12),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 12),
        legend.text = element_text(size = 12),
        strip.text.y = element_text(size=12),
        strip.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.placement = "outside",
        title=element_text(size = 12, face = "bold"),
        legend.title = element_text(size = 12),
        legend.position = "none",
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        strip.background=element_blank())

extent_enso <- ggplot(enso_avgs %>%
                        filter(
                          Metric %in% c('Peak Extent'),
                        ), aes(x=`Latitudinal Zone`, y=`Quantity`, color=Phase)) +
  geom_boxplot(aes(fill=Phase)) + 
  scale_color_manual(values = c("firebrick4", "blue3"),
                     name = "Phase") +
  scale_fill_manual(values = c("lightsalmon", "steelblue2"),
                    name = "Phase") +
  facet_grid2(cols=vars(`Heatwave Type`),
              rows=vars(Metric),
              switch = "y",
              labeller = labeller(Metric = facet_labs,
                                  `Heatwave Type` = heatwave_type_labs)
              ) +
  labs(x="") + ylab("") + #ylim(0, 1) +
  scale_y_log10() +
  geom_text(
    data = mw_test %>% filter(
      Metric %in% c('Peak Extent'),
    ),
    aes(x = `Latitudinal Zone`, y = Inf, label = sig),
    hjust = 0.5, vjust = 1.2, size = 8, alpha=0.8, fontface='bold', color="black"
  ) +
  theme_bw() +
  theme(strip.text=element_text(color="black", size = 12),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 12),
        legend.text = element_text(size = 12),
        strip.text.y = element_text(size=12),
        strip.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.placement = "outside",
        title=element_text(size = 12, face = "bold"),
        legend.title = element_text(size = 12),
        legend.position = "none",
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        strip.background=element_blank())

intensity_enso <- ggplot(enso_avgs %>%
                           filter(
                             Metric %in% c('Mean Intensity'),
                           ), aes(x=`Latitudinal Zone`, y=`Quantity`, color=Phase)) +
  geom_boxplot(aes(fill=Phase)) + 
  scale_color_manual(values = c("firebrick4", "blue3"),
                     name = "Phase") +
  scale_fill_manual(values = c("lightsalmon", "steelblue2"),
                    name = "Phase") +
  facet_grid2(cols=vars(`Heatwave Type`),
              rows=vars(Metric),
              switch = "y",
              labeller = labeller(Metric = facet_labs,
                                  `Heatwave Type` = heatwave_type_labs)) +
  labs(x="") + ylab('') +
  coord_cartesian(ylim = c(2, 3.5)) +
  geom_text(
    data = mw_test %>% filter(
      Metric %in% c('Mean Intensity'),
    ),
    aes(x = `Latitudinal Zone`, y = Inf, label = sig),
    hjust = 0.5, vjust = 1.2, size = 8, alpha=0.8, fontface='bold', color="black"
  ) +
  theme_bw() +
  theme(strip.text=element_text(color="black", size = 12),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 12),
        legend.text = element_text(size = 12),
        strip.text.y = element_text(size=12),
        strip.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        strip.placement = "outside",
        title=element_text(size = 12, face = "bold"),
        legend.title = element_text(size = 12),
        legend.position = "none",
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        strip.background=element_blank())

## PEAK INTENSITY PLOT
peak_intensity_enso <- ggplot(enso_avgs %>%
                                filter(
                                  Metric %in% c('Peak Intensity'),
                                ), aes(x=`Latitudinal Zone`, y=`Quantity`, color=Phase)) +
  geom_boxplot(aes(fill=Phase)) + 
  scale_color_manual(
    values = c("Positive" = "firebrick4", "Negative" = "blue3"),
    name = "Phase",
    labels = c("Positive" = "El Niño", "Negative" = "La Niña")
  ) +
  scale_fill_manual(
    values = c("Positive" = "lightsalmon", "Negative" = "steelblue1"),
    name = "Phase",
    labels = c("Positive" = "El Niño", "Negative" = "La Niña")
  ) +
  facet_grid2(cols=vars(`Heatwave Type`),
              rows=vars(Metric),
              switch = "y",
              labeller = labeller(Metric = facet_labs,
                                  `Heatwave Type` = heatwave_type_labs)) +
  labs(x="") + ylab('') + #ylim(3, 12) +
  coord_cartesian(ylim = c(3, 12)) +
  geom_text(
    data = mw_test %>% filter(
      Metric %in% c('Peak Intensity'),
    ),
    aes(x = `Latitudinal Zone`, y = Inf, label = sig),
    hjust = 0.5, vjust = 1.2, size = 8, alpha=0.8, fontface='bold', color="black"
  ) +
  theme_bw() +
  theme(strip.text=element_text(color="black", size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 12),
        axis.text.y = element_text(size = 12),
        legend.text = element_text(size = 12),
        strip.text.y = element_text(size=12),
        strip.text.x = element_blank(),
        strip.placement = "outside",
        title=element_text(size = 12, face = "bold"),
        legend.title = element_text(size = 12),
        legend.position = "bottom",
        plot.margin = margin(t = 0,  # Top margin
                             r = 0,  # Right margin
                             b = 0,  # Bottom margin
                             l = 0,  # Left margin
                             unit = "cm"),
        strip.background=element_blank())

enso_plots <- ggarrange(
  freq_enso_test,
  duration_enso,
  extent_enso,
  intensity_enso,
  peak_intensity_enso,
  nrow=5
)

ggsave("/Users/yiannabekris/Documents/record_smashers/figures/enso_plots_era5_1940_2024_5panel_noylim.png",
       enso_plots,
       h=10, w=9,
       units='in',
       bg="white")

enso_plots_2 <- ggarrange(
  freq_enso_test,
  peak_intensity_enso,
  nrow=2
)

ggsave("/Users/yiannabekris/Documents/record_smashers/figures/enso_plots_era5_1940_2024_2rows_corrected_noylim.png",
       enso_plots_2,
       h=6, w=10,
       units='in',
       bg = "white")

enso_boxplot_stats <- enso_avgs %>%
  group_by(`Latitudinal Zone`, Phase, `Heatwave Type`, Metric) %>%
  summarise(
    n = n(),
    min = min(Quantity, na.rm = TRUE),
    Q1 = quantile(Quantity, 0.25, na.rm = TRUE),
    median = median(Quantity, na.rm = TRUE),
    Q3 = quantile(Quantity, 0.75, na.rm = TRUE),
    max = max(Quantity, na.rm = TRUE),
    IQR = Q3 - Q1,
    lower_whisker = max(min, Q1 - 1.5 * IQR),
    upper_whisker = min(max, Q3 + 1.5 * IQR),
    outliers = sum(Quantity < (Q1 - 1.5 * IQR) | Quantity > (Q3 + 1.5 * IQR))
  ) %>%
  ungroup()

enso_boxplot_stats_freq <- enso_freq_norm %>%
  group_by(`Latitudinal Zone`, Phase, `Heatwave Type`) %>%
  summarise(
    n = n(),  # number of years
    min = min(`Annual Frequency`, na.rm = TRUE),
    Q1 = quantile(`Annual Frequency`, 0.25, na.rm = TRUE),
    median = median(`Annual Frequency`, na.rm = TRUE),
    Q3 = quantile(`Annual Frequency`, 0.75, na.rm = TRUE),
    max = max(`Annual Frequency`, na.rm = TRUE),
    IQR = Q3 - Q1,
    lower_whisker = max(min, Q1 - 1.5 * IQR),
    upper_whisker = min(max, Q3 + 1.5 * IQR),
    outliers = sum(
      `Annual Frequency` < (Q1 - 1.5 * IQR) |
        `Annual Frequency` > (Q3 + 1.5 * IQR)
    ),
    .groups = "drop"
  )


### ==================================== ###
### ==================================== ###
###        COASTAL DISTANCE PLOT         ###
### ==================================== ###
### ==================================== ###

sf::sf_use_s2(TRUE)

coast_plot_df <- event_char_filled

# Convert the copy to an sf object
points_sf <- st_as_sf(coast_plot_df, coords = c("Peak Longitude", "Peak Latitude"), crs = 4326)

# Set the CRS (WGS84 in this case)
projected_crs <- st_crs(4326)

# Transform the geometries to match the CRS
points_projected <- st_transform(points_sf, crs = projected_crs)

# Clean the land data first
land_data_clean <- st_make_valid(land_data)  # Fix invalid geometries
land_data_clean <- land_data_clean[!st_is_empty(land_data_clean), ]  # Remove empty ones
land_projected <- st_transform(land_data_clean, crs = projected_crs)
ocean_projected <- st_transform(ocean_data, crs = projected_crs)

# Determine which points fall on land
points_on_land <- st_intersects(points_projected, land_projected)

# Initialize Heatwave Type column
coast_plot_df$`Heatwave Type` <- NA

# Assign 'Terrestrial' for land points
coast_plot_df$`Heatwave Type`[lengths(points_on_land) > 0] <- "Terrestrial"

coast_plot_df$`Heatwave Type`[is.na(coast_plot_df$`Heatwave Type`)] <- "Marine"


coastline_sf <- st_boundary(land_projected)

# If you have an actual coastline line/polygon:
coastline_projected <- st_transform(coastline_sf, crs = projected_crs)

# Calculate distance from each point to the coast (returns distance in meters)
dist_to_coast <- st_distance(points_projected, coastline_projected)

# Extract the minimum distance (in case coastline is multipart or has multiple features)
coast_plot_df$`Distance from Coast` <- apply(dist_to_coast, 1, min) / 1000  # Convert to km


## Flip marine distance from coast so that it can be opposite 
## terrestrial distance on the plot
coast_plot_df <- coast_plot_df %>%
  mutate(
    Flipped_Distance = ifelse(`Heatwave Type` == "Marine",
                              -`Distance from Coast`,
                              `Distance from Coast`)
  )

coast_plot_df$`Heatwave Type` <- factor(
  coast_plot_df$`Heatwave Type`,
  levels = c("Marine", "Terrestrial")
)


# 1. Create signed distance variable
coast_plot_df <- coast_plot_df %>%
  mutate(Signed_Distance = ifelse(`Heatwave Type` == "Marine",
                                  -`Distance from Coast`,
                                  `Distance from Coast`))

# 2. Plot with shared axis
coast_plot <- ggplot(coast_plot_df,
                     aes(x = Signed_Distance, y = `Peak Intensity`)) +
  geom_point(aes(fill = `Heatwave Type`, color = `Heatwave Type`),
             shape = 21, stroke = 0.3, alpha = 0.6, size = 1) +
  geom_smooth(data = subset(coast_plot_df, `Heatwave Type` == "Marine"),
              method = "loess", se = FALSE, color = "darkblue") +
  geom_smooth(data = subset(coast_plot_df, `Heatwave Type` == "Terrestrial"),
              method = "loess", se = FALSE, color = "darkred") +
  geom_vline(xintercept = c(-150, 150), 
             linetype = "dashed", 
             color = "grey3", 
             linewidth = 0.5) + 
  scale_fill_manual(values = c(
    "Terrestrial" = "burlywood",
    "Marine" = "cornflowerblue"
  )) +
  scale_color_manual(values = c(
    "Terrestrial" = "burlywood",
    "Marine" = "cornflowerblue"
  )) +
  scale_x_continuous(
    labels = abs,
    name = "Distance from Coast (km)"
  ) + #ylim (2, 15) +
  coord_cartesian(ylim = c(2, 15)) +
  labs(
    y = "Peak Intensity (σ)",
    title = "Peak Ηeatwave Intensity and Distance from Coast"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    legend.position = "none",
    # ax.ticks.x = el
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title.x = element_text(margin = margin(t = 10))
  )

# ggsave("/Users/yiannabekris/Documents/record_smashers/figures/distfromcoast_fig2_era5_1940_2024_noylim.png",
#        coast_plot, width=8, height=4, units="in")

# ggsave("/Users/yiannabekris/Documents/record_smashers/figures/distfromcoast_fig2_merra2_1980_2024.png",
#        coast_plot, width=8, height=4, units="in")
