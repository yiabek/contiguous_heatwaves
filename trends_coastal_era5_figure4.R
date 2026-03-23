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


##### ************ NON-DETRENDED DATA ************ ###
### USE THIS WHEN CALCULATING TRENDS
## Input filename
t2m_fn <- "~/Documents/record_smashers/csv/Tmax_ERA5_nodt_anom15_char_2sig_19401201_20241130_cc3d_papercorrection2.csv"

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


### =============================================================== ###
###                        READ IN FILES                            ###
### =============================================================== ###

## Load CSVs with data
t2m_df <- read_csv(t2m_fn)

## Delineate column names and add them to each dataframe
column_names <- c('Date','Label','Extent','Land Extent',
                  'Event Land Fraction','CI',
                  'Intensity', 'Peak Intensity',
                  'Centroid Latitude','Centroid Longitude',
                  'Peak Latitude','Peak Longitude', 'Duration')

colnames(t2m_df) <- column_names

## Remove the "background blob" which will have an intensity < 2
event_char <- t2m_df %>%
  filter(Label != 0)

# event_char <- event_char %>% distinct()

## Convert extent from sq km to 1000 sq km
event_char[["Extent"]] <- event_char[["Extent"]] / 1000
event_char[["Land Extent"]] <- event_char[["Land Extent"]] / 1000


# Convert the Date column to POSIXct format
event_char <- event_char %>%
  mutate(Date = as.POSIXct(Date, format = "%m/%d/%Y"))

### Create month, year, and day columns
event_char <- event_char %>%
  dplyr:: mutate(Year = lubridate::year(Date),
                 Month = lubridate::month(Date))

## Convert December to the following year, so it is clustered with
## the following January and February
event_char <- event_char %>% mutate(
  Year = ifelse(
    Month == 12, Year + 1, Year
  )
)

## Remove January and February 1940 because there is no December 1939
## Remove December 2024
event_char <- event_char %>%
  filter(
      !Year %in% c(1939, 2025)
  )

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

### Add a "Season" column
event_char_filled <- event_char_filled %>%
  mutate(Season = case_when(
    Month %in% c(6, 7, 8)  ~ "JJA" ,
    Month %in% c(9, 10, 11)  ~ "SON"  ,
    Month %in% c(12, 1, 2)  ~ "DJF"  ,
    Month %in% c(3, 4, 5) ~ "MAM"
  )
)

### ==================================================================== ###
### ============ ADDING HEATWAVE GROUPS AND CHARACTERISTICS ============ ###
### ==================================================================== ###
## ++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++ ##

## Delineate heatwave types based on centroid location
## Create two new columns "Max Latitude" and "Max Longitude"
## Find row with max Peak Intensity 
event_char_filled <- event_char_filled %>%
  group_by(Year, Label) %>% na.omit() %>%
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

# Classify points as 'Land' if over land
event_char_filled[["Heatwave Type"]][is.na(event_char_filled[["Heatwave Type"]]) & lengths(points_on_land) > 0] <- "Terrestrial"

# Now check which points are over ocean
points_on_ocean <- st_intersects(points_projected, ocean_projected)

# Classify points as 'Marine' if over ocean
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
  group_by(Label, Year) %>%
  mutate(Duration = n())

## Ensure duration is only stored in one row for multiday events
duration_df <- duration_df %>%
  # na.omit() %>%
  group_by(Label, Year) %>%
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


event_char_filled <- event_df %>% distinct()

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
      Year <= 1989 ~ "1940-1989",
      Year >= 1990 ~ "1990-2024"
    )
  )

### ====================================== ###
### ============== PLOTTING ============== ###
### ====================================== ###
### ++++++++++++ FIGURE 1 ++++++++++++++++ ###
## Levels for plotting facets
season_levs <- c('MAM', 'JJA', 'SON', 'DJF')
global_season_levs <- c('Spring', 'Summer', 'Fall', 'Winter')
zone_levs <- c('Tropics', 'Temperate', 'Polar')
type_levs <- c('Terrestrial','Coastal','Marine')


#### ==== FIGURE 2 ==== ####
facet_labs <- c(
  "Peak Extent\n(1000 km²)", "Duration\n(days)", "Peak Intensity\n(σ)",
  "Mean Intensity\n(σ)"
)

names(facet_labs) <- c("Peak Extent","Duration", "Peak Intensity",
                       "Mean Intensity"
)


### ==================================== ###
### ============= FIGURE 4 ============= ###
### ==================================== ###
### +++++++++++++++++++++++++ ######################################
### ========================= ######################################
### NOT SPLIT BY LATITUDE!!!! ######################################
### Not split by latitudinal zone ##################################
### ========================= ######################################
### +++++++++++++++++++++++++ ######################################
trend_group <- event_char_filled

# Summarize annual count by heatwave type only
event_annual_type_count <- event_char_filled %>%
  group_by(Year, `Heatwave Type`, Period) %>%
  summarise(`Annual Count` = n(), .groups = "drop")


concurrence_by_year <- event_char_filled %>%
  group_by(Date, Year, `Heatwave Type`) %>%
  summarise(
    n_events = n_distinct(Label)
  ) %>%
  mutate(concurrent_day = n_events >= 2) %>%
  group_by(Year, `Heatwave Type`) %>%
  summarise(
    Concurrence_days = sum(concurrent_day)
  )


# Join normalized frequency to main trend group
trend_groups <- trend_group %>%
  left_join(event_annual_type_count, by = c("Year", "Heatwave Type", "Period"))

trend_groups <- left_join(trend_groups, concurrence_by_year, by = c("Year", "Heatwave Type"))


# Aggregate trend group statistics (no Latitudinal Zone)
trend_groups <- trend_groups %>%
  group_by(`Heatwave Type`, Year, Period) %>%
  summarise(
    `Peak Intensity` = max(`Peak Intensity`, na.rm = TRUE),
    `Peak Extent` = max(Extent, na.rm = TRUE),
    `Frequency` = max(`Annual Count`, na.rm = TRUE),
    `Concurrence` = mean(`Concurrence_days`, na.rm = TRUE),
    `Mean Duration` = mean(Duration, na.rm = TRUE),
    .groups = "drop"
  )



# Pivot to long format
trend_pivot <- trend_groups %>% pivot_longer(
  cols = c('Peak Intensity', 'Peak Extent', 'Frequency', 'Concurrence', 'Mean Duration'),
  names_to = "Metric",
  values_to = "Quantity"
)

# Run linear models per Period x Metric x Heatwave Type
trend_mods_period <- trend_pivot %>%
  group_by(Period, Metric, `Heatwave Type`) %>%
  na.omit() %>%
  group_modify(~ tidy(lm(Quantity ~ Year, data = .))) %>%
  ungroup() %>%
  filter(term == "Year") %>%
  mutate_if(is.numeric, ~ round(., 6))

trend_mods_wide <- trend_mods_period %>%
  pivot_wider(
    names_from = Period,
    values_from = c(estimate, std.error, statistic, p.value),
    names_sep = "_"
  )


library(DT)
datatable(trend_mods_wide, options = list(pageLength = 10, scrollX = TRUE))


# Function to get significance stars from p-value
get_sig_stars <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )
}


formatted_table <- trend_mods_period %>%
  mutate(
    # Convert all estimates to per decade
    estimate_decade = estimate * 10,
    
    # Convert Peak Extent from 1000 km² to 1,000,000 km²
    estimate_decade = if_else(
      Metric == "Peak Extent",
      estimate_decade / 1000,   # convert
      estimate_decade           # leave unchanged
    ),
    
    # Add stars
    Significance = get_sig_stars(p.value),
    
    # Format value with significance
    EstimateFormatted = paste0(round(estimate_decade, 1), Significance)
  ) %>%
  select(Period, Metric, `Heatwave Type`, EstimateFormatted) %>%
  pivot_wider(
    names_from = Period,
    values_from = EstimateFormatted
  ) %>%
  arrange(Metric, `Heatwave Type`)


write.csv(formatted_table, "/Users/yiannabekris/Documents/record_smashers/csv/trends_table_new_conc_cc3d_update.csv")



event_stats_table <- formatted_table %>%
  mutate(
    Metric = factor(Metric, levels = c(
      "Frequency", 
      "Concurrence", 
      "Mean Duration", 
      "Peak Extent", 
      "Peak Intensity"
    )),
    `Heatwave Type` = factor(`Heatwave Type`, levels = c(
      "Terrestrial", 
      "Coastal", 
      "Marine"
    )),
  )

write.csv(
  event_stats_table,
  "/Users/yiannabekris/Documents/record_smashers/csv/trends_table_new_conc_cc3d_update.csv",
  row.names = FALSE
)


## Make sure Heatwave Type is a factor
trend_pivot$`Heatwave Type` <- factor(trend_pivot$`Heatwave Type`, levels=type_levs)
trend_mods_period$`Heatwave Type` <- factor(trend_mods_period$`Heatwave Type`, levels=type_levs)

### NEW FIGURE
# Define your custom color palette
heatwave_colors <- c(
  "Terrestrial" = "darkorange3",
  "Coastal" = "#339967",
  "Marine" = "#0066CC"
)

trend_pivot$`Heatwave Type` <- factor(
  trend_pivot$`Heatwave Type`,
  levels = c("Terrestrial", "Coastal", "Marine")
)
  
freq_split <- ggplot(trend_pivot %>% filter(Metric == "Frequency"), aes(x = Year)) +
  # Terrestrial (primary axis)
  geom_line(
    data = subset(trend_pivot, Metric == "Frequency" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Frequency" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dotdash", size = 1.3, alpha = 0.8
  ) +
  
  # Coastal (primary axis)
  geom_line(
    data = subset(trend_pivot, Metric == "Frequency" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Frequency" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "twodash", size = 1.3, alpha = 0.8
  ) +
  
  # Marine (scaled down for secondary axis)
  geom_line(
    data = subset(trend_pivot, Metric == "Frequency" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 2, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Frequency" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 2, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Axes (primary = terrestrial/coastal; secondary = marine)
  scale_y_continuous(
    name = "Frequency\n(Daily Events)",
    sec.axis = sec_axis(~ . * 2, name = expression(atop(Marine[a] * "Frequency","(Daily Events)")))
  ) +
  
  # Colors
  scale_color_manual(values = heatwave_colors) +
  
  # Theme
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_blank(),
    panel.spacing = unit(2, "lines"),
    legend.position = "none",
    axis.text.y.right = element_text(color = "#0066CC"),  # Blue marine axis ticks
    axis.title.y.right = element_text(color = "#0066CC"),
    axis.ticks.y.right = element_line(color = "#0066CC"),
    axis.title.y.left = element_text(color = "black")
  ) + xlab('') +
  annotate("text", x = 1953.2, y = 1500, label = "r=-33.9**; 162.3***", size = 6, fontface = "bold", color = "darkorange3") +
  annotate("text", x = 1951.5, y = 1350, label = "r=11.8; 160.2***", size = 6, fontface = "bold", color = "#339966") +
  annotate("text", x = 1953.9, y = 1200, label = "r=140.4***; 500.1***", size = 6, fontface = "bold", color = "#0066CC")


conc_split <- ggplot(trend_pivot %>% filter(Metric == "Concurrence"), aes(x = Year)) +
  # Marine line and smooth
  geom_line(
    data = subset(trend_pivot, Metric == "Concurrence" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Concurrence" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  # Terrestrial line and smooth (scaled)
  geom_line(
    data = subset(trend_pivot, Metric == "Concurrence" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Concurrence" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dotdash", size = 1.3, alpha = 0.8
  ) +
  # Coastal line and smooth (scaled)
  geom_line(
    data = subset(trend_pivot, Metric == "Concurrence" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Concurrence" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "twodash", size = 1.3, alpha = 0.8
  ) +
  # Dual y-axis
  scale_y_continuous(
    name = "Concurrence\n(Days)",
  ) +
  # Custom colors
  scale_color_manual(values = heatwave_colors) +
  # Theme
  theme_bw(base_size = 14) +
  ylab('') + xlab('') +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_blank(),
    panel.spacing = unit(2, "lines"),
    legend.position = "none"
  ) + xlab('') +
  annotate("text", x = 1950, y = 400, label = "r=-12**; 48***", size = 6, fontface = "bold", color = "darkorange3") +
  annotate("text", x = 1949.3, y = 360, label = "r=5*; 48.6***", size = 6, fontface = "bold", color = "#339966") +
  annotate("text", x = 1952.25, y = 320, label = "r=38.2***; 43.2***", size = 6, fontface = "bold", color = "#0066CC")

duration_split <- ggplot(trend_pivot %>% filter(Metric == "Mean Duration"), aes(x = Year)) +
  # Marine line and smooth
  geom_line(
    data = subset(trend_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  # Terrestrial line and smooth (scaled)
  geom_line(
    data = subset(trend_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dotdash", size = 1.3, alpha = 0.8
  ) +
  # Coastal line and smooth (scaled)
  geom_line(
    data = subset(trend_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "twodash", size = 1.3, alpha = 0.8
  ) +
  # Dual y-axis
  scale_y_continuous(
    name = "Mean Duration\n(Days)"
  ) +
  # Custom colors
  scale_color_manual(values = heatwave_colors) +
  # Theme
  theme_bw(base_size = 14) +
  ylab('') + xlab('') +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_blank(),
    panel.spacing = unit(2, "lines"),
    legend.position = "none"
  ) +  
  annotate("text", x = 1952.2, y = 12, label = "r=-0.4***; 0.3**", size = 6, fontface = "bold", color = "darkorange3") +
  annotate("text", x = 1951, y = 11.2, label = "r=-0.1; 0.4***", size = 6, fontface = "bold", color = "#339966") +
  annotate("text", x = 1950.5, y = 10.4, label = "r=0.1; 0.5***", size = 6, fontface = "bold", color = "#0066CC")


library(scales)

extent_split <- ggplot(trend_pivot %>% filter(Metric == "Peak Extent"), aes(x = Year)) +
  # Marine line and smooth (scaled down)
  geom_line(
    data = subset(trend_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 6, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 6, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Terrestrial (not scaled)
  geom_line(
    data = subset(trend_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dotdash", size = 1.3, alpha = 0.8
  ) +
  
  # Coastal (not scaled)
  geom_line(
    data = subset(trend_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "twodash", size = 1.3, alpha = 0.8
  ) +
  
  # Dual y-axis
  scale_y_continuous(
    name = "Peak Extent\n(1,000,000 km²)",
    labels = label_number(scale = 1e-3),
    sec.axis = sec_axis(~ . * 6,
                        labels = label_number(scale = 1e-3),
                        name = expression(atop(Marine[a] * " Peak Extent",
                                               "(1,000,000 km"^2*")")))
  ) +
  
  # Colors
  scale_color_manual(values = heatwave_colors) + xlab('') +
  
  # Theme
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_blank(),
    axis.text.y.right = element_text(color = "#0066CC"),  # Blue marine axis ticks
    axis.title.y.right = element_text(color = "#0066CC"),
    axis.ticks.y.right = element_line(color = "#0066CC"),
    axis.text.y.left = element_text(color = "black"),
    panel.spacing = unit(2, "lines"),
    legend.position = "none"
  ) +
  
  # Annotations
  annotate("text", x = 1948.5, y = 90000/6, label = "r=0.3**; 0.7", size = 6, fontface = "bold", color = "darkorange3") +
  annotate("text", x = 1948.5, y = 80000/6, label = "r=0.2*; 0.5*", size = 6, fontface = "bold", color = "#339966") +
  annotate("text", x = 1949, y = 70000/6, label = "r=1***; 6.9**", size = 6, fontface = "bold", color = "#0066CC")
  # annotate("text", x = 1951, y = 90000/6, label = "r=0.27**; 0.77*", size = 6, fontface = "bold", color = "darkorange3") +
  # annotate("text", x = 1949.5, y = 80000/6, label = "r=0.29*; 0.4*", size = 6, fontface = "bold", color = "#339966") +
  # annotate("text", x = 1951.2, y = 70000/6, label = "r=1.02***; 6.9**", size = 6, fontface = "bold", color = "#0066CC")

peak_intensity_split <- ggplot(trend_pivot %>% filter(Metric == "Peak Intensity"), aes(x = Year)) +
  # Marine line and smooth
  geom_line(
    data = subset(trend_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  # Terrestrial line and smooth (scaled)
  geom_line(
    data = subset(trend_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dotdash", size = 1.3, alpha = 0.8
  ) +
  # Coastal line and smooth (scaled)
  geom_line(
    data = subset(trend_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "twodash", size = 1.3, alpha = 0.8
  ) +
  # Dual y-axis
  scale_y_continuous(
    name = "Peak Intensity\n(σ)",
  ) +
  
  scale_color_manual(
    name   = "Heatwave Type",
    breaks = c("Terrestrial", "Coastal", "Marine"),  # legend order
    values = heatwave_colors,                        # mapping to colors
    labels = c(
      "Terrestrial",
      "Coastal",
      expression(Marine[a])
    )
  ) +
  labs(color = "Heatwave Type") +
  # Theme
  theme_bw(base_size = 14) +
  ylab('') + xlab('') +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_text(size = 21, angle = 45, hjust = 1),
    panel.spacing = unit(2, "lines"),
    legend.position = "bottom",
    legend.text = element_text(size = 19)
  )  +   # Add 1950–1989 annotations
  guides(color = guide_legend(override.aes = list(size = 20))) +
  annotate("text", x = 1959, y = 18, label = "r=0.2; 0.2", size = 6, fontface = "bold", color = "darkorange3") +
  annotate("text", x = 1959, y = 16.8, label = "r=0.1; 0.1", size = 6, fontface = "bold", color = "#339966") +
  annotate("text", x = 1960, y = 15.6, label = "r=-0.3; 0.6*", size = 6, fontface = "bold", color = "#0066CC")


split_panel <- ggarrange(
  freq_split,
  conc_split,
  duration_split,
  extent_split,
  peak_intensity_split,
  nrow=5
)

ggsave('/Users/yiannabekris/Documents/record_smashers/figures/heatwave_split_trends_era5_cc3d_updated_nondetrended.png',
       plot = split_panel, bg = "white",
       height=19, width=10.5, units='in')


### =========================== ###
### =========================== ###
### ===== SEASONAL PLOTS ====== ###
### =========================== ###
### =========================== ###
# Order factor levels
events_longer$Season <- factor(events_longer$Season, levels = season_levs)
events_longer$`Heatwave Type` <- factor(events_longer$`Heatwave Type`, levels = type_levs)

trend_seas_group <- event_char_filled

# Summarize annual count by heatwave type only
event_seasonal_type_count <- event_char_filled %>%
  group_by(Year, `Heatwave Type`, Period, `Global Season`) %>%
  summarise(`Seasonal Count` = n(), .groups = "drop") %>%
  complete(Year, fill = list(`Seasonal Count` = 0))

concurrence_season <- event_char_filled %>%
  # 1) Count distinct events per day × type × season × period
  group_by(Date, Year, `Heatwave Type`, `Global Season`, Period) %>%
  summarise(
    n_events = n_distinct(Label),
    .groups = "drop"
  ) %>%
  
  # 2) Flag days with 2+ events (concurrent days)
  mutate(concurrent_day = n_events >= 2) %>%
  
  # 3) Summarize by year × type × season × period
  group_by(Year, `Heatwave Type`, `Global Season`, Period) %>%
  summarise(
    Concurrence_days = sum(concurrent_day),
    .groups = "drop"
  )


# Join normalized frequency to main trend group
trend_seas_groups <- trend_seas_group %>%
  left_join(event_seasonal_type_count, by = c("Year", "Heatwave Type", "Period", "Global Season"))

trend_seas_groups <- left_join(trend_seas_groups, concurrence_season, by = c("Year", "Heatwave Type", "Period", "Global Season"))

# Add annual heatwave days summary
event_seasonal_type_days <- event_char_filled %>%
  group_by(Year, `Heatwave Type`, Period, `Global Season`) %>%
  summarise(`Seasonal Heatwave Days` = sum(Duration, na.rm = TRUE), .groups = "drop") %>%
  complete(Year, fill = list(`Seasonal Heatwave Days` = 0))

# Aggregate trend group statistics (no Latitudinal Zone)
trend_season_groups <- trend_seas_groups %>%
  group_by(`Heatwave Type`, Year, Period, `Global Season`) %>%
  summarise(
    `Peak Intensity` = max(`Peak Intensity`, na.rm = TRUE),
    `Peak Extent` = max(Extent, na.rm = TRUE),
    `Frequency` = max(`Seasonal Count`, na.rm = TRUE),
    `Concurrence` = max(`Concurrence_days`),
    `Mean Duration` = mean(Duration, na.rm = TRUE),
    .groups = "drop"
  )

# Pivot to long format
trend_season_pivot <- trend_season_groups %>% pivot_longer(
  cols = c('Peak Intensity', 'Peak Extent', 'Frequency', 'Concurrence', 'Mean Duration'),
  names_to = "Metric",
  values_to = "Quantity"
)

# Run linear models per Period x Metric x Heatwave Type
trend_season_mods_period <- trend_season_pivot %>%
  group_by(Period, Metric, `Heatwave Type`, `Global Season`) %>%
  na.omit() %>%
  group_modify(~ tidy(lm(Quantity ~ Year, data = .))) %>%
  ungroup() %>%
  filter(term == "Year") %>%
  mutate_if(is.numeric, ~ round(., 3))

# Function to get significance stars from p-value
get_sig_stars <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )
}

# Format and pivot table
formatted_table <- trend_season_mods_period %>%
  mutate(
    Significance = get_sig_stars(p.value),
    EstimateFormatted = paste0(round(estimate, 3), Significance)
  ) %>%
  select(Period, Metric, `Heatwave Type`, `Global Season`, EstimateFormatted) %>%
  pivot_wider(
    names_from = Period,
    values_from = EstimateFormatted
  ) %>%
  arrange(Metric, `Heatwave Type`)


formatted_table <- trend_season_mods_period %>%
  mutate(
    # Convert all estimates to per decade
    estimate_decade = estimate * 10,
    
    # Convert ONLY Peak Extent from 1000 km² → 1,000,000 km²
    estimate_decade = if_else(
      Metric == "Peak Extent",
      estimate_decade / 1000,   # convert units
      estimate_decade
    ),
    
    # Significance stars
    Significance = get_sig_stars(p.value),
    
    # Final formatted value
    EstimateFormatted = paste0(round(estimate_decade, 2), Significance)
  ) %>%
  select(Period, Metric, `Heatwave Type`, `Global Season`, EstimateFormatted) %>%
  pivot_wider(
    names_from = Period,
    values_from = EstimateFormatted
  ) %>%
  arrange(Metric, `Heatwave Type`)


event_stats_table <- formatted_table %>%
  mutate(
    Metric = factor(Metric, levels = c(
      "Frequency", 
      "Concurrence", 
      "Mean Duration", 
      "Peak Extent", 
      "Peak Intensity"
    )),
    `Heatwave Type` = factor(`Heatwave Type`, levels = c(
      "Terrestrial", 
      "Coastal", 
      "Marine"
    )),
    `Global Season` = factor(`Global Season`, levels = c(
      "Spring", 
      "Summer", 
      "Fall", 
      "Winter"
    ))
  )

event_stats_table <- event_stats_table %>%
  arrange(Metric, `Heatwave Type`, `Global Season`)


library(DT)
datatable(trend_mods_period, options = list(pageLength = 10, scrollX = TRUE))

write.csv(event_stats_table, "/Users/yiannabekris/Documents/record_smashers/csv/trends_table_seasons_1940_2024_updated.csv")

## Make sure Heatwave Type is a factor
trend_season_pivot$`Heatwave Type` <- factor(trend_season_pivot$`Heatwave Type`, levels=type_levs)
trend_season_mods_period$`Heatwave Type` <- factor(trend_season_mods_period$`Heatwave Type`, levels=type_levs)

trend_season_pivot[['Global Season']] <- factor(trend_season_pivot[['Global Season']],
                                                levels=global_season_levs)

freq_seas_trends <- ggplot(trend_season_pivot %>% filter(Metric == "Frequency"), aes(x = Year)) +
  # Marine line and smooth (scaled down)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Frequency" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 2, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Frequency" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 2, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Terrestrial (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Frequency" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Frequency" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Coastal (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Frequency" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Frequency" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Dual y-axis
  scale_y_continuous(
    name = "Frequency\n(Daily Events)",
    sec.axis = sec_axis(~ . * 2, name = expression(atop(Marine[a] * "Frequency","(Daily Events)")))
  ) +
  # Colors
  scale_color_manual(values = heatwave_colors) + xlab('') +
  # Theme
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_text(size = 24, face = "bold"),
    axis.text = element_text(size = 21),
    axis.text.x = element_blank(),
    axis.text.y.right = element_text(color = "#0066CC"),  # Blue marine axis ticks
    axis.title.y.right = element_text(color = "#0066CC"),
    axis.ticks.y.right = element_line(color = "#0066CC"),
    axis.title.y.left = element_text(color = "black"),
    panel.spacing = unit(2, "lines"),
    legend.position = "none"
  ) + facet_grid(. ~ `Global Season`)

conc_seas_trends <- ggplot(trend_season_pivot %>% filter(Metric == "Concurrence"), aes(x = Year)) +
  # Marine line and smooth (scaled down)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Concurrence" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 2, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Concurrence" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 2, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Terrestrial (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Concurrence" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Concurrence" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Coastal (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Concurrence" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Concurrence" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Dual y-axis
  scale_y_continuous(
    name = "Concurrence\n(Days)",
    sec.axis = sec_axis(~ . * 2, name = expression(atop(Marine[a] * "Concurrence","(Days)")))
    
  ) +
  # Colors
  scale_color_manual(values = heatwave_colors) + xlab('') +
  # Theme
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_blank(),
    axis.text.y.right = element_text(color = "#0066CC"),  # Blue marine axis ticks
    axis.title.y.right = element_text(color = "#0066CC"),
    axis.ticks.y.right = element_line(color = "#0066CC"),
    axis.title.y.left = element_text(color = "black"),
    panel.spacing = unit(2, "lines"),
    legend.position = "none"
  ) + facet_grid(. ~ `Global Season`)

duration_seas_trends <- ggplot(trend_season_pivot %>% filter(Metric == "Mean Duration"), aes(x = Year)) +
  # Marine line and smooth (scaled down)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Terrestrial (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Coastal (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Mean Duration" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Dual y-axis
  scale_y_continuous(
    name = "Mean Duration\n(Days)",
    # sec.axis = sec_axis(~ . * 2
    # )
  ) +
  # Colors
  scale_color_manual(values = heatwave_colors) + xlab('') +
  # Theme
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_blank(),
    # axis.text.y.right = element_text(color = "#0066CC"),  # Blue marine axis ticks
    axis.text.y.left = element_text(color = "black"),
    panel.spacing = unit(2, "lines"),
    legend.position = "none"
  ) + facet_grid(. ~ `Global Season`)

extent_seas_trends <- ggplot(trend_season_pivot %>% filter(Metric == "Peak Extent"), aes(x = Year)) +
  # Marine line and smooth (scaled down)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 6, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Marine"),
    aes(y = Quantity / 6, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Terrestrial (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Coastal (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Peak Extent" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Dual y-axis
  scale_y_continuous(
    name = "Peak Extent\n(1,000,000 km²)",
    labels = label_number(scale = 1e-3),
    sec.axis = sec_axis(~ . * 6,
                        labels = label_number(scale = 1e-3),
                        name = expression(atop(Marine[a] * " Peak Extent",
                                               "(1,000,000 km"^2*")")))
  ) +
  # Colors
  scale_color_manual(values = heatwave_colors) + xlab('') +
  # Theme
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_blank(),
    axis.text.y.right = element_text(color = "#0066CC"),  # Blue marine axis ticks
    axis.title.y.right = element_text(color = "#0066CC"),
    axis.ticks.y.right = element_line(color = "#0066CC"),
    axis.title.y.left = element_text(color = "black"),
    panel.spacing = unit(2, "lines"),
    legend.position = "none"
  ) + facet_grid(. ~ `Global Season`)

peak_intensity_seas_trends <- ggplot(trend_season_pivot %>% filter(Metric == "Peak Intensity"), aes(x = Year)) +
  # Marine line and smooth (scaled down)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Marine"),
    aes(y = Quantity, color = "Marine", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Terrestrial (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Terrestrial"),
    aes(y = Quantity, color = "Terrestrial", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Coastal (not scaled)
  geom_line(
    data = subset(trend_season_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    size = 1, alpha = 0.5
  ) +
  geom_smooth(
    data = subset(trend_season_pivot, Metric == "Peak Intensity" & `Heatwave Type` == "Coastal"),
    aes(y = Quantity, color = "Coastal", group = interaction(`Heatwave Type`, Metric, Period)),
    method = "lm", se = FALSE, linetype = "dashed", size = 1.3, alpha = 0.8
  ) +
  
  # Dual y-axis
  scale_y_continuous(
    name = "Peak Intensity\n(σ)",
    # sec.axis = sec_axis(~ . * 2
    # )
  ) +
  # Colors
  scale_color_manual(values = heatwave_colors) + xlab('') +
  # Theme
  theme_bw(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    strip.background = element_blank(),
    strip.text = element_text(color = "black", face = "bold"),
    title = element_text(size = 21, hjust = 0.5),
    strip.text.y = element_text(size = 19, face = "bold"),
    strip.text.x = element_blank(),
    axis.text = element_text(size = 21),
    axis.text.x = element_text(size = 21, angle = 45, hjust = 1),
    # axis.text.y.right = element_text(color = "#0066CC"),  # Blue marine axis ticks
    axis.text.y.left = element_text(color = "black"),
    panel.spacing = unit(2, "lines"),
    legend.position = "none"
  ) + facet_grid(. ~ `Global Season`)


trend_seas_panel <- ggarrange(
  freq_seas_trends,
  conc_seas_trends,
  duration_seas_trends,
  extent_seas_trends,
  peak_intensity_seas_trends,
  nrow=5
)

ggsave('/Users/yiannabekris/Documents/record_smashers/figures/heatwave_cc3d_trends_seasons_1940_2024_updated.png',
       plot = trend_seas_panel, bg="white",
       height=18, width=18, units='in')

