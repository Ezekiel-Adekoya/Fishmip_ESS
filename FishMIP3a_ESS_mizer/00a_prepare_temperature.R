# Step 00a. Prepare the temperature forcing
#
# Turns the GFDL-MOM6-COBALT2 monthly temperature for the eastern Scotian
# Shelf into the yearly temperature of two depth layers, 1861-2010.
#
#   1. Work out the bias of GFDL against the World Ocean Atlas (WOA) for each
#      of nine depths and each calendar month, from their 1981-2010
#      climatologies. Both are averaged over the region, weighting each grid
#      cell by the cosine of its latitude (cells nearer the pole are smaller).
#   2. Read the monthly GFDL temperature for 1961-2010 and average it over the
#      region in the same way.
#   3. Add the bias. The same offset is used in every year, so the level is
#      corrected and GFDL's own trend and variability are kept.
#   4. Average to yearly values (all 12 months needed), then to two layers:
#      0-50 m and 50-150 m.
#   5. Add the years before 1961: the first ten years (1961-1970) are repeated
#      back to 1861.
#
# Known limit: the correction fixes the level, not the trend. WOA is a
# climatology, so GFDL's own warming rate is kept.
#
# Reads   Gfdl_temp forcing/isimip_3a/<depth>_.../ (one GFDL and one WOA
#           climatology file for each depth)
#         Gfdl_temp forcing/gfdl-mom6-cobalt2_obsclim_thetao_..._1961_2010.zarr
# Writes  FishMIP3a_ESS_mizer/forcing/temperature_by_layer_1861_2010.csv
#
# Run from the top folder of the repository (under a minute):
#   Rscript FishMIP3a_ESS_mizer/00a_prepare_temperature.R

suppressPackageStartupMessages({library(Rarr); library(arrow); library(dplyr); library(tidyr)})
source("FishMIP3a_ESS_mizer/settings.R")

climatology_folder <- "Gfdl_temp forcing/isimip_3a"
gfdl_store <- paste0("Gfdl_temp forcing/gfdl-mom6-cobalt2_obsclim_thetao_",
                     "15arcmin_eastern-scotian-shelf_monthly_1961_2010.zarr")

# Mean over grid cells, weighted by the cosine of latitude.
regional_mean <- function(values, latitude) {
  present <- !is.na(values) & !is.na(latitude)
  if (!any(present)) return(NA_real_)
  weighted.mean(values[present], w = cos(latitude[present] * pi / 180))
}
# Month numbers or names as a factor in calendar order.
as_month <- function(month) {
  if (is.numeric(month)) month <- month.name[month]
  factor(as.character(month), levels = month.name)
}

# ---- 1. Bias of GFDL against WOA, by depth and month ------------------------------

# One folder for each depth; its name starts with the depth in metres.
depth_folders <- list.dirs(climatology_folder, recursive = FALSE, full.names = TRUE)
folder_depths <- as.numeric(sub("^([0-9.]+)_.*$", "\\1", basename(depth_folders)))
stopifnot(length(depth_folders) > 0, !anyNA(folder_depths))

# Regional mean for each calendar month from one climatology file.
monthly_climatology <- function(file) {
  read_parquet(file) |>
    mutate(month = as_month(month)) |>
    group_by(month) |>
    summarise(temperature = regional_mean(vals, lat), .groups = "drop")
}
bias_by_depth_and_month <- bind_rows(lapply(seq_along(depth_folders), function(i) {
  files <- list.files(depth_folders[i], full.names = TRUE)
  gfdl_file <- files[grepl("obsclim_thetao.*mthly_clim_mean", files)]
  woa_file <- files[grepl("regridded_woa", basename(files))]
  stopifnot(length(gfdl_file) == 1, length(woa_file) == 1)
  inner_join(monthly_climatology(woa_file), monthly_climatology(gfdl_file),
             by = "month", suffix = c("_woa", "_gfdl")) |>
    transmute(depth = folder_depths[i], month,
              bias = temperature_woa - temperature_gfdl)   # positive: GFDL too cold
}))
stopifnot(!anyNA(bias_by_depth_and_month$bias),
          nrow(bias_by_depth_and_month) == length(depth_folders) * 12)

# ---- 2. Monthly GFDL temperature, 1961-2010, averaged over the region -------------

store_depths <- as.vector(read_zarr_array(file.path(gfdl_store, "depth_bin_m")))
latitude <- as.vector(read_zarr_array(file.path(gfdl_store, "lat")))
longitude <- as.vector(read_zarr_array(file.path(gfdl_store, "lon")))
time_values <- as.vector(read_zarr_array(file.path(gfdl_store, "time")))
temperature <- read_zarr_array(file.path(gfdl_store, "thetao"))
# The array must be time x depth x latitude x longitude. Some readers return
# the dimensions reversed.
expected_size <- c(length(time_values), length(store_depths), length(latitude), length(longitude))
if (identical(as.integer(dim(temperature)), rev(as.integer(expected_size)))) {
  temperature <- aperm(temperature)
}
stopifnot(identical(as.integer(dim(temperature)), as.integer(expected_size)))
# Very large values mark missing cells (land).
temperature[!is.na(temperature) & abs(temperature) > 1e10] <- NA

# Each GFDL depth is paired with the nearest WOA depth and kept if within
# 0.5 m (GFDL's 32.25 m is WOA's 32.5 m).
nearest_woa_depth <- temperature_depths_m[sapply(store_depths, function(depth)
  which.min(abs(temperature_depths_m - depth)))]
depths_kept <- which(abs(store_depths - nearest_woa_depth) <= 0.5)
stopifnot(length(depths_kept) == length(temperature_depths_m),
          !anyDuplicated(nearest_woa_depth[depths_kept]))

# The dates of the time steps, from the store's own "units" note
# ("days since ...").
time_units <- jsonlite::read_json(file.path(gfdl_store, "time", ".zattrs"))$units
units_parts <- regmatches(time_units, regexec(
  "^(days|hours|seconds) since ([0-9]{4}-[0-9]{2}-[0-9]{2})", time_units))[[1]]
stopifnot(length(units_parts) == 3)
dates <- as.Date(units_parts[3]) +
  floor(time_values / c(days = 1, hours = 24, seconds = 86400)[[units_parts[2]]])

# Regional mean for each depth and month.
latitude_of_cell <- rep(latitude, times = length(longitude))     # latitude varies fastest
gfdl_monthly <- bind_rows(lapply(depths_kept, function(depth_index) {
  data.frame(
    depth = nearest_woa_depth[depth_index], date = dates,
    temperature = sapply(seq_along(dates), function(time_index)
      regional_mean(as.vector(temperature[time_index, depth_index, , ]), latitude_of_cell)))
})) |>
  mutate(year = as.integer(format(date, "%Y")),
         month = as_month(as.integer(format(date, "%m"))))

# ---- 3 and 4. Correct, then average to years and to two layers ----------------------

yearly_by_depth <- gfdl_monthly |>
  inner_join(bias_by_depth_and_month, by = c("depth", "month")) |>
  mutate(corrected = temperature + bias) |>
  group_by(depth, year) |>
  summarise(months = sum(!is.na(corrected)), temperature = mean(corrected, na.rm = TRUE),
            .groups = "drop") |>
  mutate(temperature = if_else(months >= 12, temperature, NA_real_)) |>
  select(depth, year, temperature) |>
  arrange(depth, year) |>
  pivot_wider(names_from = depth, values_from = temperature, names_prefix = "depth_") |>
  arrange(year)

# Mean over the depths in each layer (a plain mean, not weighted by thickness).
layer_mean <- function(depths) {
  rowMeans(yearly_by_depth[, paste0("depth_", depths), drop = FALSE], na.rm = TRUE)
}
by_layer <- data.frame(
  year = yearly_by_depth$year,
  r0to50 = layer_mean(temperature_depths_m[temperature_depths_m < 50]),
  r50to150 = layer_mean(temperature_depths_m[temperature_depths_m >= 50]))

# ---- 5. Add the years before 1961 --------------------------------------------------

years_before <- first_forcing_year:(min(by_layer$year) - 1)
year_repeated <- min(by_layer$year) + spin_up_years_repeated - 1 -
  ((max(years_before) - years_before) %% spin_up_years_repeated)
before <- by_layer[match(year_repeated, by_layer$year), ]
before$year <- years_before
temperature_by_layer <- rbind(before, by_layer)
stopifnot(!anyDuplicated(temperature_by_layer$year), !anyNA(temperature_by_layer),
          identical(as.integer(temperature_by_layer$year), first_forcing_year:2010L))

cat(sprintf("temperature 1978-1981: %.2f C at 0-50 m, %.2f C at 50-150 m\n",
            mean(by_layer$r0to50[by_layer$year %in% calibration_years]),
            mean(by_layer$r50to150[by_layer$year %in% calibration_years])))
write.csv(temperature_by_layer, "FishMIP3a_ESS_mizer/forcing/temperature_by_layer_1861_2010.csv",
          row.names = FALSE)
