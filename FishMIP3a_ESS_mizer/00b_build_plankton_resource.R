# Step 00b. Build the plankton resource
#
# Turns the GFDL-MOM6-COBALT2 plankton into the resource spectrum the fish
# feed on: the abundance of the resource at each size, for each year
# 1861-2010.
#
#   1. Total wet weight of each plankton group in the region, by year. GFDL
#      gives carbon per square metre for five groups each month. These are
#      averaged over the year, multiplied by the region's area, and converted
#      from carbon to wet weight. Diatoms and diazotrophs are added together
#      as large phytoplankton.
#   2. The years before 1961: the first ten years are repeated back to 1861.
#   3. A size spectrum for each year. Each group's biomass is spread over its
#      own range of body sizes as a power law, and one exponent is found for
#      the year so that the four groups together follow that same power law.
#   4. Above the largest zooplankton (4.2 g) the spectrum is carried on at the
#      same slope. The resource stands for all prey that are not model
#      species, including benthic invertebrates and small fish, and large
#      fish need prey of this size. therMizer stops it at the resource's
#      largest size (100 g).
#
# The spectrum is used as GFDL gives it. It is not rescaled to the resource
# of the starting model; step 01 recalibrates the fish to it instead.
#
# Reads   Gfdl_Plankton Forcing/Plankton_data/ (monthly carbon for five groups)
#         FishMIP3a_ESS_mizer/inputs/adekoya_2026_model.rds (for the model's size classes)
# Writes  FishMIP3a_ESS_mizer/forcing/plankton_resource_by_size_1861_2010.dat
#           (log10 numbers in each size class; years in rows)
#
# Run from the top folder of the repository (under a minute):
#   Rscript FishMIP3a_ESS_mizer/00b_build_plankton_resource.R

suppressPackageStartupMessages(library(mizer))
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")

# ---- 1. Wet weight of each plankton group, by year -----------------------------------

# Regional total for one GFDL variable by year, in the units the next lines
# convert from: grams of carbon times 10.
yearly_total <- function(variable) {
  monthly <- read.csv(file.path("Gfdl_Plankton Forcing/Plankton_data", paste0(
    "gfdl-mom6-cobalt2_obsclim_", variable,
    "-vint_15arcmin_eastern-scotian-shelf_monthly_1961_2010.csv")))
  month <- as.Date(substr(monthly$time, 1, 10))
  mean_over_region <- tapply(monthly$vals, month, mean, na.rm = TRUE)   # mol C / m2
  year <- as.integer(format(as.Date(names(mean_over_region)), "%Y"))
  stopifnot(all(table(year) == 12))
  # 12.011 g of carbon in a mole.
  tapply(mean_over_region, year, mean) * 12.011 * 10 * region_area_m2
}
carbon_times_ten <- cbind(pico = yearly_total("phypico"),
                          large = yearly_total("phydiat") + yearly_total("phydiaz"),
                          zmicro = yearly_total("zmicro"),
                          zmeso = yearly_total("zmeso"))
stopifnot(identical(rownames(carbon_times_ten), as.character(1961:2010)),
          all(carbon_times_ten > 0))
# Wet weight (g) from carbon, group by group.
wet_weight <- sweep(carbon_times_ten / 10, 2,
                    plankton_wet_weight_per_carbon[colnames(carbon_times_ten)], "*")

# ---- 2. Add the years before 1961 ---------------------------------------------------

years_before <- first_forcing_year:1960
year_repeated <- 1961 + spin_up_years_repeated - 1 -
  ((max(years_before) - years_before) %% spin_up_years_repeated)
wet_weight <- rbind(wet_weight[as.character(year_repeated), ], wet_weight)
rownames(wet_weight) <- first_forcing_year:2010

# ---- 3 and 4. A size spectrum for each year ---------------------------------------------

params <- readRDS("FishMIP3a_ESS_mizer/inputs/adekoya_2026_model.rds")
size_classes <- params@w_full

# The range of body weight (g) of each group, from its range of diameter:
# a sphere of that diameter with the density of water.
weight_from_diameter <- function(micrometres) (4 / 3) * pi * (0.5 * 0.0001 * micrometres)^3
group_smallest <- weight_from_diameter(plankton_smallest_diameter_um[colnames(wet_weight)])
group_largest  <- weight_from_diameter(plankton_largest_diameter_um[colnames(wet_weight)])
largest_plankton <- max(group_largest)

# The height of each group's power law (density = height x weight^exponent)
# that gives the group its biomass over its own size range.
group_heights <- function(biomass, exponent) {
  if (abs(exponent + 2) < 1e-9) return(biomass / log(group_largest / group_smallest))
  biomass * (exponent + 2) / (group_largest^(exponent + 2) - group_smallest^(exponent + 2))
}
# Density of the resource at every model size class: the groups added
# together, carried on above the largest plankton at the same slope.
spectrum <- function(biomass, exponent) {
  heights <- group_heights(biomass, exponent)
  density_at <- function(weight) {
    sum(heights * weight^exponent * (weight >= group_smallest & weight <= group_largest))
  }
  density <- vapply(size_classes, density_at, numeric(1))
  above <- size_classes > largest_plankton
  density[above] <- density_at(largest_plankton) * (size_classes[above] / largest_plankton)^exponent
  density
}
# Slope of a spectrum on log-log axes.
slope_of <- function(density) {
  present <- density > 0
  unname(coef(lm(log10(density[present]) ~ log10(size_classes[present])))[2])
}

log10_numbers_by_size <- t(sapply(rownames(wet_weight), function(year) {
  biomass <- wet_weight[year, ]
  # Find the exponent that the combined spectrum itself follows.
  exponent <- -2
  for (round in 1:50) {
    new_exponent <- slope_of(spectrum(biomass, exponent))
    settled <- abs(new_exponent - exponent) < 1e-6
    exponent <- new_exponent
    if (settled) break
  }
  log10(spectrum(biomass, exponent) * params@dw_full)
}))
colnames(log10_numbers_by_size) <- names(params@initial_n_pp)

# Check: within its own size range each group keeps its biomass (first year).
check_exponent <- slope_of(10^log10_numbers_by_size[1, ] / params@dw_full)
heights <- group_heights(wet_weight[1, ], check_exponent)
kept <- sapply(seq_along(heights), function(group)
  integrate(function(weight) heights[group] * weight^(check_exponent + 1),
            group_smallest[group], group_largest[group], rel.tol = 1e-10)$value) / wet_weight[1, ]
stopifnot(max(abs(kept - 1)) < 1e-8, !anyNA(log10_numbers_by_size),
          all(is.finite(log10_numbers_by_size[, size_classes < params@resource_params$w_pp_cutoff])))

cat(sprintf("plankton wet weight in 1978-1981: %.3g g | spectrum slope %.2f\n",
            mean(rowSums(wet_weight[as.character(calibration_years), ])), check_exponent))
write.table(log10_numbers_by_size,
            "FishMIP3a_ESS_mizer/forcing/plankton_resource_by_size_1861_2010.dat",
            quote = FALSE, row.names = TRUE, col.names = TRUE)
