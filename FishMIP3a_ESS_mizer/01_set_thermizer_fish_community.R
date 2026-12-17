# Step 01. Set the therMizer fish community
#
# Reads the pre-therMizer model and sets up therMizer.
#
# The starting model is the mizer model of the eastern Scotian Shelf in
# Adekoya et al. (2026): 19 fish species and a seal gear, calibrated to
# 1978-1981 on a tuned resource, with no temperature effects. This step:
#
#   1. Adds each species' thermal range, which therMizer uses for its
#      performance curve.
#   2. Sets up therMizer: temperature in two depth layers, the GFDL plankton
#      resource, and where each species lives in the water column. All are
#      held at their 1978-1981 means while the model is calibrated.
#   3. Sets adult natural mortality from each species' growth.
#   4. Recalibrates the fish to the GFDL resource: each species is rescaled to
#      its observed biomass and the model is settled, several times over.
#   5. Gives every species a limit on recruitment.
#
# Why recalibrate: the GFDL resource is several times larger than the tuned
# resource the starting model was fitted to. Fed the GFDL resource without
# recalibrating, fish biomass rose about sixfold.
#
# This is script 06 of the main pipeline (06.Recalibrate_on_GFDL_resource.R),
# rewritten here so that this folder starts from the pre-therMizer model.
#
# Reads   FishMIP3a_ESS_mizer/inputs/adekoya_2026_model.rds (Adekoya et al. 2026 model)
#         FishMIP3a_ESS_mizer/inputs/species_thermal_ranges_and_growth.csv (thermal ranges, growth)
#         FishMIP3a_ESS_mizer/forcing/ (steps 00a-00c): temperature by layer,
#           plankton resource by size, depth use
#         FishMIP3a_ESS_mizer/inputs/effort_forcing_1861_2010.csv (effort forcing)
# Writes  FishMIP3a_ESS_mizer/output/thermizer_fish_community.rds
# Prints  the calibration at each pass and checks on the finished model
#
# Run from the top folder of the repository (about a minute):
#   Rscript FishMIP3a_ESS_mizer/01_set_thermizer_fish_community.R

suppressPackageStartupMessages({library(mizer); library(therMizer)})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")

params <- validParams(readRDS("FishMIP3a_ESS_mizer/inputs/adekoya_2026_model.rds"))
species_names <- as.character(params@species_params$species)
calibration_years_text <- as.character(calibration_years)

# ---- 1. Add thermal ranges ----------------------------------------------------------

# The rows must be in the same order as the model's species, or each species
# would get another's temperature limits.
thermal_data <- read.csv("FishMIP3a_ESS_mizer/inputs/species_thermal_ranges_and_growth.csv")
stopifnot(identical(as.character(thermal_data$Common_Name), species_names))
params@species_params$temp_min <- thermal_data$TempPrefMin
params@species_params$temp_max <- thermal_data$TempPrefMax

# ---- 2. Set up therMizer at 1978-1981 conditions ------------------------------------

# Plankton: log10 abundance of the resource by year and size, as GFDL-COBALT
# gives it (not rescaled to the old tuned resource).
plankton_by_year <- as.matrix(read.table(need_file(
  "FishMIP3a_ESS_mizer/forcing/plankton_resource_by_size_1861_2010.dat", "step 00b"),
                                         header = TRUE, check.names = FALSE))
# Temperature by year in the two depth layers.
temperature_table <- read.csv(need_file(
  "FishMIP3a_ESS_mizer/forcing/temperature_by_layer_1861_2010.csv", "step 00a"))
rownames(temperature_table) <- as.character(temperature_table$year)
temperature_by_year <- as.matrix(temperature_table[, setdiff(names(temperature_table), "year"),
                                                   drop = FALSE])
# Share of time each species spends in each layer, and which layers it is
# exposed to.
depth_use <- readRDS(need_file("FishMIP3a_ESS_mizer/forcing/depth_use.rds", "step 00c"))
time_in_layer <- depth_use$time_in_layer
exposure <- depth_use$exposure
stopifnot(ncol(plankton_by_year) == length(params@w_full),
          all(calibration_years_text %in% rownames(plankton_by_year)),
          all(calibration_years_text %in% rownames(temperature_by_year)))

# Calibration needs conditions that do not change, so plankton, temperature
# and effort are held at their means for the calibration years. therMizer
# looks conditions up by year, so every one of a long run of years is given
# the same values.
plankton_mean <- colMeans(plankton_by_year[calibration_years_text, , drop = FALSE])
temperature_mean <- colMeans(temperature_by_year[calibration_years_text, , drop = FALSE])
years_to_hold <- 2000
year_labels <- as.character(seq_len(years_to_hold))
plankton_held <- matrix(rep(plankton_mean, each = years_to_hold), nrow = years_to_hold,
                        dimnames = list(time = year_labels, w = names(params@initial_n_pp)))
temperature_held <- matrix(rep(temperature_mean, each = years_to_hold), nrow = years_to_hold,
                           dimnames = list(time = year_labels,
                                           realm = colnames(temperature_by_year)))

effort_table <- read.csv("FishMIP3a_ESS_mizer/inputs/effort_forcing_1861_2010.csv", check.names = FALSE)
effort_mean <- colMeans(effort_table[effort_table$year %in% calibration_years,
                                     setdiff(names(effort_table), "year"), drop = FALSE])
stopifnot(setequal(names(effort_mean), names(params@initial_effort)))
initial_effort(params) <- effort_mean[names(params@initial_effort)]

model <- upgradeTherParams(
  params, ocean_temp = temperature_held, n_pp_array = plankton_held,
  vertical_migration_array = time_in_layer, exposure_array = exposure,
  aerobic_effect = TRUE, metabolism_effect = TRUE)

# Put the model's own resource at the GFDL level and hold it there. Without
# this the fish are settled around the old tuned resource, and jump when a
# run swaps the GFDL resource in.
resource_density <- 10^plankton_mean / params@dw_full
resource_density[!is.finite(resource_density)] <- 0
# therMizer has no resource at or above the resource's largest size.
resource_density[params@w_full >= params@resource_params$w_pp_cutoff] <- 0
names(resource_density) <- names(params@initial_n_pp)
initialNResource(model) <- resource_density
resource_dynamics(model) <- "resource_constant"

# How much larger the GFDL resource is than the tuned one, over the sizes the
# fish can eat.
sizes_fish_can_eat <- params@w_full < params@resource_params$w_pp_cutoff
cat(sprintf("GFDL resource against the tuned resource of the starting model: x%.2f\n",
            sum((resource_density * params@w_full * params@dw_full)[sizes_fish_can_eat]) /
              sum((params@initial_n_pp * params@w_full * params@dw_full)[sizes_fish_can_eat])))
cat(sprintf("temperature in the calibration years: %.2f and %.2f C in the two layers\n",
            temperature_mean[1], temperature_mean[2]))

# ---- 3. Set adult natural mortality ---------------------------------------------------

# The starting model has a background mortality of 0.01-0.05 a year for the
# large species, and almost nothing eats adults. Once fishing stops an adult
# cod then dies at about 2% a year, and stocks cannot decline or stay down
# after a fishery closes.
#
# Each species is given a target for its total natural mortality as an adult
# from the growth-based estimator of Then et al. (2015, ICES J. Mar. Sci. 72:
# 82-92):   M = 4.118 x K^0.73 x Linf^-0.33   (K a year, Linf in cm).
# K is the von Bertalanffy growth rate in species_params_with_temp.csv and
# Linf the length at the model's largest size.
#
# The model already kills some adults through predation and the seal gear.
# So the background rate is set to the target minus that mortality, and never
# below the value the starting model had. The rates are constant in time.
growth_rate_K <- thermal_data$k_vb
largest_length_cm <- (model@species_params$w_max / model@species_params$a)^
  (1 / model@species_params$b)
natural_mortality_wanted <- 4.118 * growth_rate_K^0.73 * largest_length_cm^(-0.33)
names(natural_mortality_wanted) <- species_names

# Mean of a rate over mature fish of a species, weighted by their biomass.
adult_mean <- function(rate_by_size, species, model) {
  is_mature <- model@w >= model@species_params[species, "w_mat"]
  biomass_by_size <- model@initial_n[species, is_mature] * model@w[is_mature] *
    model@dw[is_mature]
  sum(rate_by_size[is_mature] * biomass_by_size) / sum(biomass_by_size)
}
# Mortality adults already get from predation and from the seal gear.
adult_predation_and_seal_mortality <- function(model) {
  predation <- getPredMort(model)
  seal_gear_mortality <- getFMortGear(model)["Seals", , ]
  sapply(species_names, function(species) {
    adult_mean(predation[species, ], species, model) +
      adult_mean(seal_gear_mortality[species, ], species, model)
  })
}
mortality_already <- adult_predation_and_seal_mortality(model)
background_before <- ext_mort(model)
background_now <- pmax(background_before[, 1], natural_mortality_wanted - mortality_already)
# The same rate at every size; predation supplies the extra mortality on
# small fish.
ext_mort(model) <- matrix(background_now, nrow = nrow(background_before),
                          ncol = ncol(background_before), dimnames = dimnames(background_before))

# ---- 4. Recalibrate the fish to the GFDL resource ---------------------------------------

report <- function(label, model) {
  cat(sprintf("%-28s all species %7.3f g/m2 | largest erepro %8.3g | species with erepro above 1: %d\n",
              label, sum(getBiomass(model)) / region_area_m2,
              max(model@species_params$erepro), sum(model@species_params$erepro > 1)))
  invisible(model)
}
report("start", model)
model <- report("settled", solve_steady(model))
# Each pass rescales every species to its observed biomass and settles the
# community around the new values. Only the fish change: the resource stays
# at the GFDL level.
for (pass in 1:4) {
  model <- solve_steady(matchBiomasses(model))
  report(sprintf("rescaled and settled, pass %d", pass), model)
}

# Catch is not matched to landings directly. It comes out close anyway (15
# of 16 species within a factor of 2), because biomass and effort largely
# decide it. Matching it directly was tried (mizerExperimental's matchYield)
# and made the fit far worse: median biomass error 0.002 -> 0.529 in log10,
# with species unable to replace themselves.

# ---- 5. Give every species a limit on recruitment ---------------------------------------

# Four species come with no limit: spiny dogfish, thorny skate, winter skate
# and longhorn sculpin. Without one their recruitment rises with egg
# production however large the stock gets, and with fishing off dogfish grew
# about fivefold every 30 years. They are given the reproduction level in
# settings.R, which does not move the calibrated state.
unlimited_species <- species_names[!is.finite(model@species_params$R_max)]
if (length(unlimited_species) > 0) {
  biomass_before <- getBiomass(model)
  model <- setBevertonHolt(model, reproduction_level = setNames(
    rep(reproduction_level_for_unlimited_species, length(unlimited_species)), unlimited_species))
  cat("recruitment limit added for:", paste(unlimited_species, collapse = ", "), "\n")
  stopifnot(all(is.finite(model@species_params$R_max)),
            max(abs(getBiomass(model) / biomass_before - 1)) < 1e-8)
}

# ---- Check and save -------------------------------------------------------------------

species_params <- model@species_params
biomass_ratio <- as.numeric(getBiomass(model)) / species_params$biomass_observed
# Catch by the fishing gears only: the seal gear's take is not landings.
catch_by_gear <- getYieldGear(model)
catch_modelled <- colSums(catch_by_gear[setdiff(rownames(catch_by_gear), "Seals"), , drop = FALSE])
has_catch <- !is.na(species_params$yield_observed) & species_params$yield_observed > 0
catch_ratio <- (catch_modelled / species_params$yield_observed)[has_catch]
cat(sprintf("\nbiomass within a factor of 2 of observed: %d of %d | catch within a factor of 2: %d of %d | species with erepro above 1: %d\n",
            sum(biomass_ratio > 0.5 & biomass_ratio < 2), length(biomass_ratio),
            sum(catch_ratio > 0.5 & catch_ratio < 2), length(catch_ratio),
            sum(species_params$erepro > 1)))
# The resource must still be at the GFDL level.
stopifnot(max(abs(model@initial_n_pp - resource_density)) / max(resource_density) < 1e-8)

cat("adult natural mortality a year: achieved (wanted)\n")
mortality_achieved <- adult_predation_and_seal_mortality(model) + ext_mort(model)[, 1]
for (species in species_names) {
  cat(sprintf("  %-22s %.2f (%.2f)\n", species, mortality_achieved[species],
              natural_mortality_wanted[species]))
}

saveRDS(model, "FishMIP3a_ESS_mizer/output/thermizer_fish_community.rds")
