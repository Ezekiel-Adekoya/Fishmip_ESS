# Step 03. Add seal feeding
#
# In the pipeline model seals are a fishing gear: they remove a fixed fraction
# of each prey whatever the seals need. Here the gear is taken out and the
# grey seal is added as a twentieth species, so that what seals eat is worked
# out by the model like any other predator's feeding. The seal population is
# not modelled: from 1961 the number of seals is set from the counts every
# year (R/run_model.R). This step only gets the seal into the model at its
# number in the calibration years, with the fish back at their targets. What
# the seal eats is set from measurements in step 04.
#
# What is done:
#   1. The size range is extended from 110 kg to 337 kg (six size classes
#      added), enough to hold a 300 kg seal. The fish keep exactly the rates
#      they had (checked below). Step 04 then cuts the largest seal to 200 kg.
#   2. The seal starts from its Paper 2 set-up (inputs/make_inputs.R) at the
#      mean count for 1978-1981.
#   3. therMizer's inputs (temperature, plankton, depth use) are widened for
#      the new species and sizes. The seal is given the whole water column
#      and no temperature limits.
#   4. A seal is warm-blooded. therMizer scales every species' search rate
#      and metabolism with water temperature, so the seal's are divided by
#      that scaling at the calibration temperature, which cancels it there.
#   5. The mortality of mature skates, tied to a fixed number of seals in
#      step 02, is tied to the seal species.
#   6. The model is settled with seals held at their number and each fish
#      rescaled to its target biomass.
#
# Reads   FishMIP3a_ESS_mizer/output/fish_community.rds (step 02)
#         FishMIP3a_ESS_mizer/inputs/grey_seal_from_paper2.rds, grey_seal_counts.csv
#         FishMIP3a_ESS_mizer/forcing/ (steps 00a-00c): temperature by layer,
#           plankton resource by size, depth use
# Writes  FishMIP3a_ESS_mizer/output/model_with_seal.rds: the model and the therMizer
#         inputs for 1861-2010
#
# Run from the top folder of the repository (under a minute):
#   Rscript FishMIP3a_ESS_mizer/03_add_seal_feeding.R

suppressPackageStartupMessages({library(mizer); library(therMizer)})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")
source("FishMIP3a_ESS_mizer/R/seal_predation_on_skates.R")

fish_community <- readRDS(need_file("FishMIP3a_ESS_mizer/output/fish_community.rds", "step 02"))
paper2_seal <- readRDS("FishMIP3a_ESS_mizer/inputs/grey_seal_from_paper2.rds")
seal_counts <- read.csv("FishMIP3a_ESS_mizer/inputs/grey_seal_counts.csv")
fish <- as.character(fish_community@species_params$species)

# ---- 1. Build the 20-species model on a wider size range -----------------------

# Fish exactly as calibrated. Their background mortality is carried in the
# column z0 so that mizer rebuilds it unchanged.
fish_table <- fish_community@species_params
fish_table$z0 <- ext_mort(fish_community)[, 1]
seal_table <- paper2_seal$species_params
all_columns <- union(names(fish_table), names(seal_table))
for (column in setdiff(all_columns, names(fish_table))) fish_table[[column]] <- NA
for (column in setdiff(all_columns, names(seal_table))) seal_table[[column]] <- NA
species_table <- rbind(fish_table[, all_columns], seal_table[, all_columns])
species_table$species <- as.character(species_table$species)

# Who eats whom: the fish as they were, nothing eats the seal, and the seal's
# preference for each fish to start from.
preference <- rbind(cbind(fish_community@interaction, `Grey Seal` = 0),
                    `Grey Seal` = c(paper2_seal$preference_for_fish[fish], 0))
dimnames(preference) <- list(species_table$species, species_table$species)

# The fishing gears, without the "Seals" gear.
gear_table <- as.data.frame(gear_params(fish_community))
gear_table <- gear_table[gear_table$gear != "Seals", ]
effort <- fish_community@initial_effort[names(fish_community@initial_effort) != "Seals"]

# The same size classes as before, with more added at the top to reach 300 kg.
fish_sizes <- fish_community@w
log10_class_width <- log10(max(fish_sizes) / min(fish_sizes)) / (length(fish_sizes) - 1)
classes_added <- ceiling(log10(300000 / max(fish_sizes)) / log10_class_width)
number_of_sizes <- length(fish_sizes) + classes_added
largest_size <- min(fish_sizes) * 10^(log10_class_width * (number_of_sizes - 1))

resource <- fish_community@resource_params
params <- quietly(newMultispeciesParams(
  species_table, interaction = preference, gear_params = gear_table, initial_effort = effort,
  min_w = min(fish_sizes), max_w = largest_size, no_w = number_of_sizes,
  kappa = resource$kappa, lambda = resource$lambda, w_pp_cutoff = resource$w_pp_cutoff, n = 3 / 4))

fish_classes <- seq_along(fish_sizes)                       # the size classes the fish had
resource_classes <- seq_along(fish_community@w_full)        # and the resource's
stopifnot(isTRUE(all.equal(unname(paper2_seal$size_classes), unname(params@w))))

# The rebuilt fish must have the rates they were calibrated with.
largest_relative_difference <- function(rebuilt, original) {
  max(abs(rebuilt - original) / pmax(abs(original), 1e-300))
}
rates_checked <- c(
  "search rate" = largest_relative_difference(params@search_vol[fish, fish_classes],
                                              fish_community@search_vol),
  "largest intake" = largest_relative_difference(params@intake_max[fish, fish_classes],
                                                 fish_community@intake_max),
  "metabolism" = largest_relative_difference(params@metab[fish, fish_classes],
                                             fish_community@metab),
  "background mortality" = largest_relative_difference(params@mu_b[fish, fish_classes],
                                                       fish_community@mu_b),
  "maturity" = largest_relative_difference(params@psi[fish, fish_classes], fish_community@psi),
  "catchability" = largest_relative_difference(params@catchability[names(effort), fish],
                                               fish_community@catchability[names(effort), ]))
cat("fish rates after rebuilding, largest relative difference from the calibrated ones:\n")
print(signif(rates_checked, 2))
stopifnot(all(rates_checked < 1e-6))

# ---- 2. Set the starting state -------------------------------------------------

seals_wanted_thousand <- mean(seal_counts$seals_thousand[seal_counts$year %in% calibration_years])
cat("seals in the calibration years:", round(seals_wanted_thousand, 1), "thousand\n")

abundance <- params@initial_n
abundance[] <- 0
abundance[fish, fish_classes] <- fish_community@initial_n
abundance["Grey Seal", ] <- paper2_seal$numbers_at_size * seals_wanted_thousand /
  (sum(paper2_seal$numbers_at_size * paper2_seal$size_class_widths) / 1000)
params@initial_n <- abundance

resource_abundance <- params@initial_n_pp
resource_abundance[] <- 0
resource_abundance[resource_classes] <- fish_community@initial_n_pp
params@initial_n_pp <- resource_abundance
resource_dynamics(params) <- "resource_constant"

# The seal's food from outside the model, to start from (replaced in step 04).
# This is set again after each change below, as changing a rate resets it.
set_seal_outside_food <- function(params) {
  outside_food <- ext_encounter(params)
  outside_food["Grey Seal", ] <- paper2_seal$outside_food_at_size
  ext_encounter(params) <- outside_food
  params
}
params <- set_seal_outside_food(params)

# ---- 3. Widen the therMizer inputs ---------------------------------------------

all_species <- as.character(params@species_params$species)

# Plankton: log10 abundance of the resource by year and size. The new sizes
# are above the resource's largest size and get -100 (none).
plankton <- as.matrix(read.table(need_file(
  "FishMIP3a_ESS_mizer/forcing/plankton_resource_by_size_1861_2010.dat", "step 00b"),
                                 header = TRUE, check.names = FALSE))
plankton_by_year <- cbind(plankton, matrix(-100, nrow(plankton),
                                           length(params@w_full) - ncol(plankton)))
dimnames(plankton_by_year) <- list(time = rownames(plankton), w = names(params@initial_n_pp))

# Temperature by year in the two depth layers.
temperature_table <- read.csv(need_file(
  "FishMIP3a_ESS_mizer/forcing/temperature_by_layer_1861_2010.csv", "step 00a"))
rownames(temperature_table) <- as.character(temperature_table$year)
temperature_by_year <- as.matrix(temperature_table[, setdiff(names(temperature_table), "year"),
                                                   drop = FALSE])

# Share of time each species spends in each layer, by size. Fish above their
# old largest size class keep that class's shares; the seal splits its time
# evenly.
depth_use <- readRDS(need_file("FishMIP3a_ESS_mizer/forcing/depth_use.rds", "step 00c"))
fish_time_in_layer <- depth_use$time_in_layer
time_in_layer <- array(0, dim = c(2, length(all_species), length(params@w)),
                       dimnames = list(realm = dimnames(fish_time_in_layer)[[1]],
                                       sp = all_species, w = signif(params@w, 3)))
time_in_layer[, fish, fish_classes] <- fish_time_in_layer
for (size_class in (length(fish_sizes) + 1):length(params@w)) {
  time_in_layer[, fish, size_class] <- fish_time_in_layer[, , length(fish_sizes)]
}
time_in_layer[, "Grey Seal", ] <- 0.5

# Which layers each species is exposed to: the seal, both.
fish_exposure <- depth_use$exposure
exposure <- cbind(fish_exposure, `Grey Seal` = 1)
colnames(exposure) <- all_species

# No temperature limits for the seal.
params@species_params$temp_min <- c(fish_community@species_params$temp_min, -50)
params@species_params$temp_max <- c(fish_community@species_params$temp_max, 80)

# The model with temperature and plankton held at their means for the
# calibration years (therMizer needs a row for every year it may be run).
years_to_hold <- 2000
with_calibration_conditions <- function(params) {
  held <- function(by_year) {
    matrix(rep(colMeans(by_year[as.character(calibration_years), ]), each = years_to_hold),
           nrow = years_to_hold)
  }
  quietly(upgradeTherParams(
    params,
    ocean_temp = `dimnames<-`(held(temperature_by_year),
                              list(time = as.character(seq_len(years_to_hold)),
                                   realm = colnames(temperature_by_year))),
    n_pp_array = `dimnames<-`(held(plankton_by_year),
                              list(time = as.character(seq_len(years_to_hold)),
                                   w = names(params@initial_n_pp))),
    vertical_migration_array = time_in_layer, exposure_array = exposure,
    aerobic_effect = TRUE, metabolism_effect = TRUE))
}

# ---- 4. Cancel the temperature scaling on the seal --------------------------------

with_temperature <- with_calibration_conditions(params)
search_scaling <- scaled_temp_effect(with_temperature, 1)["Grey Seal", 1]
metabolism_scaling <- therMizer:::thermizer_metabolism_effect(with_temperature, 1)["Grey Seal", 1]
cat(sprintf("therMizer's scaling on the seal at the calibration temperature: search rate x%.4f, metabolism x%.5f\n",
            search_scaling, metabolism_scaling))

search_rate <- params@search_vol
search_rate["Grey Seal", ] <- search_rate["Grey Seal", ] / search_scaling
params <- setSearchVolume(params, search_vol = search_rate)
metabolism <- params@metab
metabolism["Grey Seal", ] <- metabolism["Grey Seal", ] / metabolism_scaling
params <- setMetabolicRate(params, metab = metabolism)
params <- set_seal_outside_food(params)

model <- with_calibration_conditions(params)

# ---- 5. Tie the mortality of mature skates to the seal species -----------------

# In step 02 the seals behind this mortality were a fixed number, the same
# one the seal species is given here (R/seal_predation_on_skates.R).
model <- add_seal_predation_on_skates(model)
# The resource at its mean for the calibration years, held constant.
initialNResource(model) <- {
  resource_at_size <- 10^colMeans(plankton_by_year[as.character(calibration_years), ]) /
    model@dw_full
  resource_at_size[model@w_full >= model@resource_params$w_pp_cutoff] <- 0
  resource_at_size
}
resource_dynamics(model) <- "resource_constant"
stopifnot(isTRUE(all.equal(model@search_vol["Grey Seal", ], search_rate["Grey Seal", ])),
          isTRUE(all.equal(unname(model@initial_n_pp[resource_classes]),
                           unname(fish_community@initial_n_pp))))

# ---- 6. Settle the model -------------------------------------------------------

report <- function(label, model) {
  cat(sprintf("%-10s fish %.3f g/m2 | seals %.1f thousand | largest fish erepro %.3g\n", label,
              sum(getBiomass(model)[fish]) / region_area_m2, seals_in_thousands(model),
              max(model@species_params[fish, "erepro"])))
}
report("start", model)
is_seal <- all_species == "Grey Seal"
for (pass in 1:5) {
  model <- solve_steady(model)
  report(sprintf("pass %d", pass), model)
  # Seals back to their number. Their recruitment limit is scaled with them,
  # or the next settling would undo the change.
  seal_scale <- seals_wanted_thousand / seals_in_thousands(model)
  model@species_params$R_max[is_seal] <- model@species_params$R_max[is_seal] * seal_scale
  model@initial_n["Grey Seal", ] <- model@initial_n["Grey Seal", ] * seal_scale
  model <- quietly(matchBiomasses(model, species = fish))
}
model <- solve_steady(model)
report("final", model)

stopifnot(inherits(model, "sealPredationOnSkates"))
saveRDS(list(params = model, seals_wanted_thousand = seals_wanted_thousand,
             temperature_by_year = temperature_by_year, plankton_by_year = plankton_by_year,
             time_in_layer = time_in_layer, exposure = exposure),
        "FishMIP3a_ESS_mizer/output/model_with_seal.rds")
