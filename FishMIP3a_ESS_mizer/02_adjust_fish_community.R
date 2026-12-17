# Step 02. Adjust the fish community
#
# Takes the therMizer fish community from step 01 and changes the parts of it
# that seal feeding depends on. After every change the whole community is
# recalibrated as in step 01: each species' abundance is rescaled to its
# target biomass and the model is settled to a steady state.
#
# The changes, in the order they are made (values and sources in settings.R):
#   1. Sand lance mature at age 2, not age 1.
#   2. Sand lance and herring are raised from step 01's targets (8 and
#      6 kt) to stocks large enough to feed the seals and supply the herring
#      landings. Herring's catch is held at the observed one.
#   3. Redfish and longhorn sculpin are put back to their survey means.
#   4. Pollock, silver hake and witch flounder are raised until their observed
#      catch needs only a believable fishing mortality.
#   5. Spiny dogfish's catch is calibrated to its typical (median) landings,
#      not to 1978-1981, which holds two exceptional years.
#   6. Thorny and winter skate are fished at the rate of the winter skate
#      stock assessment, and the mortality of mature skates is tied to seal
#      numbers.
#   7. Witch flounder eats the resource only.
#   8. Haddock eats less sand lance.
#   9. Reproduction levels are set for sand lance, herring, pollock and
#      silver hake, so those stocks can respond when predators and fishing
#      change. This does not move the calibrated state.
#
# Reads   FishMIP3a_ESS_mizer/output/thermizer_fish_community.rds (step 01)
#         FishMIP3a_ESS_mizer/inputs/landings.rds (for dogfish)
#         FishMIP3a_ESS_mizer/inputs/grey_seal_counts.csv (for the skates)
# Writes  FishMIP3a_ESS_mizer/output/fish_community.rds
# Prints  the calibration at each step and a check that the finished model
#         stays where it is when left alone for 100 years
#
# Run from the top folder of the repository (about two minutes):
#   Rscript FishMIP3a_ESS_mizer/02_adjust_fish_community.R

suppressPackageStartupMessages({library(mizer); library(therMizer)})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")
source("FishMIP3a_ESS_mizer/R/seal_predation_on_skates.R")

params <- readRDS(need_file("FishMIP3a_ESS_mizer/output/thermizer_fish_community.rds", "step 01"))

# ---- Define the recalibration functions ----------------------------------------

# The fishing gears. The model also has a "Seals" gear, which stays
# in place here and is removed in step 03, where the seal becomes a species.
fishing_gears <- setdiff(names(params@initial_effort), "Seals")

# Catch of one species in the model, summed over the fishing gears (g a year).
modelled_catch <- function(params, species) sum(getYieldGear(params)[fishing_gears, species])

# The row of the gear table for the fishing gear that takes a species.
fishing_gear_row <- function(gear_table, species) {
  which(gear_table$species == species & gear_table$gear != "Seals")
}

# Sets the catchability of the gear that takes a species so that its catch in
# the calibrated state is the observed one.
match_catch <- function(params, species) {
  gear_table <- gear_params(params)
  species_row <- fishing_gear_row(gear_table, species)
  observed_catch <- params@species_params[species, "yield_observed"]
  for (pass in 1:5) {
    gear_table$catchability[species_row] <- gear_table$catchability[species_row] *
      observed_catch / modelled_catch(params, species)
    gear_params(params) <- gear_table
  }
  params
}

# Fishing mortality on fully selected fish of a species, from the fishing gears.
fishing_mortality_on <- function(params, species) {
  max(colSums(getFMortGear(params)[fishing_gears, species, , drop = FALSE][, 1, ]))
}

# Rescales every species to its target biomass and settles the model.
recalibrate <- function(params) solve_steady(quietly(matchBiomasses(params)))

# Moves the calibration target of one species, up or down, in steps of a
# half, with the whole community recalibrated at each step. With `keep_catch`
# the catchability is lowered by the size of each step first, so the catch
# asked of the stock does not jump with its biomass.
move_target <- function(params, species, final_target, keep_catch = FALSE) {
  target_now <- params@species_params[species, "biomass_observed"]
  while (target_now != final_target) {
    previous_target <- target_now
    target_now <- if (final_target > target_now) min(final_target, target_now * 1.5)
                  else max(final_target, target_now / 1.5)
    params@species_params[species, "biomass_observed"] <- target_now
    if (keep_catch) {
      gear_table <- gear_params(params)
      species_row <- fishing_gear_row(gear_table, species)
      gear_table$catchability[species_row] <- gear_table$catchability[species_row] *
        previous_target / target_now
      gear_params(params) <- gear_table
    }
    given <- params@given_species_params
    given$biomass_observed[given$species == species] <- target_now
    params@given_species_params <- given
    for (pass in 1:3) params <- recalibrate(params)
    cat(sprintf("%s target %4.0f kt: model %4.0f kt | catch %5.1f kt | all species %.2f g/m2\n",
                species, target_now / 1e9, getBiomass(params)[species] / 1e9,
                modelled_catch(params, species) / 1e9,
                sum(getBiomass(params)) / region_area_m2))
  }
  params
}

# Share of a predator's food, by weight, that is one prey.
diet_share <- function(params, predator, prey) {
  eaten_at_size <- quietly(getDiet(params, proportion = FALSE))[predator, , ]
  eaten <- colSums(eaten_at_size * params@initial_n[predator, ] * params@dw)
  eaten[[prey]] / sum(eaten)
}

# The species whose catch is held at the observed one from here on.
species_with_catch_held <- c("Atlantic Herring", names(fishing_mortality_wanted),
                             "Redfish Unseparated")

# Recalibrates after a change in diet: catches back to the observed ones,
# then stocks back to their targets, repeated until both hold.
recalibrate_with_catches_held <- function(params) {
  for (pass in 1:4) {
    for (species in species_with_catch_held) {
      params <- solve_steady(match_catch(params, species))
    }
    params <- recalibrate(params)
  }
  params
}

# ---- 1. Set sand lance maturity to age 2 ---------------------------------------

# The weight at which a quarter are mature is moved in the same proportion as
# the weight at which half are.
given <- params@given_species_params
for (column in c("w_mat25", "w_mat")) {
  new_value <- params@species_params["Sand Lance", column] * sand_lance_maturity_g /
    params@species_params["Sand Lance", "w_mat"]
  params@species_params["Sand Lance", column] <- new_value
  if (column %in% names(given)) given[given$species == "Sand Lance", column] <- new_value
}
params@given_species_params <- given
params <- quietly(setReproduction(params))
for (pass in 1:3) params <- recalibrate(params)

# ---- 2. Raise sand lance and herring -------------------------------------------

params <- move_target(params, "Sand Lance", sand_lance_target_kt * 1e9)
params <- move_target(params, "Atlantic Herring", herring_target_kt * 1e9, keep_catch = TRUE)

# ---- 3. Reset redfish and sculpin to their survey means ------------------------

params <- move_target(params, "Redfish Unseparated", redfish_target_kt * 1e9, keep_catch = TRUE)
params <- move_target(params, "Longhorn Sculpin", sculpin_target_kt * 1e9)

# ---- 4. Lower fishing mortality on pollock, silver hake and witch flounder -----

# At a fixed catch the fishing mortality falls roughly in proportion as the
# stock rises. So the target is moved by the ratio of the fishing mortality
# now to the one wanted, and the step repeated until it is within 5%.
for (species in names(fishing_mortality_wanted)) {
  wanted <- fishing_mortality_wanted[[species]]
  for (round in 1:8) {
    for (pass in 1:4) {
      params <- solve_steady(match_catch(params, species))
      params <- recalibrate(params)
    }
    mortality_now <- fishing_mortality_on(params, species)
    cat(sprintf("%s round %d: %.0f kt, catch %.1f kt, fishing mortality %.2f a year (wanted %.2f)\n",
                species, round, getBiomass(params)[species] / 1e9,
                modelled_catch(params, species) / 1e9, mortality_now, wanted))
    if (abs(mortality_now / wanted - 1) < 0.05) break
    params <- move_target(params, species,
                          params@species_params[species, "biomass_observed"] *
                            mortality_now / wanted, keep_catch = TRUE)
  }
}
# Changing a catchability moves the stock and re-matching the stock moves the
# catch, so the two are repeated until both hold.
for (pass in 1:8) {
  for (species in species_with_catch_held) {
    params <- solve_steady(match_catch(params, species))
  }
  params <- recalibrate(params)
}

# ---- 5. Calibrate dogfish catch to its typical landings ------------------------

# Dogfish is mostly bycatch. Its landings were 0.02 and 0.09 kt in 1978 and
# 1979, then 0.73 and 0.94 kt in 1980 and 1981; over 1970-2004 the mean is
# 0.14 kt and the median 0.03 kt. Calibrated to 1978-1981, its fishing
# mortality is 0.19 a year. The effort forcing has fixed-gear effort a
# quarter higher before 1961, and dogfish, slow to mature, was then fished
# down to almost nothing before the run proper began. Its catch is therefore
# calibrated to the median landings of the years in settings.R: what the
# fishery takes in a typical year. (The mean, 0.14 kt, is lifted by a few
# exceptional years; calibrated to it, dogfish was still fished down to a
# tenth of its target before 1961.)
landings <- readRDS("FishMIP3a_ESS_mizer/inputs/landings.rds")
dogfish_catch <- median(landings[["Spiny Dogfish"]][landings$Year %in% dogfish_landings_years],
                        na.rm = TRUE)
mortality_before <- fishing_mortality_on(params, "Spiny Dogfish")
params@species_params["Spiny Dogfish", "yield_observed"] <- dogfish_catch
given <- params@given_species_params
if ("yield_observed" %in% names(given)) {
  given$yield_observed[given$species == "Spiny Dogfish"] <- dogfish_catch
  params@given_species_params <- given
}
for (pass in 1:8) {
  params <- solve_steady(match_catch(params, "Spiny Dogfish"))
  params <- recalibrate(params)
}
cat(sprintf("dogfish: catch %.3f kt (median landings %d-%d) | fishing mortality %.2f -> %.2f a year\n",
            modelled_catch(params, "Spiny Dogfish") / 1e9, min(dogfish_landings_years),
            max(dogfish_landings_years), mortality_before,
            fishing_mortality_on(params, "Spiny Dogfish")))
# Held at this catch through the recalibrations that follow.
species_with_catch_held <- c(species_with_catch_held, "Spiny Dogfish")

# ---- 6. Set skate fishing and adult mortality from the stock assessment --------

# Calibrated to their 1978-1981 landings, the skates are fished at 0.01 a
# year and nothing but a fixed background mortality removes the adults, so
# they do not decline in the runs. Two things are taken from the winter
# skate stock assessment instead (values and sources in settings.R):
#   - the fishing mortality in the calibration years, which counts discards;
#   - a mortality of mature skates that rises with seal numbers
#     (R/seal_predation_on_skates.R). The seal is not a species yet, so here
#     the seals are fixed at their mean count for the calibration years, the
#     number the seal species is given in step 03.
skates <- c("Thorny Skate", "Winter Skate")
seal_counts <- read.csv("FishMIP3a_ESS_mizer/inputs/grey_seal_counts.csv")
seals_in_calibration_years <- mean(seal_counts$seals_thousand[seal_counts$year %in% calibration_years])
skates_before <- sapply(skates, function(species) c(
  fishing = fishing_mortality_on(params, species), catch_kt = modelled_catch(params, species) / 1e9))
params <- add_seal_predation_on_skates(params, seals_thousand = seals_in_calibration_years)

# Sets the catchability of the gear that takes a species so that fully
# selected fish are fished at the rate wanted.
set_fishing_mortality <- function(params, species, wanted) {
  gear_table <- gear_params(params)
  species_row <- fishing_gear_row(gear_table, species)
  gear_table$catchability[species_row] <- gear_table$catchability[species_row] *
    wanted / fishing_mortality_on(params, species)
  gear_params(params) <- gear_table
  params
}
for (pass in 1:8) {
  for (species in skates) {
    params <- solve_steady(set_fishing_mortality(params, species, skate_fishing_mortality_wanted))
  }
  params <- recalibrate(params)
}
# The skates keep the limit on recruitment they were given in step 01:
# without one, a stock fished this hard has no limit at all.
biomass_before <- getBiomass(params)
params <- setBevertonHolt(params, reproduction_level = setNames(
  rep(reproduction_level_for_unlimited_species, 2), skates))
stopifnot(max(abs(getBiomass(params) / biomass_before - 1)) < 1e-8)
mature_mortality <- getMort(params)[skates, length(params@w)] - getFMort(params)[skates, length(params@w)]
for (species in skates) {
  cat(sprintf("%s: fishing mortality %.3f -> %.3f a year | catch %.2f -> %.2f kt (landings %.2f kt) | natural mortality of the largest %.3f a year | %.1f kt | reproduction level %.2f | erepro %.3g\n",
              species, skates_before["fishing", species], fishing_mortality_on(params, species),
              skates_before["catch_kt", species], modelled_catch(params, species) / 1e9,
              params@species_params[species, "yield_observed"] / 1e9, mature_mortality[[species]],
              getBiomass(params)[species] / 1e9, getReproductionLevel(params)[[species]],
              params@species_params[species, "erepro"]))
}

# ---- 7. Feed witch flounder on the resource only -------------------------------

fish_share_before <- 1 - diet_share(params, "Witch Flounder", "Resource")
preference <- params@interaction
preference["Witch Flounder", ] <- 0
params <- quietly(setInteraction(params, interaction = preference))
params <- recalibrate_with_catches_held(params)
cat(sprintf("witch flounder: fish were %.0f%% of its food, now %.0f%%\n", 100 * fish_share_before,
            100 * (1 - diet_share(params, "Witch Flounder", "Resource"))))

# ---- 8. Cut sand lance in haddock's diet ---------------------------------------

# Haddock's preference for sand lance is lowered until sand lance is the
# wanted share of its food (within 5%).
for (round in 1:5) {
  share_now <- diet_share(params, "Haddock", "Sand Lance")
  cat(sprintf("haddock round %d: sand lance %.1f%% of its food (wanted %.0f%%)\n",
              round, 100 * share_now, 100 * haddock_sand_lance_diet_share))
  if (abs(share_now / haddock_sand_lance_diet_share - 1) < 0.05) break
  # the preference that gives the wanted share if the rest of the food stays as it is
  preference <- params@interaction
  preference["Haddock", "Sand Lance"] <- preference["Haddock", "Sand Lance"] *
    (haddock_sand_lance_diet_share / (1 - haddock_sand_lance_diet_share)) /
    (share_now / (1 - share_now))
  params <- quietly(setInteraction(params, interaction = preference))
  params <- recalibrate_with_catches_held(params)
}

# ---- 9. Set reproduction levels ------------------------------------------------

biomass_before <- getBiomass(params)
params <- setBevertonHolt(params, reproduction_level = reproduction_level_wanted)
stopifnot(max(abs(getBiomass(params) / biomass_before - 1)) < 1e-8)

# ---- Check and save --------------------------------------------------------------

species_params <- params@species_params
biomass_ratio <- getBiomass(params) / species_params$biomass_observed
catch_modelled <- colSums(getYieldGear(params)[fishing_gears, ])
has_catch <- !is.na(species_params$yield_observed) & species_params$yield_observed > 0
catch_ratio <- (catch_modelled / species_params$yield_observed)[has_catch]
cat(sprintf("\nfish community: %.0f kt sand lance | %.0f kt herring | all species %.2f g/m2\n",
            getBiomass(params)["Sand Lance"] / 1e9, getBiomass(params)["Atlantic Herring"] / 1e9,
            sum(getBiomass(params)) / region_area_m2))
cat(sprintf("biomass within a factor of 2 of target: %d of 19 | catch within a factor of 2: %d of %d | species with erepro above 1: %d\n",
            sum(biomass_ratio > 0.5 & biomass_ratio < 2),
            sum(catch_ratio > 0.5 & catch_ratio < 2), length(catch_ratio),
            sum(species_params$erepro > 1)))
for (species in c(names(fishing_mortality_wanted), "Atlantic Halibut", "Redfish Unseparated",
                  "Spiny Dogfish")) {
  cat(sprintf("%s: %.0f kt | catch %.1f kt (observed %.1f) | fishing mortality %.2f a year | reproduction level %.2f\n",
              species, getBiomass(params)[species] / 1e9, catch_modelled[species] / 1e9,
              species_params[species, "yield_observed"] / 1e9,
              fishing_mortality_on(params, species), getReproductionLevel(params)[[species]]))
}
# Left alone for 100 years the community should stay where it is.
left_alone <- getBiomass(quietly(project(params, t_max = 100, progress_bar = FALSE)))
drift <- left_alone[nrow(left_alone), ] / left_alone[1, ]
cat(sprintf("largest change when left alone for 100 years: %s x%.3f\n",
            names(drift)[which.max(abs(log(drift)))], drift[which.max(abs(log(drift)))]))

saveRDS(params, "FishMIP3a_ESS_mizer/output/fish_community.rds")
