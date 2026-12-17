# Step 04. Calibrate the seal diet
#
# Takes the 20-species model from step 03 and sets the seal's feeding from
# measurements, at the state of the calibration years (1978-1981):
#
#   Prey size   every seal prefers prey of about 20 g, whatever its own size.
#   Energy      the seal's metabolism is 1.7 x Kleiber's basal rate, and it
#               dies of hunger if it cannot cover it (R/seal_energetics.R,
#               R/starvation_mortality.R). Seals of every size eat in the
#               same proportion to their metabolic need.
#   How much    aimed at a seal reaching maturity size at age 5, but never
#               less than 1.2 times what its metabolism needs. In the
#               finished model the 1.2 floor is what sets the amount: seals
#               reach maturity size at 3.3 years and eat 2.04 t of fish a
#               year each, against the 1.73 t of Mohn & Bowen (1996). See
#               "Additional notes" in the README.
#   Which fish  half of the fish eaten is sand lance; the other fish are in
#               the proportions of the scat diets from Sable Island
#               (R/seal_diet_data.R). Fish the diet tables do not name share
#               one preference, so the seal takes them in proportion to how
#               much of each is there.
#   Other food  28% of everything the seal eats comes from the resource
#               spectrum, which stands for squid, crabs, shrimp and other
#               invertebrates.
#
# The seal's preference for each fish, its search rate and its preference for
# the resource are adjusted in turn until all of these hold together. The
# fish are rescaled to their target biomass each time the seal changes.
#
# The scat diets are a loose guide and not a target: they come from one
# island in 1991-1998, and step 05 changes the seal's preference for three
# fish where the surveys call for it.
#
# Reads   FishMIP3a_ESS_mizer/output/model_with_seal.rds (step 03)
#         FishMIP3a_ESS_mizer/output/fish_community.rds (step 02)
# Writes  FishMIP3a_ESS_mizer/output/calibrated_model.rds
# Prints  the seal's diet, its ration and its energy budget in the
#         calibrated state
#
# Run from the top folder of the repository (about two minutes):
#   Rscript FishMIP3a_ESS_mizer/04_calibrate_seal_diet.R

suppressPackageStartupMessages({library(mizer); library(therMizer)})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")
source("FishMIP3a_ESS_mizer/R/seal_diet_data.R")
source("FishMIP3a_ESS_mizer/R/seal_energetics.R")
source("FishMIP3a_ESS_mizer/R/starvation_mortality.R")
source("FishMIP3a_ESS_mizer/R/seal_predation_on_skates.R")

with_seal <- readRDS(need_file("FishMIP3a_ESS_mizer/output/model_with_seal.rds", "step 03"))
params <- with_seal$params
seals_wanted_thousand <- with_seal$seals_wanted_thousand

all_species <- as.character(params@species_params$species)
fish <- setdiff(all_species, "Grey Seal")
is_seal <- all_species == "Grey Seal"
# The fish share the upper part of the full size range (the resource has the rest).
fish_size_bins <- (length(params@w_full) - length(params@w) + 1):length(params@w_full)
adult_seal_sizes <- params@w >= 16000

# ---- Set the diet to reach -----------------------------------------------------

# Start from the average of the two scat diets, then set sand lance to its
# shelf-wide share and scale every other fish by one factor.
diet_wanted <- starting_seal_diet_share
rest_of_diet_factor <- (1 - seal_sand_lance_share) / (1 - diet_wanted[["Sand Lance"]])
diet_wanted <- diet_wanted * rest_of_diet_factor
diet_wanted[["Sand Lance"]] <- seal_sand_lance_share
unnamed_species <- setdiff(fish, names(diet_wanted))
unnamed_share_together <- 1 - sum(diet_wanted)
cat("share of the fish eaten that each named species should make, percent:\n")
print(round(100 * diet_wanted, 1))

# ---- Define functions ----------------------------------------------------------

# Weight of each fish species eaten by seals, kt a year.
eaten_by_seals <- function(params) {
  seal_pred_rate <- quietly(getPredRate(params))["Grey Seal", fish_size_bins]
  sapply(fish, function(species)
    sum(params@interaction["Grey Seal", species] * seal_pred_rate *
          params@initial_n[species, ] * params@w * params@dw)) / 1e9
}

# Multiplies the seal's search rate, and any food from outside the model, by
# a factor: one number, or one for each seal size.
scale_seal_search <- function(params, factor) {
  search_rate <- params@search_vol
  search_rate["Grey Seal", ] <- search_rate["Grey Seal", ] * factor
  params <- setSearchVolume(params, search_vol = search_rate)
  outside_food <- ext_encounter(params)
  outside_food["Grey Seal", ] <- outside_food["Grey Seal", ] * factor
  ext_encounter(params) <- outside_food
  params
}

# Food eaten divided by the food needed to cover metabolism, for seals of
# each size (NA where there are no seals).
seal_food_over_need <- function(params) {
  food <- (1 - getFeedingLevel(params)["Grey Seal", ]) * getEncounter(params)["Grey Seal", ]
  need <- seal_metabolism_g_per_year(params@w) / seal_assimilation_efficiency
  ratio <- food / need
  ratio[params@initial_n["Grey Seal", ] <= 0] <- NA
  ratio
}

# Reshapes the seal's search rate size by size until seals of every size get
# the same ratio of food to need (within 2%), keeping the average. Seals'
# rations scale with their metabolism; mizer's fish-style rule gave small
# seals a third of their need while large ones had all of theirs.
shape_seal_search_to_need <- function(params) {
  for (round in 1:20) {
    ratio <- seal_food_over_need(params)
    if (max(abs(ratio / mean(ratio, na.rm = TRUE) - 1), na.rm = TRUE) < 0.02) break
    adjustment <- mean(ratio, na.rm = TRUE) / ratio
    adjustment[is.na(adjustment)] <- 1
    params <- scale_seal_search(params, adjustment)
  }
  params
}

# Age (years) at which a seal reaches its maturity size, from its growth rate.
seal_age_at_maturity_now <- function(params) {
  seal_sizes <- params@initial_n["Grey Seal", ] > 0
  growth <- quietly(getEGrowth(params))["Grey Seal", ]
  age <- cumsum(ifelse(seal_sizes, params@dw / pmax(growth, 1e-12), 0))
  approx(params@w[seal_sizes], age[seal_sizes], params@species_params$w_mat[is_seal])$y
}

# What seals of each size encounter, with the weights that turn it into food
# eaten summed over the herd. Returns the fish part and the resource part
# (the resource part as it would be at a preference of 1).
seal_encounter_parts <- function(params) {
  weight <- params@initial_n["Grey Seal", ] * params@dw *
    (1 - getFeedingLevel(params)["Grey Seal", ])
  preference_now <- params@species_params$interaction_resource[is_seal]
  params@species_params$interaction_resource[is_seal] <- 1
  with_resource <- getEncounter(params)["Grey Seal", ]
  params@species_params$interaction_resource[is_seal] <- 0
  fish_only <- getEncounter(params)["Grey Seal", ]
  list(fish = sum(fish_only * weight),
       resource_at_preference_one = sum((with_resource - fish_only) * weight),
       preference_now = preference_now)
}

# Sets the seal's preference for the resource so that the resource makes up
# the given share of the seal's food.
set_seal_resource_preference <- function(params, share) {
  parts <- seal_encounter_parts(params)
  preference <- share / (1 - share) * parts$fish / parts$resource_at_preference_one
  params@species_params$interaction_resource[is_seal] <- preference
  given <- params@given_species_params
  given$interaction_resource[given$species == "Grey Seal"] <- preference
  params@given_species_params <- given
  params
}

# Share of the seals' food that comes from the resource.
seal_resource_share_now <- function(params) {
  parts <- seal_encounter_parts(params)
  from_resource <- parts$preference_now * parts$resource_at_preference_one
  from_resource / (from_resource + parts$fish)
}

# Settling can fail if the prey shift so far that adult seals cannot breed;
# then the seals are fed a quarter more and the settling is tried again.
settle <- function(params) {
  for (attempt in 1:6) {
    settled <- tryCatch(solve_steady(params), error = function(e) NULL)
    if (!is.null(settled)) return(settled)
    cat("  settling failed (seals could not breed); seals fed a quarter more and tried again\n")
    params <- scale_seal_search(params, 1.25)
  }
  stop("settling failed six times")
}

# Seals back to their number for the calibration years and fish back to their
# targets. The seal's recruitment limit is scaled with its numbers, or the
# next settling would undo the change.
seals_and_fish_to_targets <- function(params) {
  seal_scale <- seals_wanted_thousand / seals_in_thousands(params)
  params@species_params$R_max[is_seal] <- params@species_params$R_max[is_seal] * seal_scale
  params@initial_n["Grey Seal", ] <- params@initial_n["Grey Seal", ] * seal_scale
  quietly(matchBiomasses(params, species = fish))
}

# ---- Set prey size: about 20 g for every seal ----------------------------------

given <- params@given_species_params
given$temp_min <- params@species_params$temp_min   # kept here so they survive
given$temp_max <- params@species_params$temp_max   # therMizer rebuilding the table
# mizer describes prey size as a ratio of predator to prey weight; 225 kg is
# the seal weight at which that ratio gives the preferred prey.
seal_weight_over_prey_weight <- 225000 / seal_preferred_prey_g
params@species_params$interaction_resource[is_seal] <- 0
params@species_params$beta[is_seal]  <- seal_weight_over_prey_weight
params@species_params$sigma[is_seal] <- seal_prey_size_spread
given$interaction_resource[given$species == "Grey Seal"] <- 0
given$beta[given$species == "Grey Seal"]  <- seal_weight_over_prey_weight
given$sigma[given$species == "Grey Seal"] <- seal_prey_size_spread
params@given_species_params <- given
params <- quietly(setPredKernel(params))

# mizer's rule keeps prey a fixed fraction of the predator's weight, so a
# 30 kg juvenile would prefer prey of 3 g. The measured prey weights come from
# seals of all ages and give no sign of that, so every seal is given the same
# preferred prey size, with the same spread around it.
size_selection <- getPredKernel(params)          # predator species x predator size x prey size
preferred_prey_weight <- rep(seal_preferred_prey_g, length(params@w))
size_selection["Grey Seal", , ] <- exp(
  -outer(log(preferred_prey_weight), log(params@w_full),
         function(preferred, prey) (prey - preferred)^2) / (2 * seal_prey_size_spread^2))
params <- quietly(setPredKernel(params, pred_kernel = size_selection))

# ---- Set energy use: measured metabolism, largest size, starvation -------------

# The largest seal is an adult female (200 kg). At the male 300 kg, 1.7 x
# Kleiber needs about 2.7 t of fish a year, far above the 1.73 t per seal of
# Mohn & Bowen; at 200 kg the two agree. The maturity size (150 kg) is kept.
given <- params@given_species_params
for (column in intersect(c("w_max", "w_repro_max", "w_inf"), names(params@species_params))) {
  params@species_params[[column]][is_seal] <- seal_largest_weight_g
  if (column %in% names(given)) given[[column]][given$species == "Grey Seal"] <- seal_largest_weight_g
}
params@given_species_params <- given
params <- quietly(setReproduction(params))
# No seals above the largest size; the number of seals is kept.
seals_before <- seals_in_thousands(params)
seal_abundance <- params@initial_n["Grey Seal", ]
seal_abundance[params@w > seal_largest_weight_g] <- 0
params@initial_n["Grey Seal", ] <- seal_abundance
params@initial_n["Grey Seal", ] <- params@initial_n["Grey Seal", ] * seals_before /
  seals_in_thousands(params)

params <- add_starvation_mortality(add_seal_measured_metabolism(params))

# ---- Set the starting preferences ----------------------------------------------

# No food from outside the model: the resource takes its place below.
outside_food <- ext_encounter(params)
outside_food["Grey Seal", ] <- 0
ext_encounter(params) <- outside_food

# Preferences in proportion to the diet wanted (the largest is 1). The unnamed
# species split their share evenly to begin with.
preference <- params@interaction
preference["Grey Seal", names(diet_wanted)] <- diet_wanted / max(diet_wanted)
preference["Grey Seal", unnamed_species] <-
  unnamed_share_together / length(unnamed_species) / max(diet_wanted)
params <- quietly(setInteraction(params, interaction = preference))

# Every seal eating a quarter more than its metabolism needs.
for (step in 1:30) {
  params <- shape_seal_search_to_need(params)
  average_ratio <- mean(seal_food_over_need(params), na.rm = TRUE)
  if (abs(average_ratio / 1.25 - 1) < 0.03) break
  params <- scale_seal_search(params, min(3, max(1 / 3, 1.25 / average_ratio)))
}

# ---- Adjust preferences and search rate until diet and growth hold -------------

for (pass in 1:40) {
  eaten <- eaten_by_seals(params)
  share_now <- eaten / sum(eaten)
  largest_share_gap <- max(abs(share_now[names(diet_wanted)] - diet_wanted))
  growth_settled <- abs(seal_age_at_maturity_now(params) / seal_age_at_maturity - 1) < 0.05
  if (pass > 1 && growth_settled && largest_share_gap < 0.01) break

  # The preference for each named species moves towards its share of the diet.
  # The unnamed species all move by the same factor, so they keep one
  # preference between them. The largest preference is kept at 1; the search
  # rate carries the overall amount.
  preference_for_fish <- params@interaction["Grey Seal", fish]
  preference_for_fish[names(diet_wanted)] <- preference_for_fish[names(diet_wanted)] *
    (diet_wanted / pmax(share_now[names(diet_wanted)], 1e-12))^0.7
  preference_for_fish[unnamed_species] <- preference_for_fish[unnamed_species] *
    (unnamed_share_together / max(sum(share_now[unnamed_species]), 1e-12))^0.7
  preference <- params@interaction
  preference["Grey Seal", fish] <- preference_for_fish / max(preference_for_fish)
  params <- quietly(setInteraction(params, interaction = preference))

  # The search rate moves towards seals growing at the wanted rate: slower
  # growth than wanted needs more food, faster needs less.
  search_step <- min(1.5, max(0.67, (seal_age_at_maturity_now(params) / seal_age_at_maturity)^0.5))
  search_rate <- params@search_vol
  search_rate["Grey Seal", ] <- search_rate["Grey Seal", ] * search_step
  params <- setSearchVolume(params, search_vol = search_rate)
  params <- shape_seal_search_to_need(params)
  # Never let the seals go below 1.2 times their need: a seal that cannot
  # cover its needs dies, and one bad pass would remove them. This floor is
  # what ends up setting the amount seals eat. Growth to maturity at age 5
  # would need less food than the floor allows, so the adjustment runs all
  # its passes with seals at the floor, maturing at 3.3 years.
  for (step in 1:20) {
    food_over_need <- mean(seal_food_over_need(params), na.rm = TRUE)
    if (food_over_need >= 1.2) break
    params <- scale_seal_search(params, min(3, 1.25 / food_over_need))
  }

  params <- set_seal_resource_preference(params, seal_resource_share)

  params <- seals_and_fish_to_targets(settle(params))
  eaten <- eaten_by_seals(params)
  cat(sprintf("pass %2d: age at maturity %.1f years (wanted %.0f) | food / need %.2f | seals eat %5.1f kt of fish | sand lance %4.1f%%, cod %4.1f%%\n",
              pass, seal_age_at_maturity_now(params), seal_age_at_maturity,
              mean(seal_food_over_need(params), na.rm = TRUE), sum(eaten),
              100 * eaten["Sand Lance"] / sum(eaten), 100 * eaten["Atlantic Cod"] / sum(eaten)))
}
# Settle with the seals at their number and the fish at their targets.
for (pass in 1:5) params <- seals_and_fish_to_targets(settle(params))
params <- settle(params)
stopifnot(abs(seals_in_thousands(params) / seals_wanted_thousand - 1) < 0.05)

# ---- Restore each fish's reproduction level ------------------------------------

# While the seal was being adjusted it passed through states with far too many
# seals, and the settling answered by raising the reproductive efficiency of
# the fish they were eating, which never comes back down by itself. Each fish
# is therefore returned to the reproduction level it has in step 02's model.
# That recomputes its reproductive efficiency and recruitment limit for the
# state the model is in now, and does not move that state.
fish_community <- readRDS(need_file("FishMIP3a_ESS_mizer/output/fish_community.rds", "step 02"))
reproduction_level <- getReproductionLevel(fish_community)[fish]
biomass_before <- getBiomass(params)
params <- quietly(setBevertonHolt(params, reproduction_level = reproduction_level))
# A fish that would need a reproductive efficiency above 0.95 (it cannot be
# above 1) is given a lower reproduction level instead, just far enough to
# bring it back to 0.95. Dogfish sits close to that limit.
largest_allowed_erepro <- 0.95
erepro_with_no_limit <- params@species_params[fish, "erepro"] * (1 - reproduction_level)
adjusted_level <- pmin(reproduction_level, 1 - erepro_with_no_limit / largest_allowed_erepro)
if (any(adjusted_level < reproduction_level - 1e-12)) {
  changed <- fish[adjusted_level < reproduction_level - 1e-12]
  cat("reproduction level lowered to keep erepro at or below", largest_allowed_erepro, ":",
      paste(sprintf("%s %.2f -> %.2f", changed, reproduction_level[changed],
                    adjusted_level[changed]), collapse = "; "), "\n")
  params <- setBevertonHolt(params, reproduction_level = adjusted_level)
}
stopifnot(max(params@species_params[fish, "erepro"]) <= 1,
          max(abs(getBiomass(params) / biomass_before - 1)) < 1e-8)

# ---- Report and save ----------------------------------------------------------------

species_params <- params@species_params
biomass_ratio <- getBiomass(params)[fish] / species_params[fish, "biomass_observed"]
catch_modelled <- colSums(getYieldGear(params))[fish]
catch_observed <- species_params[fish, "yield_observed"]
has_catch <- !is.na(catch_observed) & catch_observed > 0
catch_ratio <- (catch_modelled / catch_observed)[has_catch]
eaten <- eaten_by_seals(params)

cat(sprintf("\ncalibrated with %.1f thousand seals: fish %.2f g/m2 | biomass within a factor of 2: %d of 19 | catch within a factor of 2: %d of %d\n",
            seals_in_thousands(params), sum(getBiomass(params)[fish]) / region_area_m2,
            sum(biomass_ratio > 0.5 & biomass_ratio < 2),
            sum(catch_ratio > 0.5 & catch_ratio < 2), length(catch_ratio)))
cat(sprintf("seals eat %.1f kt of fish a year, %.2f t per seal (Mohn & Bowen: 1.73)\n",
            sum(eaten), sum(eaten) / seals_in_thousands(params)))
cat(sprintf("share of the seals' food from the resource: %.1f%% (wanted %.0f%%)\n",
            100 * seal_resource_share_now(params), 100 * seal_resource_share))
cat("share of the fish eaten, percent: model (wanted), and the seal's preference\n")
for (species in names(diet_wanted)) {
  cat(sprintf("  %-20s %5.1f  (%4.1f)   %.3f\n", species, 100 * eaten[species] / sum(eaten),
              100 * diet_wanted[species], params@interaction["Grey Seal", species]))
}
cat(sprintf("  %-20s %5.1f  (%4.1f)   %.3f, the same for each\n", "unnamed species",
            100 * sum(eaten[unnamed_species]) / sum(eaten), 100 * unnamed_share_together,
            params@interaction["Grey Seal", unnamed_species[1]]))

# Mean weight of the individual fish eaten, against the weights measured in
# scats (Bowen & Harrison 1994).
seal_pred_rate <- quietly(getPredRate(params))["Grey Seal", fish_size_bins]
measured_prey_weight_g <- c("Atlantic Cod" = 201, "American Plaice" = 132,
                            "Yellowtail Flounder" = 89, "Silver Hake" = 66,
                            "Redfish Unseparated" = 32, "Sand Lance" = 15)
cat("mean weight of fish eaten, g: model (measured)\n")
for (species in names(measured_prey_weight_g)) {
  numbers_eaten <- seal_pred_rate * params@initial_n[species, ] * params@dw
  cat(sprintf("  %-20s %5.0f  (%d)\n", species,
              sum(numbers_eaten * params@w) / sum(numbers_eaten), measured_prey_weight_g[species]))
}
cat(sprintf("seal age at maturity size: %.1f years | food / metabolic need: %.2f to %.2f across sizes\n",
            seal_age_at_maturity_now(params), min(seal_food_over_need(params), na.rm = TRUE),
            max(seal_food_over_need(params), na.rm = TRUE)))

# The seal-driven mortality of mature skates must have come through the changes above.
stopifnot(inherits(params, "sealPredationOnSkates"))
saveRDS(list(params = params, diet_wanted = diet_wanted,
             temperature_by_year = with_seal$temperature_by_year,
             plankton_by_year = with_seal$plankton_by_year,
             time_in_layer = with_seal$time_in_layer, exposure = with_seal$exposure),
        "FishMIP3a_ESS_mizer/output/calibrated_model.rds")
