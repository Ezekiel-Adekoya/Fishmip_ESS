# 9. Project the model with the dynamic seal, 1861-2010
#
# Takes the model calibrated in script 8 and the seal growth and harvest rates
# fitted in script 5, and runs them through the same years, effort, temperature
# and plankton as script 07.
#
#   1861-1961  spin-up, with seals held near their 1960 number
#   1961-1967  seals grow at their fitted rate
#   1967-1990  the same, less the fitted harvest
#   1991-2010  no harvest
#
# Nothing from script 10 is used: no starting multipliers, no extra cod
# mortality, no change in catchability after the moratorium. This run shows
# what the seal does on its own account.
#
# Prey switching (seal_prey_switching.R, after Smout et al. 2014) is on unless
# PREY_SWITCHING=0: the seal's preference for a prey falls as that prey becomes
# scarce and rises as it becomes common. It has no effect in the calibrated
# state.
#
# The seal's diet was measured in 1991-1993 and in 1993-1998
# (seal_diet_data.R), so the script reports the model's diet in those years
# against the measurements. Script 10 uses that to adjust the calibration.
# NO_SWITCHING_FOR names prey (separated by commas) the seal does not switch
# on, for example NO_SWITCHING_FOR="Atlantic Cod".
#
# SEAL_RATES_FROM names an earlier run file to take the seal's three fitted
# values from, instead of fitting them again.
#
# STARVATION=0 turns off starvation mortality for fish and seals.
#
# PUP_SURVIVAL sets what limits the seals. "crowding" (the default) is
# density-dependent mortality on pups: the share of pups surviving falls as
# more are born (seal_pup_survival.R). "rmax" is mizer's Beverton-Holt limit
# on recruits, as used before.
#
# For checks on how the model behaves in the long run:
#   YEARS_AFTER_2010=300  carries on after 2010 for that many years with
#                         temperature, plankton and fishing effort held at
#                         their 2001-2010 averages.
#   UNFISHED=1            no fishing in any year (the seal harvest stays).
#   RUN_FILE              name of the file written (default
#                         dynamic_seal_run.rds).
#
# Writes dynamic_seal_run.rds to the SC folder and prints the comparison with
# the seal counts, the Bowen & Harrison diet and the survey and catch series.

suppressPackageStartupMessages({
  library(mizer); library(therMizer); library(dplyr); library(tidyr)
})
source("Ess_Fishmip_data/Useful_functions.R")
source("dynamic_seal_trial/seal_prey_switching.R")
source("dynamic_seal_trial/seal_diet_data.R")
source("dynamic_seal_trial/seal_pup_survival.R")
source("dynamic_seal_trial/seal_energetics.R")      # used if the model was calibrated with it
source("dynamic_seal_trial/starvation_mortality.R")
quietly <- function(expression) suppressWarnings(suppressMessages(expression))
region_area_m2 <- 146360555008
work_folder <- Sys.getenv("SC")
multiplied_forage_species <- c("Atlantic Herring", "Sand Lance", "Capelin")
harvest_years <- 1967:1990
prey_without_switching <- trimws(strsplit(Sys.getenv("NO_SWITCHING_FOR", ""), ",")[[1]])
prey_switching_on <- Sys.getenv("PREY_SWITCHING", "1") != "0"
starvation_on <- Sys.getenv("STARVATION", "1") != "0"
pup_survival_mode <- Sys.getenv("PUP_SURVIVAL", "crowding")
stopifnot(pup_survival_mode %in% c("crowding", "rmax"))
years_after_2010 <- as.integer(Sys.getenv("YEARS_AFTER_2010", "0"))
unfished <- Sys.getenv("UNFISHED", "0") == "1"
last_year <- 2010 + years_after_2010
years_held_constant <- as.character(2001:2010)

first_build <- readRDS(file.path(work_folder, "seal_calibrated.rds"))   # forcing arrays
calibrated  <- readRDS(file.path(work_folder, "seal_on_bowen_diet.rds"))
demography  <- readRDS(file.path(work_folder, "seal_demography.rds"))$with_harvest
params <- calibrated$params
all_species <- as.character(params@species_params$species)
fish <- setdiff(all_species, "Grey Seal")
fitted_species <- setdiff(fish, multiplied_forage_species)
is_seal <- all_species == "Grey Seal"
fish_size_bins <- (length(params@w_full) - length(params@w) + 1):length(params@w_full)

seal_counts_table <- readRDS(
  "~/Desktop/Ez June 2026/ESS_Restructured/Ess_data/seal_abundance_digitised.RDS")
seal_counts <- setNames(seal_counts_table$scotian_mean, seal_counts_table$year)

effort_table <- read.csv("Ess_Fishmip_data/Effort_spin_1861_2010.csv", check.names = FALSE)
effort_by_year <- as.matrix(effort_table[, names(params@initial_effort)])
rownames(effort_by_year) <- effort_table$year

# After 2010 every year is given the 2001-2010 average of a forcing series.
carry_on_at_average <- function(by_year) {
  if (years_after_2010 == 0) return(by_year)
  average <- colMeans(by_year[years_held_constant, , drop = FALSE])
  later_years <- matrix(average, nrow = years_after_2010, ncol = ncol(by_year), byrow = TRUE,
                        dimnames = list(2011:last_year, colnames(by_year)))
  extended <- rbind(by_year, later_years)
  names(dimnames(extended)) <- names(dimnames(by_year))
  extended
}
effort_by_year <- carry_on_at_average(effort_by_year)
if (unfished) effort_by_year[] <- 0

seals_in_thousands <- function(abundance) sum(abundance["Grey Seal", ] * params@dw) / 1000

# ---- Time-varying temperature and plankton, as in script 07 ------------------

params_dynamic <- quietly(upgradeTherParams(
  params, ocean_temp = carry_on_at_average(first_build$tmat),
  n_pp_array = carry_on_at_average(first_build$u217),
  vertical_migration_array = first_build$vm, exposure_array = first_build$ex,
  aerobic_effect = TRUE, metabolism_effect = TRUE))
stopifnot(!anyNA(scaled_temp_effect(params_dynamic, 1861)),
          isTRUE(all.equal(params_dynamic@search_vol, params@search_vol)))

# Fish and seals that cannot cover their metabolism die of hunger
# (starvation_mortality.R), unless STARVATION=0. It has no effect in the
# calibrated state.
if (starvation_on) params_dynamic <- add_starvation_mortality(params_dynamic)

# The seal's preference shifts with prey availability, measured against the
# calibrated state, where the shift is nil.
if (prey_switching_on) {
  # SWITCHING_EXPONENT tries a value other than Smout et al.'s 1.5 (0 is fixed
  # shares; see seal_prey_switching.R), and SWITCHING_LARGEST_MULTIPLIER caps
  # how far a preference can rise above its calibrated value.
  # PREY_HALF_SATURATION switches to a Type III response for each prey, with
  # that half-saturation (a fraction of the calibrated availability).
  params_dynamic <- add_seal_prey_switching(
    params_dynamic, reference_n = params@initial_n,
    exponent = as.numeric(Sys.getenv("SWITCHING_EXPONENT", smout_switching_exponent)),
    no_switching_for = prey_without_switching,
    largest_multiplier = as.numeric(Sys.getenv("SWITCHING_LARGEST_MULTIPLIER", "Inf")),
    half_saturation = if (nzchar(Sys.getenv("PREY_HALF_SATURATION"))) {
      as.numeric(Sys.getenv("PREY_HALF_SATURATION"))
    })
}
# The seal's preference for each species given the abundances at one moment.
seal_preference_given <- function(abundance) {
  if (prey_switching_on) seal_preference_now(params_dynamic, abundance)["Grey Seal", ]
  else params@interaction["Grey Seal", ]
}

# The same model with another feeding response for the seal: the exponent and
# the half-saturation of the Type III response for each prey
# (seal_prey_switching.R). Prey named in NO_SWITCHING_FOR keep exponent 1.
with_feeding_response <- function(model, exponent, half_saturation) {
  switching <- model@other_params$other$seal_prey_switching
  switching$exponent <- ifelse(fish %in% prey_without_switching, 1, exponent)
  switching$half_saturation <- half_saturation
  model@other_params$other$seal_prey_switching <- switching
  model
}

# ---- Spin-up with few seals --------------------------------------------------

# Runs a model from 1861 to 1961 with seals held near their 1960 number, and
# returns the simulation and the state in 1961 with seals set to the 1961
# count. The spin-up depends on the seal's feeding response, so it is run
# again for every feeding response tried.
calibration_seals <- seals_in_thousands(params@initial_n)
spin_up_to_1961 <- function(model) {
  spin_up_params <- model
  spin_up_params@species_params$R_max[is_seal] <-
    params@species_params$R_max[is_seal] * seal_counts[["1960"]] / calibration_seals
  spin_up_params@initial_n["Grey Seal", ] <-
    params@initial_n["Grey Seal", ] * seal_counts[["1960"]] / calibration_seals
  simulation <- quietly(project(spin_up_params,
                                effort = effort_by_year[as.character(1861:1961), ],
                                progress_bar = FALSE))
  abundance <- simulation@n[dim(simulation@n)[1], , ]
  abundance["Grey Seal", ] <- abundance["Grey Seal", ] *
    seal_counts[["1961"]] / seals_in_thousands(abundance)
  list(simulation = simulation, abundance = abundance,
       resource = simulation@n_pp[dim(simulation@n_pp)[1], ])
}
state_in_1961 <- spin_up_to_1961(params_dynamic)

# ---- 1961-2010 with seal growth and harvest ----------------------------------

# The model with the seal's reproductive efficiency and its pup limit set.
# The pup limit is the capacity of the colony in pups born a year when
# PUP_SURVIVAL is "crowding", and the seal's R_max when it is "rmax".
with_seal_rates <- function(model, seal_erepro, seal_pup_limit) {
  model@species_params$erepro[is_seal] <- seal_erepro
  if (pup_survival_mode == "crowding") {
    add_seal_pup_crowding(model, capacity = seal_pup_limit)
  } else {
    model@species_params$R_max[is_seal] <- seal_pup_limit
    model
  }
}
# Share of the pups born in a year that join the population.
share_of_pups_recruited <- function(pups_born, seal_pup_limit) {
  if (pup_survival_mode == "crowding") seal_pup_survival(pups_born, seal_pup_limit)
  else seal_pup_limit / (pups_born + seal_pup_limit)
}

# One run from the 1961 state for a given seal reproductive efficiency,
# harvest rate and pup limit. Returns the three stretches of simulation.
# `run_to` is where the last stretch stops; the fits stop in 2010.
run_from_1961 <- function(seal_erepro, seal_harvest_rate, seal_pup_limit,
                          model = params_dynamic, start = state_in_1961, run_to = 2010) {
  growing_params <- with_seal_rates(model, seal_erepro, seal_pup_limit)
  stretches <- list(list(from = 1961, to = 1967, harvest = 0),
                    list(from = 1967, to = 1991, harvest = seal_harvest_rate),
                    list(from = 1991, to = run_to, harvest = 0))
  abundance <- start$abundance
  resource  <- start$resource
  stretch_simulations <- list()
  for (stretch in stretches) {
    stretch_params <- growing_params
    stretch_params@mu_b["Grey Seal", ] <- growing_params@mu_b["Grey Seal", ] + stretch$harvest
    stretch_params@initial_n[]    <- abundance
    stretch_params@initial_n_pp[] <- resource
    simulation <- quietly(project(
      stretch_params, effort = effort_by_year[as.character(stretch$from:stretch$to), ],
      progress_bar = FALSE))
    stretch_simulations[[length(stretch_simulations) + 1]] <- simulation
    abundance <- simulation@n[dim(simulation@n)[1], , ]
    resource  <- simulation@n_pp[dim(simulation@n_pp)[1], ]
  }
  stretch_simulations
}
# kt of each fish species the seals eat in a year, given the state that year.
fish_eaten_by_seals <- function(model, abundance, resource, year) {
  pred_rate <- quietly(getPredRate(model, n = abundance, n_pp = resource, t = year))[
    "Grey Seal", fish_size_bins]
  preference <- if (prey_switching_on) seal_preference_now(model, abundance)["Grey Seal", ]
                else params@interaction["Grey Seal", ]
  sapply(fish, function(species)
    sum(preference[species] * pred_rate * abundance[species, ] * params@w * params@dw)) / 1e9
}
seal_numbers_in <- function(stretch_simulations) {
  numbers <- unlist(lapply(stretch_simulations, function(simulation) {
    n <- getN(simulation)[, "Grey Seal"] / 1000
    n[-length(n)]
  }))
  last <- stretch_simulations[[length(stretch_simulations)]]
  c(numbers, tail(getN(last)[, "Grey Seal"] / 1000, 1))
}

# Pups born to each mature female seal in a year. A grey seal female bears at
# most one pup a year, and at Sable Island a female that has pupped has about
# an 85% chance of pupping the next year (den Heyer & Bowen 2017, DFO Res.
# Doc. 2017/054), so the model's figure must stay below 1. Mature females are
# taken as half the mature seals. "Births" are the pups produced before the
# seal's R_max acts on them (mizer's density-independent reproduction).
seal_maturity <- maturity(params)["Grey Seal", ]
seal_births_in <- function(model, abundance, resource, year) {
  mature_females <- sum(abundance["Grey Seal", ] * seal_maturity * params@dw) / 2
  births <- quietly(getRDI(model, n = abundance, n_pp = resource, t = year))[["Grey Seal"]]
  c(mature_females = mature_females, births = births)
}
# The same at the end of each stretch of a run (1967, 1991 and 2010).
births_per_female_in <- function(stretch_simulations) {
  sapply(stretch_simulations, function(simulation) {
    last <- dim(simulation@n)[1]
    pups <- seal_births_in(simulation@params, simulation@n[last, , ], simulation@n_pp[last, ],
                           as.numeric(dimnames(simulation@n)[[1]][last]))
    pups[["births"]] / pups[["mature_females"]]
  })
}

# The growth and harvest rates from script 5 were fitted with the seal on its
# own, fed at a fixed level. In the full model its food changes from year to
# year, so with those rates it does not follow the counts. With
# FIT_SEALS_IN_FULL_MODEL=1 the two rates are fitted again here, in the full
# model, to the counted numbers for 1961-2010.
#
# The counts level off after about 2000 while food per seal is still falling
# only slowly, so food alone does not stop the model seals. The third fitted
# value is the limit on the number of pups recruited each year (the seal's
# R_max): as the colony fills, each extra adult adds fewer surviving pups.
#
# The fit is to the counts themselves (thousands of seals), not their logs.
# On the log scale the many early years of few seals dominate and the
# levelling-off after 2000 carries almost no weight. SEAL_FIT_SCALE=log gives
# the log fit back.
seal_erepro <- demography[["erepro"]]
seal_harvest_rate <- demography[["harvest_rate"]]
seal_pup_limit <- demography[["R_max"]]
rates_are_for <- "rmax"          # which PUP_SURVIVAL the three values belong to
seal_fit_scale <- Sys.getenv("SEAL_FIT_SCALE", "natural")
if (nzchar(Sys.getenv("SEAL_RATES_FROM"))) {
  earlier_run <- readRDS(file.path(work_folder, Sys.getenv("SEAL_RATES_FROM")))
  seal_erepro <- earlier_run$seal_erepro
  seal_harvest_rate <- earlier_run$seal_harvest_rate
  seal_pup_limit <- earlier_run$seal_pup_limit
  if (!is.null(earlier_run$pup_survival_mode)) rates_are_for <- earlier_run$pup_survival_mode
}

# ---- Fit the seal's feeding response -----------------------------------------
#
# With FIT_FEEDING_RESPONSE=1 the exponent and the half-saturation of the
# Type III response are fitted, the same two values for every prey, to
#   - the cod survey, 1970-2004 (2005-2010 is held out), and
#   - the seal's measured diet in 1991-1993 and in 1993-1998.
# The seal's growth, harvest and R_max are held at the values above while
# this is done.
#
# By default only the cod survey is fitted and the diets are reported as a
# check, because the two pull opposite ways (handover section 36).
# FEEDING_FIT_TARGET=both fits the two together.
#
# The two mismatches are in different units, so each is divided by what it is
# in the plain model (no switching); with both targets the two are averaged.
# A value of 0.4 then reads "40% of the plain model's mismatch is left".
#   cod:  mean squared difference of log10 biomass, model against survey.
#   diet: mean squared difference of the square roots of the diet shares,
#         over the calibrated prey in both periods. Square roots stop sand
#         lance (60-80% of the diet) swamping the other prey, without giving
#         a prey at 1% the same weight as cod.
cod_survey <- readRDS("Ess_Fishmip_data/biomass_ts.RDS") |>
  filter(Species == "Atlantic Cod", Year %in% 1970:2004, Biomass > 0)
cod_and_diet_mismatch <- function(model) {
  stretch_simulations <- run_from_1961(seal_erepro, seal_harvest_rate, seal_pup_limit,
                                       model = model, start = spin_up_to_1961(model))
  cod_by_year <- unlist(lapply(stretch_simulations, function(simulation)
    getBiomass(simulation)[, "Atlantic Cod"]))
  cod_by_year <- cod_by_year[!duplicated(names(cod_by_year))]
  cod_mismatch <- mean((log10(cod_by_year[as.character(cod_survey$Year)]) -
                          log10(cod_survey$Biomass))^2)
  last_stretch <- stretch_simulations[[3]]          # 1991-2010
  diet_years <- sort(unique(unlist(seal_diet_years)))
  eaten_by_year <- t(sapply(diet_years, function(year)
    fish_eaten_by_seals(model, last_stretch@n[as.character(year), , ],
                        last_stretch@n_pp[as.character(year), ], year)))
  rownames(eaten_by_year) <- diet_years
  model_share <- t(sapply(seal_diet_years, function(period_years) {
    eaten_in_period <- colSums(eaten_by_year[as.character(period_years), ])
    eaten_in_period / sum(eaten_in_period)
  }))[, colnames(seal_diet_share)]
  diet_mismatch <- mean((sqrt(model_share) - sqrt(seal_diet_share))^2, na.rm = TRUE)
  c(cod = cod_mismatch, diet = diet_mismatch)
}
fitted_exponent <- NA
fitted_half_saturation <- NA
if (Sys.getenv("FIT_FEEDING_RESPONSE", "0") == "1") {
  stopifnot(prey_switching_on)
  feeding_fit_target <- Sys.getenv("FEEDING_FIT_TARGET", "cod")
  stopifnot(feeding_fit_target %in% c("cod", "both"))
  plain_mismatch <- cod_and_diet_mismatch(with_feeding_response(params_dynamic, 1, NULL))
  combined_mismatch <- function(exponent, half_saturation) {
    parts <- tryCatch(
      cod_and_diet_mismatch(with_feeding_response(params_dynamic, exponent, half_saturation)),
      error = function(e) c(cod = NA, diet = NA))
    if (anyNA(parts) || any(!is.finite(parts))) return(c(combined = 1e6, parts))
    left <- parts / plain_mismatch
    c(combined = if (feeding_fit_target == "cod") left[["cod"]] else mean(left), parts)
  }
  # A coarse grid first, to see the whole surface and to pick a start.
  grid <- expand.grid(exponent = c(1.5, 2, 3, 4), half_saturation = c(0.05, 0.1, 0.2, 0.4, 0.8))
  grid <- cbind(grid, t(mapply(combined_mismatch, grid$exponent, grid$half_saturation)))
  cat(sprintf("plain model (no switching): cod mismatch %.4f | diet mismatch %.5f
",
              plain_mismatch[["cod"]], plain_mismatch[["diet"]]))
  cat(sprintf("fitting to: %s. Mismatch left, as a fraction of the plain model's (fitted | cod | diet):\n",
              if (feeding_fit_target == "cod") "the cod survey" else "the cod survey and the diets"))
  for (row in seq_len(nrow(grid))) {
    cat(sprintf("  exponent %.1f, half-saturation %.2f: %.2f | %.2f | %.2f\n",
                grid$exponent[row], grid$half_saturation[row], grid$combined[row],
                grid$cod[row] / plain_mismatch[["cod"]], grid$diet[row] / plain_mismatch[["diet"]]))
  }
  best_on_grid <- grid[which.min(grid$combined), ]
  # Then a search from the best grid point. The exponent is kept above 1 and
  # the half-saturation above 0 by searching on log(exponent - 1) and
  # log(half-saturation).
  feeding_fit <- optim(
    c(log(best_on_grid$exponent - 1), log(best_on_grid$half_saturation)),
    function(values) combined_mismatch(1 + exp(values[1]), exp(values[2]))[["combined"]],
    control = list(maxit = 80, reltol = 1e-4))
  fitted_exponent <- 1 + exp(feeding_fit$par[1])
  fitted_half_saturation <- exp(feeding_fit$par[2])
  fitted_parts <- combined_mismatch(fitted_exponent, fitted_half_saturation)
  cat(sprintf("fitted feeding response: exponent %.2f, half-saturation %.3f of calibrated availability | mismatch left %.2f (cod %.2f, diet %.2f)\n",
              fitted_exponent, fitted_half_saturation, fitted_parts[["combined"]],
              fitted_parts[["cod"]] / plain_mismatch[["cod"]],
              fitted_parts[["diet"]] / plain_mismatch[["diet"]]))
  params_dynamic <- with_feeding_response(params_dynamic, fitted_exponent, fitted_half_saturation)
  state_in_1961 <- spin_up_to_1961(params_dynamic)
}

# Values fitted under R_max need translating before they are used with pup
# crowding. Reproductive efficiency then covers births only, so it is divided
# by the survival of pups when few are born. The capacity has no counterpart
# and starts from a guess of 80 thousand pups a year, to be fitted: the model
# has about 77 thousand born in 2010, when the counts were levelling off.
if (pup_survival_mode == "crowding" && rates_are_for == "rmax") {
  seal_erepro <- seal_erepro / seal_pup_survival_when_few
  seal_pup_limit <- 8e4
}
stopifnot(pup_survival_mode == "crowding" || rates_are_for == "rmax")

if (Sys.getenv("FIT_SEALS_IN_FULL_MODEL", "0") == "1") {
  count_years <- as.character(1961:2010)
  mismatch_with_counts <- function(values) {
    stretch_simulations <- tryCatch(run_from_1961(exp(values[1]), max(values[2], 0),
                                                  exp(values[3])),
                                    error = function(e) NULL)
    if (is.null(stretch_simulations)) return(1e6)
    numbers <- seal_numbers_in(stretch_simulations)
    if (any(!is.finite(numbers)) || any(numbers <= 0)) return(1e6)
    # No more than one pup a year for each mature female.
    pups_over_one <- pmax(births_per_female_in(stretch_simulations) - 1, 0)
    mismatch <- if (seal_fit_scale == "log") {
      sum((log(numbers[count_years]) - log(seal_counts[count_years]))^2)
    } else {
      # divided by the mean count squared, so the size is comparable to the log fit
      sum((numbers[count_years] - seal_counts[count_years])^2) /
        mean(seal_counts[count_years])^2
    }
    mismatch + 1e3 * sum(pups_over_one^2) + if (values[2] < 0) 1e3 * values[2]^2 else 0
  }
  # Two starting points for the pup limit, since a limit set far too high
  # has no effect and gives the fit nothing to follow.
  # Under pup crowding the second start is a colony half as large again.
  fits <- lapply(if (pup_survival_mode == "crowding") c(1, 1.5) else c(1, 0.1),
                 function(pup_limit_start_factor)
    optim(c(log(seal_erepro), seal_harvest_rate, log(seal_pup_limit * pup_limit_start_factor)),
          mismatch_with_counts, control = list(maxit = 300, reltol = 1e-5)))
  fit <- fits[[which.min(sapply(fits, function(one_fit) one_fit$value))]]
  cat(sprintf("seal rates fitted in the full model (%s scale): erepro %.4f -> %.4f | harvest rate %.3f -> %.3f per year | pup limit %.3g -> %.3g | mismatch %.4f (other start %.4f)\n",
              seal_fit_scale, seal_erepro, exp(fit$par[1]), seal_harvest_rate,
              max(fit$par[2], 0), seal_pup_limit, exp(fit$par[3]), fit$value,
              max(sapply(fits, function(one_fit) one_fit$value))))
  seal_erepro <- exp(fit$par[1])
  seal_harvest_rate <- max(fit$par[2], 0)
  seal_pup_limit <- exp(fit$par[3])
}
simulations <- c(list(state_in_1961$simulation),
                 run_from_1961(seal_erepro, seal_harvest_rate, seal_pup_limit,
                               run_to = last_year))
growing_params <- with_seal_rates(params_dynamic, seal_erepro, seal_pup_limit)

# Join the stretches. The last year of one is the first of the next.
join_stretches <- function(per_simulation) {
  parts <- lapply(seq_along(simulations), function(i) {
    values <- per_simulation(simulations[[i]])
    if (i < length(simulations)) values[-nrow(values), , drop = FALSE] else values
  })
  do.call(rbind, parts)
}
biomass <- join_stretches(getBiomass)
catch   <- join_stretches(function(s) apply(getYieldGear(s), c(1, 3), sum))[, fish]
years <- as.integer(rownames(biomass))
state_in <- function(year) {
  for (simulation in rev(simulations)) {
    if (as.character(year) %in% dimnames(simulation@n)[[1]]) {
      return(list(n = simulation@n[as.character(year), , ],
                  n_pp = simulation@n_pp[as.character(year), ]))
    }
  }
}
seal_numbers <- sapply(years, function(year) seals_in_thousands(state_in(year)$n))
names(seal_numbers) <- years
count_years <- as.character(1961:2010)
cat(sprintf("seals against counts, 1961-2010: log RMSE %.3f | RMSE %.1f thousand\n",
            sqrt(mean((log(seal_numbers[count_years]) - log(seal_counts[count_years]))^2)),
            sqrt(mean((seal_numbers[count_years] - seal_counts[count_years])^2))))

# What the seals eat each year, kt by species, and the mortality they cause.
seal_pred_rate_in <- function(year) {
  state <- state_in(year)
  quietly(getPredRate(growing_params, n = state$n, n_pp = state$n_pp, t = year))[
    "Grey Seal", fish_size_bins]
}
eaten <- t(sapply(years, function(year) {
  state <- state_in(year)
  fish_eaten_by_seals(growing_params, state$n, state$n_pp, year)
}))
rownames(eaten) <- years
seal_mortality_on <- function(species, year, sizes) {
  state <- state_in(year); pred_rate <- seal_pred_rate_in(year)
  weights <- state$n[species, sizes] * params@w[sizes] * params@dw[sizes]
  sum(seal_preference_given(state$n)[species] * pred_rate[sizes] * weights) / sum(weights)
}
# The seal's diet in each period the diet was measured in.
model_diet_share <- t(sapply(seal_diet_years, function(period_years) {
  eaten_in_period <- colSums(eaten[as.character(period_years), ])
  eaten_in_period / sum(eaten_in_period)
}))

saveRDS(list(biomass = biomass, catch = catch, seal_numbers = seal_numbers,
             eaten = eaten, demography = demography,
             seal_erepro = seal_erepro, seal_harvest_rate = seal_harvest_rate,
             seal_pup_limit = seal_pup_limit, pup_survival_mode = pup_survival_mode,
             starvation_on = starvation_on,
             unfished = unfished, years_after_2010 = years_after_2010,
             prey_switching_on = prey_switching_on,
             prey_without_switching = prey_without_switching,
             switching_exponent = if (is.na(fitted_exponent))
               as.numeric(Sys.getenv("SWITCHING_EXPONENT", smout_switching_exponent)) else fitted_exponent,
             prey_half_saturation = if (is.na(fitted_half_saturation))
               as.numeric(Sys.getenv("PREY_HALF_SATURATION", NA)) else fitted_half_saturation,
             model_diet_share = model_diet_share, measured_diet_share = seal_diet_share),
        file.path(work_folder, Sys.getenv("RUN_FILE", "dynamic_seal_run.rds")))

# ---- Report ------------------------------------------------------------------

cod_juvenile_sizes <- params@w >= 20 & params@w <= 1000
all_sizes <- params@w > 0
cat("\nyear | seals model / count (thousand) | fish eaten kt | t per seal | sand lance %, cod % | sand lance kt | seal mortality: sand lance, cod 20-1000 g | 16 species g/m2\n")
for (year in c(1961, 1970, 1980, 1990, 1995, 2000, 2005, 2010)) {
  y <- as.character(year)
  cat(sprintf("%d | %5.0f / %3.0f | %6.1f | %.2f | %4.1f, %4.1f | %6.0f | %.3f, %.3f | %.2f\n",
              year, seal_numbers[y], seal_counts[y], sum(eaten[y, ]),
              sum(eaten[y, ]) / seal_numbers[y],
              100 * eaten[y, "Sand Lance"] / sum(eaten[y, ]),
              100 * eaten[y, "Atlantic Cod"] / sum(eaten[y, ]),
              biomass[y, "Sand Lance"] / 1e9,
              seal_mortality_on("Sand Lance", year, all_sizes),
              seal_mortality_on("Atlantic Cod", year, cod_juvenile_sizes),
              sum(biomass[y, fitted_species]) / region_area_m2))
}

cat("\nyear | mature females (thousand) | pups born (thousand) | pups per mature female | pups recruited (thousand) | share of pups recruited\n")
for (year in c(1961, 1970, 1980, 1990, 1995, 2000, 2005, 2010,
               if (years_after_2010 > 0) c(2010 + round(years_after_2010 / 3), last_year))) {
  state <- state_in(year)
  pups <- seal_births_in(growing_params, state$n, state$n_pp, year)
  recruits <- pups[["births"]] * share_of_pups_recruited(pups[["births"]], seal_pup_limit)
  cat(sprintf("%d | %6.1f | %6.1f | %.2f | %6.1f | %.2f\n", year,
              pups[["mature_females"]] / 1000, pups[["births"]] / 1000,
              pups[["births"]] / pups[["mature_females"]], recruits / 1000,
              recruits / pups[["births"]]))
}
cat(sprintf("\nprey switching: %s%s\n", if (prey_switching_on) "on" else "off",
            if (prey_switching_on && length(prey_without_switching) > 0)
              paste0(", but not for ", paste(prey_without_switching, collapse = ", ")) else ""))
cat("seal diet, percent of fish eaten: model (measured)\n")
cat(sprintf("  %-20s %-16s %-16s\n", "", rownames(seal_diet_share)[1], rownames(seal_diet_share)[2]))
for (species in colnames(seal_diet_share)) {
  cat(sprintf("  %-20s %5.1f (%4.1f)     %5.1f (%4.1f)\n", species,
              100 * model_diet_share[1, species], 100 * seal_diet_share[1, species],
              100 * model_diet_share[2, species], 100 * seal_diet_share[2, species]))
}
cat(sprintf("  mean absolute gap over the named species: %.1f and %.1f percent of the diet\n",
            100 * mean(abs(model_diet_share[1, colnames(seal_diet_share)] - seal_diet_share[1, ]), na.rm = TRUE),
            100 * mean(abs(model_diet_share[2, colnames(seal_diet_share)] - seal_diet_share[2, ]), na.rm = TRUE)))
cat("seal preference for cod, relative to the calibrated state:",
    paste(sprintf("%d %.2f", c(1980, 1990, 2000, 2010),
                  sapply(c(1980, 1990, 2000, 2010), function(year)
                    seal_preference_given(state_in(year)$n)["Atlantic Cod"] /
                      params@interaction["Grey Seal", "Atlantic Cod"])), collapse = " | "), "\n")

observed_biomass <- readRDS("Ess_Fishmip_data/biomass_ts.RDS") |>
  transmute(Year = as.integer(Year), Species = as.character(Species), observed = Biomass) |>
  filter(observed > 0, Species %in% fitted_species)
observed_catch <- readRDS("Ess_Fishmip_data/new_NAFO_4VW_Catches.RDS") |>
  pivot_longer(-Year, names_to = "Species", values_to = "observed") |>
  filter(!is.na(observed), observed > 0, Species %in% fitted_species)
skill_line <- function(modelled_matrix, observed_table, period) {
  rows <- observed_table[observed_table$Year %in% period, ]
  rows$modelled <- modelled_matrix[cbind(as.character(rows$Year), rows$Species)]
  per_species <- rows |> filter(is.finite(modelled), modelled > 0) |>
    group_by(Species) |> filter(n() >= 4) |>
    summarise(bias = median(log10(modelled / observed)),
              correlation = suppressWarnings(cor(log(modelled), log(observed))),
              rmse = sqrt(mean((log10(modelled) - log10(observed))^2)), .groups = "drop")
  sprintf("bias x%.2f | within 2x %2d/%2d | median r %+.2f | median RMSE %.2f",
          10^median(per_species$bias), sum(abs(per_species$bias) < log10(2)),
          nrow(per_species), median(per_species$correlation, na.rm = TRUE),
          median(per_species$rmse))
}
cat("\ndynamic seal run against data, 16 species; bias is modelled/observed\n")
for (period in list(1970:2004, 2005:2010)) {
  cat(sprintf("  biomass %d-%d: %s\n", min(period), max(period),
              skill_line(biomass, observed_biomass, period)))
  cat(sprintf("  catch   %d-%d: %s\n", min(period), max(period),
              skill_line(catch, observed_catch, period)))
}
cat("\nbiomass in 1994-2004 relative to 1978-1981: model (observed)\n")
all_observed <- readRDS("Ess_Fishmip_data/biomass_ts.RDS")
for (species in c("Atlantic Cod", "Haddock", "American Plaice", "Silver Hake",
                  "Redfish Unseparated", "Winter Skate", "Thorny Skate", "Sand Lance")) {
  rows <- all_observed[all_observed$Species == species, ]
  cat(sprintf("  %-20s %5.2f  (%.2f)\n", species,
              mean(biomass[as.character(1994:2004), species]) /
                mean(biomass[as.character(1978:1981), species]),
              mean(rows$Biomass[rows$Year %in% 1994:2004]) /
                mean(rows$Biomass[rows$Year %in% 1978:1981])))
}
