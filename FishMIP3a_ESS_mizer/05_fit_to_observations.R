# Step 05. Fit to observations
#
# The model from step 04 is calibrated to one period, 1978-1981. This step
# fits two small sets of values to the survey biomass and landings of
# 1970-2004, with 2005-2010 held back as a test.
#
#   A. Starting multipliers (16 values, one for each fish with a survey
#      series). The fishing effort before 1961 is not the effort of
#      1978-1981, so by 1961 the slow species (dogfish, skates, monkfish)
#      have moved away from the state they were calibrated at. Each species'
#      abundance in 1961 is multiplied by its multiplier, the same at every
#      size. This is what script 10 of the main pipeline does.
#
#   B. The seal's preference for pollock, witch flounder and longhorn sculpin
#      (3 values, each a factor on the preference from step 04). The scats
#      that set the seal's preferences were all collected on Sable Island;
#      seals feeding elsewhere on the shelf eat more pollock and other
#      gadoids (Bowen et al. 1993). These three are the fish for which the
#      surveys support a change. Here biomass is compared as change from each
#      series' own 1978-1981 mean, so a stock set above its survey in step 02
#      is judged on its trend; catch is compared as it is.
#
# In both fits the mismatch is the mean, over species, of the mean squared
# difference in log10 between model and data, for biomass and for catch. A
# penalty holds each value at "no change" unless the fit gains from moving
# it. B is fitted with A's multipliers in place.
#
# The fitted values are saved as small tables in FishMIP3a_ESS_mizer/fitted_values/,
# which are kept in the repository, so step 06 can be run without repeating
# this step.
#
# Reads   FishMIP3a_ESS_mizer/output/calibrated_model.rds (step 04)
#         FishMIP3a_ESS_mizer/inputs/survey_biomass.rds (survey biomass by year)
#         FishMIP3a_ESS_mizer/inputs/landings.rds (landings by year)
# Writes  FishMIP3a_ESS_mizer/fitted_values/start_multipliers.csv
#         FishMIP3a_ESS_mizer/fitted_values/seal_preference_factors.csv
# Prints  the mismatch before and after each fit, in the fitted and the
#         held-out years
#
# Run from the top folder of the repository (about 15 minutes on 12 cores):
#   Rscript FishMIP3a_ESS_mizer/05_fit_to_observations.R

suppressPackageStartupMessages({
  library(mizer); library(therMizer); library(dplyr); library(tidyr); library(optimParallel)
})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")
source("FishMIP3a_ESS_mizer/R/seal_energetics.R")
source("FishMIP3a_ESS_mizer/R/starvation_mortality.R")
source("FishMIP3a_ESS_mizer/R/seal_prey_switching.R")
source("FishMIP3a_ESS_mizer/R/seal_pup_survival.R")
source("FishMIP3a_ESS_mizer/R/run_model.R")

setup <- build_run_setup()
fitted_species <- setup$fitted_species

# ---- Load the observations -----------------------------------------------------

survey <- readRDS("FishMIP3a_ESS_mizer/inputs/survey_biomass.rds") |>
  transmute(Year = as.integer(Year), Species = as.character(Species), observed = Biomass) |>
  filter(observed > 0, Species %in% fitted_species) |>
  group_by(Species) |>
  mutate(observed_change = observed / mean(observed[Year %in% calibration_years])) |>
  ungroup() |> as.data.frame()
landings <- readRDS("FishMIP3a_ESS_mizer/inputs/landings.rds") |>
  pivot_longer(-Year, names_to = "Species", values_to = "observed") |>
  filter(!is.na(observed), observed > 0, Species %in% fitted_species) |> as.data.frame()

# Mean squared log10 difference between model and data, for each species.
# `modelled_by_year` is a matrix of years by species; `data` has columns Year,
# Species and observed.
error_by_species <- function(modelled_by_year, data) {
  data$modelled <- modelled_by_year[cbind(as.character(data$Year), data$Species)]
  data <- data[is.finite(data$modelled) & data$modelled > 0, ]
  tapply((log10(data$modelled) - log10(data$observed))^2, data$Species, mean)
}
# The same for biomass as change from each series' own mean over the
# calibration years.
trend_error_by_species <- function(biomass_by_year, data) {
  modelled <- biomass_by_year[cbind(as.character(data$Year), data$Species)]
  modelled_reference <- colMeans(biomass_by_year[as.character(calibration_years), ])[data$Species]
  tapply((log10(modelled / modelled_reference) - log10(data$observed_change))^2,
         data$Species, mean)
}
in_years <- function(data, years) data[data$Year %in% years, ]

# A cluster of R processes for the search, one for each value's gradient
# step, leaving one core free.
start_cluster <- function(number_of_values) {
  cluster <- makeCluster(min(2 * number_of_values + 1, detectCores() - 1), type = "FORK")
  setDefaultCluster(cluster)
  cluster
}

# The state in 1961 that both fits start from: fished, seals following the
# counts, the seal's preferences as in step 04. The spin-up is not repeated
# for each set of preference factors tried in fit B.
state_in_1961 <- spin_up_to_1961(setup, setup$model, fished = TRUE, pre_run_passes = 1)

# Biomass and catch by year for a model and a 1961 state, fished with seals
# following the counts.
run_for_fit <- function(model, start, run_to, include_last_year) {
  year_simulations <- run_from_1961(setup, model, start, fished = TRUE, seals = "counts",
                                    run_to = run_to)
  list(biomass = values_by_year(year_simulations, biomass_in, include_last_year),
       catch = values_by_year(year_simulations, catch_in, include_last_year))
}

# ---- A. Fit the starting multipliers -------------------------------------------

# Pollock and silver hake were set above their surveys in step 02, so their
# survey level is left out here; their catch is used.
survey_for_multipliers <- in_years(survey, fitted_years) |>
  filter(!Species %in% species_set_above_survey)
landings_for_multipliers <- in_years(landings, fitted_years)

# Mismatch with the series when the run starts from a set of multipliers
# (given as log10, so 1 means ten times).
multiplier_mismatch <- function(log10_multipliers) {
  start <- with_start_multipliers(state_in_1961, setNames(10^log10_multipliers, fitted_species))
  run <- tryCatch(run_for_fit(setup$model, start, run_to = max(fitted_years) + 1,
                              include_last_year = FALSE),
                  error = function(e) NULL)
  if (is.null(run)) return(1e6)         # a failed run counts as a very bad fit
  mean(c(error_by_species(run$biomass, survey_for_multipliers),
         error_by_species(run$catch, landings_for_multipliers)))
}
multiplier_objective <- function(log10_multipliers) {
  multiplier_mismatch(log10_multipliers) + start_multiplier_penalty * mean(log10_multipliers^2)
}

no_multipliers <- rep(0, length(fitted_species))
cluster <- start_cluster(length(fitted_species))
multiplier_fit <- optimParallel(par = no_multipliers, fn = multiplier_objective,
                                lower = -3, upper = 3, control = list(maxit = 40, factr = 1e8))
stopCluster(cluster)
start_multipliers <- setNames(10^multiplier_fit$par, fitted_species)
cat(sprintf("A. starting multipliers fitted to %d-%d: mismatch %.4f -> %.4f (with penalty %.4f) after %d evaluations\n",
            min(fitted_years), max(fitted_years), multiplier_mismatch(no_multipliers),
            multiplier_mismatch(multiplier_fit$par), multiplier_fit$value,
            multiplier_fit$counts[["function"]]))
print(round(start_multipliers, 2))
write.csv(data.frame(species = names(start_multipliers), multiplier = unname(start_multipliers)),
          "FishMIP3a_ESS_mizer/fitted_values/start_multipliers.csv", row.names = FALSE)

# ---- B. Fit the seal's preference for three fish -------------------------------

start_for_preference_fit <- with_start_multipliers(state_in_1961, start_multipliers)

# Biomass and catch by year, 1961-2010, for a set of preference factors.
run_with_factors <- function(factors) {
  run_for_fit(with_seal_preference_factors(setup$model, factors), start_for_preference_fit,
              run_to = 2010, include_last_year = TRUE)
}
# Biomass trend and catch errors averaged over species and the two kinds of data.
preference_mismatch <- function(run, years = fitted_years) {
  mean(c(trend_error_by_species(run$biomass, in_years(survey, years)),
         error_by_species(run$catch, in_years(landings, years))))
}
# The values the search works on (log10) as named factors.
factors_from <- function(log10_factors) {
  setNames(10^log10_factors, species_with_fitted_seal_preference)
}
preference_objective <- function(log10_factors) {
  run <- tryCatch(run_with_factors(factors_from(log10_factors)), error = function(e) NULL)
  if (is.null(run) || any(!is.finite(run$biomass))) return(1e3)
  preference_mismatch(run) + seal_preference_penalty * mean(log10_factors^2)
}

# The search starts from the values in settings.R, and each factor may range
# from a tenth to two hundred times.
search_start <- log10(unname(seal_preference_search_start[species_with_fitted_seal_preference]))
cluster <- start_cluster(length(search_start))
preference_fit <- optimParallel(par = search_start, fn = preference_objective,
                                lower = -1, upper = 2.3, control = list(maxit = 30, factr = 1e9))
stopCluster(cluster)
seal_preference_factors <- factors_from(preference_fit$par)

run_before <- run_with_factors(factors_from(rep(0, length(search_start))))
run_after <- run_with_factors(seal_preference_factors)
cat(sprintf("\nB. seal preferences fitted to %d-%d: mismatch %.4f -> %.4f (with penalty %.4f) after %d evaluations | held-out years %.4f -> %.4f\n",
            min(fitted_years), max(fitted_years), preference_mismatch(run_before),
            preference_mismatch(run_after), preference_fit$value,
            preference_fit$counts[["function"]],
            preference_mismatch(run_before, held_out_years),
            preference_mismatch(run_after, held_out_years)))
cat("factor on the seal's preference, and the preference that results (the largest preference is 1):\n")
print(signif(rbind(factor = seal_preference_factors,
                   preference = setup$model@interaction["Grey Seal", names(seal_preference_factors)] *
                     seal_preference_factors), 3))
write.csv(data.frame(species = names(seal_preference_factors),
                     factor = unname(seal_preference_factors)),
          "FishMIP3a_ESS_mizer/fitted_values/seal_preference_factors.csv", row.names = FALSE)
