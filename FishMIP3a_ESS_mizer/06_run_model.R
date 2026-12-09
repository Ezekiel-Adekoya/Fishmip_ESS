# Step 06. Run the model, 1861-2010
#
# Four runs, crossing fishing with seal recovery:
#
#                          seals follow observed counts   seals held at their 1961 number
#   effort forcing         the historical run          no seal recovery
#   no fishing             no fishing                  no fishing, no seal recovery
#
# Seals were few in 1961 because they had been hunted, so "held at 1961" is
# "no seal recovery", not a natural state.
#
# Each run goes from 1861 to 2010 on the temperature, plankton and (if
# fished) effort forcing, the period of the FishMIP 3a protocol
# (Ortega-Cisneros et al. 2025: obsclim with histsoc and nat). The first two rows of the table are the
# protocol's runs with and without fishing; the seal column is extra.
#
# The historical run is the one compared with the surveys and landings
# (step 07). It uses both sets of fitted values from step 05. The starting
# multipliers describe the fished stock in 1961, so the unfished runs do not
# use them; instead they go through 1861-1961 up to five times first, so that
# they start from the state that no fishing gives.
#
# Reads   FishMIP3a_ESS_mizer/output/calibrated_model.rds (step 04)
#         FishMIP3a_ESS_mizer/fitted_values/*.csv (step 05; kept in the repository)
# Writes  FishMIP3a_ESS_mizer/output/four_runs.rds: the four simulations. For
#         each: biomass and catch by species and year (1861-2010), and from
#         1961 seal numbers, fish eaten by seals, and abundance and fishing
#         mortality at size. Kept in the repository.
# Prints  for each run: seals, fish eaten, cod, and any species lost
#
# Run from the top folder of the repository (about two minutes on 4 cores):
#   Rscript FishMIP3a_ESS_mizer/06_run_model.R

suppressPackageStartupMessages({library(mizer); library(therMizer); library(parallel)})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")
source("FishMIP3a_ESS_mizer/R/seal_energetics.R")
source("FishMIP3a_ESS_mizer/R/starvation_mortality.R")
source("FishMIP3a_ESS_mizer/R/seal_prey_switching.R")
source("FishMIP3a_ESS_mizer/R/seal_pup_survival.R")
source("FishMIP3a_ESS_mizer/R/run_model.R")

setup <- build_run_setup()

# A two-column table of fitted values as a named vector.
read_fitted_values <- function(file) {
  table <- read.csv(need_file(file.path("FishMIP3a_ESS_mizer/fitted_values", file), "step 05"))
  setNames(table[[2]], table[[1]])
}
start_multipliers <- read_fitted_values("start_multipliers.csv")
seal_preference_factors <- read_fitted_values("seal_preference_factors.csv")

runs_wanted <- list(
  "Fished, seals follow observed counts"     = list(fished = TRUE,  seals = "counts"),
  "Fished, seals held at 1961"        = list(fished = TRUE,  seals = "held at 1961"),
  "No fishing, seals follow observed counts" = list(fished = FALSE, seals = "counts"),
  "No fishing, seals held at 1961"    = list(fished = FALSE, seals = "held at 1961"))

four_runs <- mclapply(runs_wanted, function(wanted) {
  run_model(setup, fished = wanted$fished, seals = wanted$seals,
            pre_run_passes = if (wanted$fished) 1 else 5,
            seal_preference_factors = seal_preference_factors,
            start_multipliers = if (wanted$fished) start_multipliers else NULL)
}, mc.cores = min(4, detectCores()))
failed <- sapply(four_runs, inherits, "try-error")
if (any(failed)) stop("these runs failed: ", paste(names(four_runs)[failed], collapse = "; "))

saveRDS(four_runs, "FishMIP3a_ESS_mizer/output/four_runs.rds")

# ---- Report --------------------------------------------------------------------------

for (run_name in names(four_runs)) {
  run <- four_runs[[run_name]]
  kt <- run$biomass[, setup$fish] / 1e9
  # Species below the "lost" fraction of their own biomass in 1961.
  lost_by <- function(year) {
    lost <- setup$fish[kt[year, ] < lost_below_fraction_of_1961 * kt["1961", ]]
    if (length(lost) == 0) "none" else paste(lost, collapse = ", ")
  }
  cat(sprintf("\n%s\n", run_name))
  cat(sprintf("  seals feeding in the region in 2010: %.0f thousand, eating %.0f kt of fish | food over metabolic need in %s: %s\n",
              run$seal_numbers[["2010"]], sum(run$eaten["2010", ]),
              paste(names(run$seal_food_over_need), collapse = ", "),
              paste(sprintf("%.2f", run$seal_food_over_need), collapse = ", ")))
  cat(sprintf("  cod, kt: 1961 %.0f | 1985 %.0f | 2010 %.0f\n", kt["1961", "Atlantic Cod"],
              kt["1985", "Atlantic Cod"], kt["2010", "Atlantic Cod"]))
  cat(sprintf("  species lost by 2010: %s\n", lost_by("2010")))
}
