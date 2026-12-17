# Load the calibrated model and run it
#
# The shortest way in for someone picking the model up. It loads the
# calibrated model (output/calibrated_model.rds, kept in the repository, so
# steps 00a to 05 need not be run first), runs the historical simulation for
# 1861-2010, and prints a few numbers to check against.
#
# The model is calibrated once. To run it over more years, give
# build_run_setup() the temperature and plankton for the years after 2010
# (see the top of that function in R/run_model.R and the README).
#
# Run the model with build_run_setup() and run_model(), as here. A plain
# project() on the parameters leaves out three things that R/run_model.R
# does: it sets seal numbers from the counts every year, changes the
# catchability of four species from 1993, and fishes the skates at a fixed
# rate in 1994-2004.
#
# Run from the top folder of the repository (about two minutes):
#   Rscript FishMIP3a_ESS_mizer/load_and_run.R

suppressPackageStartupMessages({library(mizer); library(therMizer)})
source("FishMIP3a_ESS_mizer/settings.R")
# The model's additions to mizer. These must be sourced before the model is
# loaded or run.
for (file in c("helpers", "seal_energetics", "starvation_mortality", "seal_predation_on_skates",
               "seal_prey_switching", "seal_pup_survival", "run_model")) {
  source(file.path("FishMIP3a_ESS_mizer/R", paste0(file, ".R")))
}

# The calibrated model with its forcing, effort and seal counts.
setup <- build_run_setup()
fitted <- read.csv("FishMIP3a_ESS_mizer/fitted_values/seal_preference_factors.csv")
seal_preference_factors <- setNames(fitted$factor, fitted$species)

# The historical simulation. For the other three, change `fished` to FALSE
# (and `pre_run_passes` to 5) or `seals` to "held at 1961".
run <- run_model(setup, fished = TRUE, seals = "counts", pre_run_passes = 1,
                 seal_preference_factors = seal_preference_factors)

# Biomass (g) and catch (g a year) by year and species are in run$biomass
# and run$catch; see the end of R/run_model.R for the rest.
biomass_kt <- run$biomass / 1e9
cat("biomass, kt (expected: cod 1090, 551, 99 | haddock 115, 121, 199 | sand lance 2019, 5062, 6900):\n")
print(round(biomass_kt[c("1961", "1985", "2010"), c("Atlantic Cod", "Haddock", "Sand Lance")]))
cat(sprintf("seals feeding in the region in 2010: %.0f thousand, eating %.0f kt of fish (expected: 174 and 306)\n",
            run$seal_numbers[["2010"]], sum(run$eaten["2010", ])))
