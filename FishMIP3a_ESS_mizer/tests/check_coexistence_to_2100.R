# Test. Check coexistence to 2100
#
# Not part of the FishMIP 3a runs, which stop at 2010. This test asks one
# question: if conditions stayed as they were in 2001-2010, would the seals
# and every fish species persist together?
#
# It repeats the four runs of step 06 and carries each on from 2010 to 2100
# with temperature, plankton and effort forcing held at their 2001-2010
# averages, and seals at the average of their last eight counts. It is a
# check on the model, not a projection.
#
# Passes if no species falls below 1% of its 1961 biomass in any run.
#
# Reads   FishMIP3a_ESS_mizer/output/calibrated_model.rds (step 04)
#         FishMIP3a_ESS_mizer/fitted_values/*.csv (step 05)
# Writes  FishMIP3a_ESS_mizer/tests/coexistence_to_2100.png
# Prints  for each run: cod, any species lost, and how settled the run is
#
# Run from the top folder of the repository (about four minutes on 4 cores):
#   Rscript FishMIP3a_ESS_mizer/tests/check_coexistence_to_2100.R

suppressPackageStartupMessages({
  library(mizer); library(therMizer); library(parallel)
  library(dplyr); library(tidyr); library(ggplot2)
})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")
source("FishMIP3a_ESS_mizer/R/seal_energetics.R")
source("FishMIP3a_ESS_mizer/R/starvation_mortality.R")
source("FishMIP3a_ESS_mizer/R/seal_prey_switching.R")
source("FishMIP3a_ESS_mizer/R/seal_pup_survival.R")
source("FishMIP3a_ESS_mizer/R/run_model.R")

# Carry the runs on for 90 years after 2010. This replaces the value in
# settings.R for this script only.
years_after_2010 <- 90
setup <- build_run_setup()

# A two-column table of fitted values as a named vector.
read_fitted_values <- function(file) {
  table <- read.csv(need_file(file.path("FishMIP3a_ESS_mizer/fitted_values", file), "step 05"))
  setNames(table[[2]], table[[1]])
}
start_multipliers <- read_fitted_values("start_multipliers.csv")
seal_preference_factors <- read_fitted_values("seal_preference_factors.csv")

# ---- Run the four simulations to 2100 ------------------------------------------------

runs_wanted <- list(
  "Fished, seals follow observed counts"     = list(fished = TRUE,  seals = "counts"),
  "Fished, seals held at 1961"          = list(fished = TRUE,  seals = "held at 1961"),
  "No fishing, seals follow observed counts" = list(fished = FALSE, seals = "counts"),
  "No fishing, seals held at 1961"      = list(fished = FALSE, seals = "held at 1961"))
four_runs <- mclapply(runs_wanted, function(wanted) {
  run_model(setup, fished = wanted$fished, seals = wanted$seals,
            pre_run_passes = if (wanted$fished) 1 else 5,
            seal_preference_factors = seal_preference_factors,
            start_multipliers = if (wanted$fished) start_multipliers else NULL)
}, mc.cores = min(4, detectCores()))
failed <- sapply(four_runs, inherits, "try-error")
if (any(failed)) stop("these runs failed: ", paste(names(four_runs)[failed], collapse = "; "))

# ---- Check that every species persists -----------------------------------------------

last_year <- as.character(setup$last_year)
twenty_years_before <- as.character(setup$last_year - 20)
species_lost <- character(0)
for (run_name in names(four_runs)) {
  kt <- four_runs[[run_name]]$biomass[, setup$fish] / 1e9
  lost <- setup$fish[kt[last_year, ] < lost_below_fraction_of_1961 * kt["1961", ]]
  species_lost <- c(species_lost, lost)
  # How far from settled the run is at its end: the largest change in any
  # stock above 1 kt over its last 20 years.
  change <- abs(kt[last_year, ] / kt[twenty_years_before, ] - 1)[kt[last_year, ] > 1]
  cat(sprintf("%-36s cod 2010 %4.0f kt, %s %4.0f kt | lost by %s: %s | largest change over the last 20 years: %.0f%%\n",
              run_name, kt["2010", "Atlantic Cod"], last_year, kt[last_year, "Atlantic Cod"],
              last_year, if (length(lost) == 0) "none" else paste(lost, collapse = ", "),
              100 * max(change)))
}

# ---- Plot ---------------------------------------------------------------------------

run_colours <- setNames(c("#d7301f", "#fdae6b", "#08519c", "#6baed6"), names(four_runs))
biomass_long <- bind_rows(lapply(names(four_runs), function(run_name) {
  run <- four_runs[[run_name]]
  table <- as.data.frame(run$biomass / 1e9)
  table$year <- as.integer(rownames(run$biomass))
  table$`Grey Seal` <- run$seal_numbers[as.character(table$year)]    # set from 1961
  pivot_longer(table, -year, names_to = "species", values_to = "kt") |>
    mutate(run = factor(run_name, levels = names(four_runs)))
}))
figure <- ggplot(filter(biomass_long, year >= 1961, !is.na(kt)), aes(year, kt, colour = run)) +
  geom_line(linewidth = 0.5) +
  geom_vline(xintercept = 2010, linetype = "dashed", colour = "grey50") +
  facet_wrap(~species, scales = "free_y", ncol = 5) +
  scale_colour_manual(values = run_colours, name = NULL) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(title = "Test: coexistence to 2100 (2001-2010 conditions held after the dashed line; not a projection)",
       x = NULL, y = "Biomass (kt); grey seals in thousands feeding in the region") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave("FishMIP3a_ESS_mizer/tests/coexistence_to_2100.png", figure, width = 13, height = 9, dpi = 130)

if (length(species_lost) > 0) {
  stop("TEST FAILED: lost by ", last_year, ": ", paste(unique(species_lost), collapse = ", "))
}
cat("TEST PASSED: no species lost by", last_year, "in any run\n")
