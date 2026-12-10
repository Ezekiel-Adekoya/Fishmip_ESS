# Step 07. Score and plot
#
# Reads the four runs from step 06 and reports how the historical run (fished,
# seals following observed counts) compares with data:
#
#   Scores    for biomass against the survey and for catch against landings:
#             the mean, over the 16 species with a survey series, of each
#             species' mean squared difference in log10. Lower is better; 0.3
#             is a typical error of a factor of 3.5. Given for the fitted
#             years (1970-2004) and for the held-out years (2005-2010).
#   Diet      the share of each fish in what the seals eat, in the two
#             periods when scats were collected on Sable Island. The scats
#             are a loose check, not a target: they are from one island, and
#             the model's seals feed across the shelf.
#   Figures   biomass and catch in the historical run against observations,
#             and biomass of every species in the four runs.
#
# Reads   FishMIP3a_ESS_mizer/output/four_runs.rds (step 06)
#         FishMIP3a_ESS_mizer/inputs/survey_biomass.rds, landings.rds
# Writes  FishMIP3a_ESS_mizer/output/scores.csv, biomass_bias_by_species.csv
#         FishMIP3a_ESS_mizer/figures/biomass_four_runs_1961_2010.png
#         FishMIP3a_ESS_mizer/figures/biomass_historical_run.png
#         FishMIP3a_ESS_mizer/figures/catch_historical_run.png
#
# Run from the top folder of the repository (under a minute):
#   Rscript FishMIP3a_ESS_mizer/07_score_and_plot.R

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")
source("FishMIP3a_ESS_mizer/R/seal_diet_data.R")

four_runs <- readRDS(need_file("FishMIP3a_ESS_mizer/output/four_runs.rds", "step 06"))
historical <- four_runs[["Fished, seals follow observed counts"]]
fish <- colnames(historical$catch)
scored_species <- setdiff(fish, species_without_survey_series)

survey <- readRDS("FishMIP3a_ESS_mizer/inputs/survey_biomass.rds") |>
  transmute(year = as.integer(Year), species = as.character(Species), observed = Biomass) |>
  filter(observed > 0)
landings <- readRDS("FishMIP3a_ESS_mizer/inputs/landings.rds") |>
  pivot_longer(-Year, names_to = "species", values_to = "observed") |>
  transmute(year = as.integer(Year), species, observed) |>
  filter(!is.na(observed), observed > 0)

# ---- Score against observations ------------------------------------------------

# Mean over species of each species' mean squared log10 difference between
# the model and the data, for the years given. `leave_out` names species to
# leave out of the mean.
score <- function(modelled_by_year, data, years, leave_out = character(0)) {
  data <- data[data$year %in% years & data$species %in% setdiff(scored_species, leave_out), ]
  data$modelled <- modelled_by_year[cbind(as.character(data$year), data$species)]
  data <- data[is.finite(data$modelled) & data$modelled > 0, ]
  mean(tapply((log10(data$modelled) - log10(data$observed))^2, data$species, mean))
}
scores <- data.frame(
  years = c("1970-2004 (fitted)", "2005-2010 (held out)"),
  biomass = c(score(historical$biomass, survey, fitted_years),
              score(historical$biomass, survey, held_out_years)),
  catch = c(score(historical$catch, landings, fitted_years),
            score(historical$catch, landings, held_out_years)))
cat("scores for the historical run (lower is better):\n")
print(format(scores, digits = 3), row.names = FALSE)
write.csv(scores, "FishMIP3a_ESS_mizer/output/scores.csv", row.names = FALSE)

# The skates' catch is scored against landings, which are a fraction of
# their catch (settings.R), and in the held-out years each skate has one
# year of landings (2006: 3.4 t and 0.2 t). The held-out catch score without
# the two skates is printed for comparison.
skates <- c("Thorny Skate", "Winter Skate")
cat(sprintf("catch score for 2005-2010 without the skates: %.3f (with them: %.3f)\n",
            score(historical$catch, landings, held_out_years, leave_out = skates),
            scores$catch[2]))

# Model biomass over survey biomass for each species, in the calibration
# years and in the held-out years.
mean_ratio <- function(years) {
  sapply(scored_species, function(name) {
    rows <- survey[survey$species == name & survey$year %in% years, ]
    mean(historical$biomass[as.character(rows$year), name]) / mean(rows$observed)
  })
}
bias <- data.frame(species = scored_species,
                   model_over_survey_1978_1981 = mean_ratio(calibration_years),
                   model_over_survey_2005_2010 = mean_ratio(held_out_years))
cat("\nmodel biomass over survey biomass, by species:\n")
print(format(bias, digits = 2), row.names = FALSE)
write.csv(bias, "FishMIP3a_ESS_mizer/output/biomass_bias_by_species.csv", row.names = FALSE)

# ---- Compare the seal diet with scats ------------------------------------------

cat("\nseal diet, percent of the fish eaten: model (Sable Island scats)\n")
cat(sprintf("  %-20s %-16s %-16s\n", "", rownames(seal_diet_share)[1], rownames(seal_diet_share)[2]))
model_diet_share <- t(sapply(seal_diet_years, function(years) {
  eaten <- colSums(historical$eaten[as.character(years), ])
  eaten / sum(eaten)
}))
for (species in colnames(seal_diet_share)) {
  cat(sprintf("  %-20s %5.1f (%4.1f)     %5.1f (%4.1f)\n", species,
              100 * model_diet_share[1, species], 100 * seal_diet_share[1, species],
              100 * model_diet_share[2, species], 100 * seal_diet_share[2, species]))
}

# ---- Plot ----------------------------------------------------------------------

run_colours <- setNames(c("#d7301f", "#fdae6b", "#08519c", "#6baed6"), names(four_runs))

# Biomass of every species (kt) and seals feeding in the region (thousands),
# by year, for the four runs.
biomass_long <- bind_rows(lapply(names(four_runs), function(run_name) {
  run <- four_runs[[run_name]]
  table <- as.data.frame(run$biomass / 1e9)
  table$year <- as.integer(rownames(run$biomass))
  table$`Grey Seal` <- run$seal_numbers[as.character(table$year)]    # counted from 1961
  pivot_longer(table, -year, names_to = "species", values_to = "kt") |>
    mutate(run = factor(run_name, levels = names(four_runs)))
}))
# Survey points are left off for the three species not well sampled by trawl
# (sand lance, herring, capelin).
survey_kt <- survey |> transmute(year, species, kt = observed / 1e9) |>
  filter(year <= 2010, !species %in% species_without_survey_series)

draw_biomass <- function(to_year, file, title) {
  figure <- ggplot(filter(biomass_long, year >= 1961, year <= to_year, !is.na(kt)),
                   aes(year, kt, colour = run)) +
    geom_line(linewidth = 0.5) +
    geom_point(data = filter(survey_kt, year >= 1961), aes(year, kt),
               inherit.aes = FALSE, size = 0.5, colour = "black") +
    facet_wrap(~species, scales = "free_y", ncol = 5) +
    scale_colour_manual(values = run_colours, name = NULL) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(title = title, x = NULL,
         y = "Biomass (kt); grey seals in thousands feeding in the region. Black points: survey (none for sand lance, herring, capelin)") +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggsave(file.path("FishMIP3a_ESS_mizer/figures", file), figure, width = 13, height = 9, dpi = 130)
}
draw_biomass(2010, "biomass_four_runs_1961_2010.png", "Biomass in the four simulations, 1961-2010")
# Biomass in the historical run against the survey.
biomass_figure <- ggplot(filter(biomass_long, run == names(four_runs)[1], year >= 1961,
                                year <= 2010, species != "Grey Seal"), aes(year, kt)) +
  geom_line(colour = run_colours[[1]], linewidth = 0.5) +
  geom_point(data = filter(survey_kt, year >= 1961), size = 0.5, colour = "black") +
  facet_wrap(~species, scales = "free_y", ncol = 5) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(title = "Biomass in the historical run, 1961-2010", x = NULL,
       y = "Biomass (kt). Black points: survey (none for sand lance, herring, capelin)") +
  theme_bw(base_size = 10)
ggsave("FishMIP3a_ESS_mizer/figures/biomass_historical_run.png", biomass_figure,
       width = 13, height = 8, dpi = 130)

# Catch in the historical run against landings.
catch_long <- as.data.frame(historical$catch / 1e9) |>
  mutate(year = as.integer(rownames(historical$catch))) |>
  pivot_longer(-year, names_to = "species", values_to = "kt") |>
  filter(year >= 1961, year <= 2010, species %in% unique(landings$species))
catch_figure <- ggplot(catch_long, aes(year, kt)) +
  geom_line(colour = run_colours[[1]], linewidth = 0.5) +
  geom_point(data = filter(landings, year >= 1961, year <= 2010, species %in% fish) |>
               mutate(kt = observed / 1e9), size = 0.5, colour = "black") +
  facet_wrap(~species, scales = "free_y", ncol = 5) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(title = "Catch in the historical run, 1961-2010", x = NULL,
       y = "Catch (kt a year). Black points: landings") +
  theme_bw(base_size = 10)
ggsave("FishMIP3a_ESS_mizer/figures/catch_historical_run.png", catch_figure, width = 13, height = 8, dpi = 130)
