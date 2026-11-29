# Figures for the long-run checks on the dynamic seal options
#
# For FishMIP a model has to do more than follow the historical data. It also
# has to give a steady run without fishing, and keep all its species through
# a long run with climate and fishing held constant. Script 9 makes those runs
# with YEARS_AFTER_2010 and UNFISHED=1; this script draws them side by side.
#
# It expects, in the SC folder, two files for each option:
#     long_<option>_fished.rds   and   long_<option>_unfished.rds
# and writes to figures_recalibrated/:
#     dynseal_long_run_summary.png   seals, sand lance, cod and all fitted fish
#     dynseal_long_run_fished.png    every species, fished
#     dynseal_long_run_unfished.png  every species, unfished
# It also prints, for each run, which species are lost and which have not
# settled by the end.

suppressPackageStartupMessages({library(dplyr); library(tidyr); library(ggplot2)})
region_area_m2 <- 146360555008
work_folder <- Sys.getenv("SC")
option_labels <- c(plain = "No switching",
                   smout = "Smout switching (m 1.5)",
                   typeIII = "Type III per prey, fitted to cod",
                   typeIII_rmax = "Type III, seals limited by R_max")
option_colours <- setNames(c("#7f7f7f", "#4a90d9", "#b2182b", "#e08214"), option_labels)
forage_fish_not_fitted <- c("Atlantic Herring", "Sand Lance", "Capelin")
seal_counts_table <- readRDS(
  "~/Desktop/Ez June 2026/ESS_Restructured/Ess_data/seal_abundance_digitised.RDS")
observed <- readRDS("Ess_Fishmip_data/biomass_ts.RDS") |>
  transmute(Year = as.integer(Year), Species = as.character(Species),
            value = Biomass / 1e9) |>
  filter(value > 0, Year <= 2010)

runs <- list()
for (option in names(option_labels)) for (fishing in c("fished", "unfished")) {
  file <- file.path(work_folder, sprintf("long_%s_%s.rds", option, fishing))
  if (file.exists(file)) {
    runs[[length(runs) + 1]] <- c(readRDS(file), list(option = option_labels[[option]],
                                                      fishing = fishing))
  }
}
stopifnot(length(runs) > 0)

# ---- Which species are lost, and which have not settled ------------------------

cat("A species is 'lost' if it ends below 1% of its 1961 biomass, and 'not settled'\n",
    "if it still changes by more than 10% over the last 100 years.\n\n", sep = "")
for (run in runs) {
  biomass <- run$biomass[, colnames(run$biomass) != "Grey Seal"]
  years <- as.integer(rownames(biomass))
  final <- biomass[nrow(biomass), ]
  hundred_years_before <- biomass[as.character(max(years) - 100), ]
  lost <- names(final)[final < 0.01 * biomass["1961", ]]
  not_settled <- setdiff(names(final)[abs(final / hundred_years_before - 1) > 0.10], lost)
  cat(sprintf("%-34s %-8s | seals at the end %4.0f thousand | lost: %s | not settled: %s\n",
              run$option, run$fishing, tail(run$seal_numbers, 1),
              if (length(lost)) paste(lost, collapse = ", ") else "none",
              if (length(not_settled)) paste(not_settled, collapse = ", ") else "none"))
}

# ---- Summary figure --------------------------------------------------------------

summary_rows <- bind_rows(lapply(runs, function(run) {
  years <- as.integer(rownames(run$biomass))
  fitted_species <- setdiff(colnames(run$biomass), c("Grey Seal", forage_fish_not_fitted))
  bind_rows(
    data.frame(Year = years, panel = "Seals (thousands)", value = run$seal_numbers),
    data.frame(Year = years, panel = "Sand lance (kt)", value = run$biomass[, "Sand Lance"] / 1e9),
    data.frame(Year = years, panel = "Cod (kt)", value = run$biomass[, "Atlantic Cod"] / 1e9),
    data.frame(Year = years, panel = "16 fitted fish species (g per m2)",
               value = rowSums(run$biomass[, fitted_species]) / region_area_m2)) |>
    mutate(option = run$option, fishing = run$fishing)
})) |> filter(Year >= 1961)
summary_data <- bind_rows(
  data.frame(Year = seal_counts_table$year, panel = "Seals (thousands)",
             value = seal_counts_table$scotian_mean),
  filter(observed, Species == "Atlantic Cod") |> transmute(Year, panel = "Cod (kt)", value)) |>
  filter(Year >= 1961, Year <= 2010)
panel_order <- c("Seals (thousands)", "Sand lance (kt)", "Cod (kt)",
                 "16 fitted fish species (g per m2)")
summary_rows$panel <- factor(summary_rows$panel, panel_order)
summary_data$panel <- factor(summary_data$panel, panel_order)
summary_plot <- ggplot(summary_rows, aes(Year, value)) +
  geom_vline(xintercept = 2010, linetype = "dashed", colour = "grey50") +
  geom_line(aes(colour = option), linewidth = 0.6) +
  geom_point(data = summary_data, size = 0.5) +
  facet_grid(panel ~ fishing, scales = "free_y") +
  scale_colour_manual(values = option_colours) +
  labs(title = "Long-run checks: historical run, then climate and fishing held at their 2001-2010 averages",
       subtitle = "Points: seal counts and cod survey. Dashed line: 2010. 'unfished' has no fishing in any year.",
       x = NULL, y = NULL, colour = NULL) +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave("figures_recalibrated/dynseal_long_run_summary.png", summary_plot,
       width = 12, height = 10, dpi = 150)

# ---- Every species ----------------------------------------------------------------

for (fishing_state in c("fished", "unfished")) {
  species_rows <- bind_rows(lapply(runs, function(run) {
    if (run$fishing != fishing_state) return(NULL)
    as.data.frame(run$biomass / 1e9) |>
      mutate(Year = as.integer(rownames(run$biomass)), option = run$option) |>
      pivot_longer(-c(Year, option), names_to = "Species", values_to = "value")
  })) |> filter(Year >= 1961, Species != "Grey Seal")
  if (nrow(species_rows) == 0) next
  # Keep the axis readable when a species is lost: nothing is drawn below a
  # millionth of the largest value in its panel.
  species_rows <- species_rows |> group_by(Species) |>
    mutate(value = pmax(value, max(value) * 1e-6)) |> ungroup()
  species_plot <- ggplot(species_rows, aes(Year, value)) +
    geom_vline(xintercept = 2010, linetype = "dashed", colour = "grey50") +
    geom_line(aes(colour = option), linewidth = 0.5) +
    geom_point(data = filter(observed, Species %in% unique(species_rows$Species),
                             !(fishing_state == "unfished")), size = 0.4) +
    facet_wrap(~Species, scales = "free_y", ncol = 5) + scale_y_log10() +
    scale_colour_manual(values = option_colours) +
    labs(title = paste0("Biomass by species, ", fishing_state,
                        ": historical run, then constant climate",
                        if (fishing_state == "fished") " and fishing" else ""),
         subtitle = "kt, log scale. Points: survey (herring, sand lance and capelin points are raw trawl figures). Dashed line: 2010.",
         x = NULL, y = NULL, colour = NULL) +
    theme_bw(base_size = 9) + theme(legend.position = "bottom")
  ggsave(sprintf("figures_recalibrated/dynseal_long_run_%s.png", fishing_state),
         species_plot, width = 14, height = 9, dpi = 150)
}
