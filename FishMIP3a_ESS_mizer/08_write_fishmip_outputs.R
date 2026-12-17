# Step 08. Write the FishMIP outputs
#
# Writes the FishMIP 3a output variables for the two simulations of the
# protocol (Ortega-Cisneros et al. 2025), both with seals following observed
# counts:
#
#   with fishing      obsclim + histsoc    fishmip_output/with_fishing/
#   without fishing   obsclim + nat        fishmip_output/without_fishing/
#
# The two added simulations (seals held at their 1961 number) are not part of
# the protocol and are not written.
#
# Twenty-one variables for each simulation, one file each, in grams per square
# metre (catch: grams per square metre a year):
#
#   tcb, tpb, tdb       biomass: total, pelagic, demersal
#   tc, tpc, tdc        catch: total, pelagic, demersal
#   tic                 industrial catch: a copy of tc (the model has one
#                       fishery, with no artisanal sector)
#   tcblog10, tclog10   biomass and catch in six classes of body weight
#   bp30cm ... bd90cm   biomass of pelagic (p) and demersal (d) species by
#                       largest length: under 30 cm, 30-90 cm, 90 cm and over
#   cp30cm ... cd90cm   the same for catch
#
# Two files for each variable, as the protocol asks: the experiment period
# (1961-2010) and the years before it (1861-1960), which show whether the
# model drifts.
#
# File names follow the protocol:
#   mizer_gfdl-mom6-cobalt2_obsclim_<histsoc or nat>_default_<variable>_
#     eastern-scotian-shelf_annual_<first year>_<last year>.csv
#
# Where this differs from the protocol (also in the README, for the model
# template):
#   - Yearly values, not monthly. The model's forcing is yearly.
#   - Fish only. The grey seal is left out of every variable: its numbers are
#     forced by observed counts, so they are an input, not a result.
#   - The years before 1961 start in 1861, not 1841, and repeat the first ten
#     years of the observed climate, not the control climate.
#
# What is counted:
#   - Pelagic species are herring, capelin and sand lance; the rest are
#     demersal.
#   - Biomass totals count each species above its survey cutoff weight
#     (biomass_cutoff), as the surveys do. The weight classes count all fish
#     of 1 g and over.
#   - Values are for the start of each year.
#
# Each variable is also plotted for the two simulations over 1961-2010, with
# observations where there are any: survey biomass for the demersal groups,
# landings for catch. Pelagic biomass has no observations to show, because
# sand lance, herring and capelin are not well sampled by trawl.
#
# Reads   FishMIP3a_ESS_mizer/output/four_runs.rds (step 06)
#         FishMIP3a_ESS_mizer/output/calibrated_model.rds (step 04)
#         FishMIP3a_ESS_mizer/inputs/survey_biomass.rds, landings.rds
# Writes  84 files in FishMIP3a_ESS_mizer/fishmip_output/
#         FishMIP3a_ESS_mizer/figures/fishmip_totals.png
#         FishMIP3a_ESS_mizer/figures/fishmip_biomass_by_length_class.png
#         FishMIP3a_ESS_mizer/figures/fishmip_catch_by_length_class.png
#         FishMIP3a_ESS_mizer/figures/fishmip_by_weight_class.png
#
# Run from the top folder of the repository (a few seconds):
#   Rscript FishMIP3a_ESS_mizer/08_write_fishmip_outputs.R

suppressPackageStartupMessages({library(mizer); library(therMizer); library(ggplot2)})
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")
source("FishMIP3a_ESS_mizer/R/seal_energetics.R")
source("FishMIP3a_ESS_mizer/R/starvation_mortality.R")
source("FishMIP3a_ESS_mizer/R/seal_predation_on_skates.R")

four_runs <- readRDS(need_file("FishMIP3a_ESS_mizer/output/four_runs.rds", "step 06"))
params <- readRDS(need_file("FishMIP3a_ESS_mizer/output/calibrated_model.rds", "step 04"))$params

# The two periods written for each variable: the experiment period, and the
# years before it.
periods_to_write <- list(1961:2010, first_forcing_year:1960)
simulations_to_write <- list(
  list(run = "No fishing, seals follow observed counts", folder = "without_fishing", tag = "nat",
       label = "Without fishing"),
  list(run = "Fished, seals follow observed counts", folder = "with_fishing", tag = "histsoc",
       label = "With fishing"))
# Everything written, kept for the plots: one row for each simulation,
# variable, column and year.
written <- list()

# ---- Group the species ----------------------------------------------------------------

species_table <- params@species_params
fish <- setdiff(as.character(species_table$species), "Grey Seal")
pelagic <- c("Atlantic Herring", "Capelin", "Sand Lance")
demersal <- setdiff(fish, pelagic)

# Largest length of each species (cm), from its largest weight and its
# length-weight relationship W = a L^b.
largest_length_cm <- setNames((species_table[fish, "w_max"] / species_table[fish, "a"])^
                                (1 / species_table[fish, "b"]), fish)
length_class <- cut(largest_length_cm, c(0, 30, 90, Inf), right = FALSE,
                    labels = c("30cm", "30to90cm", "90cm"))
names(length_class) <- fish
# The species in one group, such as pelagic species under 30 cm.
species_in <- function(habitat_species, class_label) {
  habitat_species[length_class[habitat_species] == class_label]
}

# Classes of body weight, in log10 grams.
weight_class_edges <- c(0, 1, 2, 3, 4, 5, Inf)
weight_class_names <- c("1to10g.gm-2", "10to100g.gm-2", "100gto1kg.gm-2",
                        "1to10kg.gm-2", "10to100kg.gm-2", "GT100kg.gm-2")
weight_class <- cut(log10(params@w), weight_class_edges, labels = weight_class_names,
                    right = FALSE)
grams_per_size_class <- params@w * params@dw     # turns numbers per gram into grams

# ---- Write the variables for each simulation --------------------------------------------

for (simulation in simulations_to_write) for (period in periods_to_write) {
  run <- four_runs[[simulation$run]]
  folder <- file.path("FishMIP3a_ESS_mizer/fishmip_output", simulation$folder)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  output_years <- as.character(period)
  experiment_period <- min(period) == 1961

  # Biomass (g) at size and catch (g a year) at size: years x fish x size.
  abundance <- run$abundance_at_size[output_years, fish, ]
  biomass_at_size <- sweep(abundance, 3, grams_per_size_class, "*")
  catch_at_size <- biomass_at_size * run$fishing_mortality_at_size[output_years, fish, ]

  # Biomass of each species above its survey cutoff weight: years x fish.
  above_cutoff <- outer(species_table[fish, "biomass_cutoff"], params@w,
                        function(cutoff, weight) weight >= cutoff)
  biomass <- apply(sweep(biomass_at_size, c(2, 3), above_cutoff, "*"), c(1, 2), sum)
  catch <- apply(catch_at_size, c(1, 2), sum)

  # Writes one variable: a column for the year and one or more of values in
  # grams per square metre.
  write_variable <- function(name, values) {
    table <- data.frame(Year = as.integer(output_years), values / region_area_m2,
                        check.names = FALSE, row.names = NULL)
    if (!is.matrix(values)) names(table)[2] <- paste0(name, ".gm-2")
    write.csv(table, file.path(folder, sprintf(
      "mizer_gfdl-mom6-cobalt2_obsclim_%s_default_%s_eastern-scotian-shelf_annual_%d_%d.csv",
      simulation$tag, name, min(period), max(period))), row.names = FALSE)
    # kept for the plots, which show the experiment period
    if (experiment_period) for (column in names(table)[-1]) {
      written[[length(written) + 1]] <<- data.frame(
        simulation = simulation$label, variable = name, column = column,
        year = table$Year, value = table[[column]])
    }
  }
  # Sum over a group of species; a group with no species is written as zeros.
  total_over <- function(by_species, group) rowSums(by_species[, group, drop = FALSE])
  # Sum over species within each class of body weight: years x weight class.
  by_weight_class <- function(at_size) {
    all_fish <- apply(at_size, c(1, 3), sum)
    sapply(weight_class_names, function(class_name)
      rowSums(all_fish[, which(weight_class == class_name), drop = FALSE]))
  }

  write_variable("tcb", total_over(biomass, fish))
  write_variable("tpb", total_over(biomass, pelagic))
  write_variable("tdb", total_over(biomass, demersal))
  write_variable("tc",  total_over(catch, fish))
  write_variable("tic", total_over(catch, fish))      # one fishery: all catch is industrial
  write_variable("tpc", total_over(catch, pelagic))
  write_variable("tdc", total_over(catch, demersal))
  write_variable("tcblog10", by_weight_class(biomass_at_size))
  write_variable("tclog10",  by_weight_class(catch_at_size))
  for (class_label in levels(length_class)) {
    write_variable(paste0("bp", class_label), total_over(biomass, species_in(pelagic, class_label)))
    write_variable(paste0("bd", class_label), total_over(biomass, species_in(demersal, class_label)))
    write_variable(paste0("cp", class_label), total_over(catch, species_in(pelagic, class_label)))
    write_variable(paste0("cd", class_label), total_over(catch, species_in(demersal, class_label)))
  }

  # Check: the catch worked out here from abundance and fishing mortality at
  # size must agree with the catch the model reported in step 06.
  catch_reported <- run$catch[output_years, fish]
  stopifnot(max(abs(catch - catch_reported) / pmax(catch_reported, 1)) < 1e-6)
  cat(sprintf("%-16s %d-%d | total biomass in the first and last year %.1f, %.1f g/m2 | total catch %.2f, %.2f g/m2 a year\n",
              simulation$folder, min(period), max(period),
              total_over(biomass, fish)[[1]] / region_area_m2,
              total_over(biomass, fish)[[length(period)]] / region_area_m2,
              total_over(catch, fish)[[1]] / region_area_m2,
              total_over(catch, fish)[[length(period)]] / region_area_m2))
}
cat("files written:", length(list.files("FishMIP3a_ESS_mizer/fishmip_output", recursive = TRUE)), "\n")
cat("species in each group:\n")
print(split(fish, paste(ifelse(fish %in% pelagic, "pelagic", "demersal"), length_class)))

# ---- Plot each variable, with observations where there are any ------------------------

written <- do.call(rbind, written)
written$simulation <- factor(written$simulation, levels = c("Without fishing", "With fishing"))
simulation_colours <- c("Without fishing" = "#4575B4", "With fishing" = "#D73027")

# Observations in grams per square metre: survey biomass and landings summed
# over a group of species, by year.
survey <- readRDS("FishMIP3a_ESS_mizer/inputs/survey_biomass.rds")
survey$Species <- as.character(survey$Species)
landings <- readRDS("FishMIP3a_ESS_mizer/inputs/landings.rds")
observed_biomass <- function(variable, group) {
  rows <- survey[survey$Species %in% group & survey$Year %in% 1961:2010, ]
  if (nrow(rows) == 0) return(NULL)
  total <- tapply(rows$Biomass, rows$Year, sum) / region_area_m2
  data.frame(variable = variable, year = as.integer(names(total)), value = as.vector(total))
}
observed_catch <- function(variable, group) {
  rows <- landings[landings$Year %in% 1961:2010, ]
  columns <- intersect(group, names(rows))
  if (length(columns) == 0) return(NULL)
  data.frame(variable = variable, year = rows$Year,
             value = rowSums(rows[, columns, drop = FALSE], na.rm = TRUE) / region_area_m2)
}
observations <- rbind(
  observed_biomass("tdb", demersal),
  observed_catch("tc", fish), observed_catch("tpc", pelagic), observed_catch("tdc", demersal),
  do.call(rbind, lapply(levels(length_class), function(class_label) rbind(
    observed_biomass(paste0("bd", class_label), species_in(demersal, class_label)),
    observed_catch(paste0("cp", class_label), species_in(pelagic, class_label)),
    observed_catch(paste0("cd", class_label), species_in(demersal, class_label))))))

# What each variable is, for the panel titles.
variable_titles <- c(
  tcb = "tcb: total biomass", tpb = "tpb: pelagic biomass", tdb = "tdb: demersal biomass",
  tc = "tc: total catch", tpc = "tpc: pelagic catch", tdc = "tdc: demersal catch")
for (class_label in levels(length_class)) {
  length_text <- c("30cm" = "under 30 cm", "30to90cm" = "30-90 cm", "90cm" = "90 cm and over")[[class_label]]
  variable_titles[paste0("bp", class_label)] <- paste0("bp", class_label, ": pelagic, ", length_text)
  variable_titles[paste0("bd", class_label)] <- paste0("bd", class_label, ": demersal, ", length_text)
  variable_titles[paste0("cp", class_label)] <- paste0("cp", class_label, ": pelagic, ", length_text)
  variable_titles[paste0("cd", class_label)] <- paste0("cd", class_label, ": demersal, ", length_text)
}

# One figure: a panel for each variable named, lines for the two simulations
# and points for the observations.
draw_variables <- function(variables, file, title, y_label, columns = 3, height = 6) {
  lines <- written[written$variable %in% variables, ]
  points <- observations[observations$variable %in% variables, ]
  lines$panel <- factor(variable_titles[lines$variable], levels = variable_titles[variables])
  points$panel <- factor(variable_titles[points$variable], levels = variable_titles[variables])
  figure <- ggplot(lines, aes(year, value, colour = simulation)) +
    geom_line(linewidth = 0.6) +
    geom_point(data = points, aes(year, value), inherit.aes = FALSE, size = 0.7, colour = "black") +
    facet_wrap(~panel, scales = "free_y", ncol = columns) +
    scale_colour_manual(values = simulation_colours, name = NULL) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(title = title, x = NULL, y = y_label) +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
  ggsave(file.path("FishMIP3a_ESS_mizer/figures", file), figure, width = 11, height = height,
         dpi = 130)
}
draw_variables(c("tcb", "tpb", "tdb", "tc", "tpc", "tdc"), "fishmip_totals.png",
               "FishMIP outputs: totals. Black points: survey (biomass) and landings (catch)",
               "Biomass (g per square metre); catch (g per square metre a year)")
draw_variables(as.vector(rbind(paste0("bp", levels(length_class)), paste0("bd", levels(length_class)))),
               "fishmip_biomass_by_length_class.png",
               "FishMIP outputs: biomass by largest length of species. Black points: survey",
               "Biomass (g per square metre)", columns = 2, height = 8)
draw_variables(as.vector(rbind(paste0("cp", levels(length_class)), paste0("cd", levels(length_class)))),
               "fishmip_catch_by_length_class.png",
               "FishMIP outputs: catch by largest length of species. Black points: landings",
               "Catch (g per square metre a year)", columns = 2, height = 8)

# Biomass and catch in classes of body weight: no observations.
by_weight <- written[written$variable %in% c("tcblog10", "tclog10"), ]
by_weight$weight_class <- factor(sub(".gm-2", "", by_weight$column, fixed = TRUE),
                                 levels = sub(".gm-2", "", weight_class_names, fixed = TRUE))
by_weight$what <- ifelse(by_weight$variable == "tcblog10", "tcblog10: biomass", "tclog10: catch")
weight_figure <- ggplot(by_weight, aes(year, value, colour = simulation)) +
  geom_line(linewidth = 0.6) +
  facet_grid(what ~ weight_class, scales = "free_y") +
  scale_colour_manual(values = simulation_colours, name = NULL) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(title = "FishMIP outputs: biomass and catch by body weight", x = NULL,
       y = "Biomass (g per square metre); catch (g per square metre a year)") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave("FishMIP3a_ESS_mizer/figures/fishmip_by_weight_class.png", weight_figure,
       width = 13, height = 6, dpi = 130)
