# How the input files in this folder were made
#
# This script is a record. It copies into this folder the inputs the model
# needs, so that the numbered steps read nothing else except the raw GFDL
# output. It does not need running again unless the sources change.
#
# Copied unchanged from Ess_Fishmip_data/ in this repository:
#
#   adekoya_2026_model.rds
#       params_stage1_steady.RDS: the mizer model of Adekoya et al. (2026),
#       before temperature effects.
#   species_thermal_ranges_and_growth.csv
#       species_params_with_temp.csv: each species' thermal range and von
#       Bertalanffy growth rate.
#   effort_forcing_1861_2010.csv
#       Effort_spin_1861_2010.csv: fishing effort by gear and year.
#   survey_biomass.rds
#       biomass_ts.RDS: survey biomass by species and year, made by
#       make_biomass_ts.R. Sand lance, herring and capelin carry fixed
#       multipliers there and are not used as observations here.
#   landings.rds
#       new_NAFO_4VW_Catches.RDS: landings by species and year, for NAFO
#       divisions 4Vs and 4W (4VsW, despite the file's name).
#
# Copied out of two files from other projects, not in this repository:
#
#   grey_seal_counts.csv
#       Grey seals in the Sable Island and Eastern Shore herd, in thousands,
#       for each year from 1960 to 2021: the mean, upper and lower lines
#       digitised from the population figure in Hammill & Stenson's
#       assessments (ESS_Restructured project, seal_abundance_digitised.RDS).
#
#   grey_seal_from_paper2.rds
#       The grey seal as first set up in the Paper 2 model
#       (paper2_base_LOCKED.rds): its row of species parameters, its
#       preference for each fish, its numbers at each size and its food from
#       outside the model. Step 03 uses these as the starting point for the
#       seal; step 04 then replaces the feeding parts with values taken from
#       measurements.
#
# Run from the top folder of the repository:
#   Rscript FishMIP3a_ESS_mizer/inputs/make_inputs.R

file.copy("Ess_Fishmip_data/params_stage1_steady.RDS",
          "FishMIP3a_ESS_mizer/inputs/adekoya_2026_model.rds", overwrite = TRUE)
file.copy("Ess_Fishmip_data/species_params_with_temp.csv",
          "FishMIP3a_ESS_mizer/inputs/species_thermal_ranges_and_growth.csv", overwrite = TRUE)
file.copy("Ess_Fishmip_data/Effort_spin_1861_2010.csv",
          "FishMIP3a_ESS_mizer/inputs/effort_forcing_1861_2010.csv", overwrite = TRUE)
file.copy("Ess_Fishmip_data/biomass_ts.RDS",
          "FishMIP3a_ESS_mizer/inputs/survey_biomass.rds", overwrite = TRUE)
file.copy("Ess_Fishmip_data/new_NAFO_4VW_Catches.RDS",
          "FishMIP3a_ESS_mizer/inputs/landings.rds", overwrite = TRUE)

suppressPackageStartupMessages(library(mizer))

counts <- readRDS("~/Desktop/Ez June 2026/ESS_Restructured/Ess_data/seal_abundance_digitised.RDS")
write.csv(data.frame(year = counts$year,
                     seals_thousand = counts$scotian_mean,
                     upper_thousand = counts$scotian_upper,
                     lower_thousand = counts$scotian_lower),
          "FishMIP3a_ESS_mizer/inputs/grey_seal_counts.csv", row.names = FALSE)

paper2 <- readRDS("~/Desktop/Ez June 2026/ESS_Paper2_climate/output/paper2_base_LOCKED.rds")
# The saved model has no largest reproductive size for some species; mizer
# needs one, and uses the largest size.
given <- paper2@given_species_params
given$w_repro_max[is.na(given$w_repro_max)] <- given$w_max[is.na(given$w_repro_max)]
paper2@given_species_params <- given
paper2 <- suppressWarnings(suppressMessages(validParams(paper2)))

fish <- setdiff(as.character(paper2@species_params$species), "Grey Seal")
saveRDS(list(species_params = paper2@species_params["Grey Seal", ],
             preference_for_fish = paper2@interaction["Grey Seal", fish],
             numbers_at_size = paper2@initial_n["Grey Seal", ],
             outside_food_at_size = ext_encounter(paper2)["Grey Seal", ],
             size_classes = paper2@w,
             size_class_widths = paper2@dw),
        "FishMIP3a_ESS_mizer/inputs/grey_seal_from_paper2.rds")
