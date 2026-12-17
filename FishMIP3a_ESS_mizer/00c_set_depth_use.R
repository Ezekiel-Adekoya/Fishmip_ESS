# Step 00c. Set where each species lives in the water column
#
# therMizer needs to know what share of its time each species spends in each
# depth layer, so that it feels the right temperature. The shares are set by
# hand from where each species is found on the shelf, and are the same at
# every body size.
#
# Reads   FishMIP3a_ESS_mizer/inputs/adekoya_2026_model.rds (for species and sizes)
# Writes  FishMIP3a_ESS_mizer/forcing/depth_use.rds: the share of time in each
#         layer (layer x species x size) and which layers each species is
#         exposed to (layer x species)
#
# Run from the top folder of the repository (a few seconds):
#   Rscript FishMIP3a_ESS_mizer/00c_set_depth_use.R

suppressPackageStartupMessages(library(mizer))
source("FishMIP3a_ESS_mizer/settings.R")
source("FishMIP3a_ESS_mizer/R/helpers.R")

params <- readRDS("FishMIP3a_ESS_mizer/inputs/adekoya_2026_model.rds")
species_names <- as.character(params@species_params$species)
layers <- c("r0to50", "r50to150")

# Share of time in the upper layer (0-50 m); the rest is in the lower layer
# (50-150 m).
share_in_upper_layer <- c(
  "Atlantic Cod" = 0.2, "Haddock" = 0.2, "White Hake" = 0.2, "Red Hake" = 0.2,
  "Silver Hake" = 0.2, "Pollock" = 0.2, "Spiny Dogfish" = 0.2,
  "Longhorn Sculpin" = 0.2, "Atlantic Halibut" = 0.2,
  # on the bottom
  "Redfish Unseparated" = 0, "American Plaice" = 0, "Yellowtail Flounder" = 0,
  "Witch Flounder" = 0, "Thorny Skate" = 0, "Winter Skate" = 0, "Monkfish" = 0,
  # near the surface
  "Atlantic Herring" = 1, "Capelin" = 1,
  "Sand Lance" = 0.9)        # rarely below 100 m
stopifnot(setequal(names(share_in_upper_layer), species_names))

time_in_layer <- array(0, dim = c(length(layers), length(species_names), length(params@w)),
                       dimnames = list(realm = layers, sp = species_names,
                                       w = signif(params@w, 3)))
for (species in species_names) {
  time_in_layer["r0to50", species, ] <- share_in_upper_layer[[species]]
  time_in_layer["r50to150", species, ] <- 1 - share_in_upper_layer[[species]]
}
stopifnot(all(abs(apply(time_in_layer, c(2, 3), sum) - 1) < 1e-9))

# A species is exposed to a layer if it spends any time there.
exposure <- 1 * (apply(time_in_layer, c(1, 2), max) > 0)

saveRDS(list(time_in_layer = time_in_layer, exposure = exposure),
        "FishMIP3a_ESS_mizer/forcing/depth_use.rds")
