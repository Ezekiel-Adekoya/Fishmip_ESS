# Settings for the FishMIP 3a eastern Scotian Shelf model
#
# Every number the model is given is set here, once, with where it comes
# from. Values marked ASSUMED are working assumptions, not measurements: they
# are the places to look first when judging the model, and the README lists
# them again.
#
# Each numbered script reads this file at its start.

# ---- Region and periods -------------------------------------------------------

# Area of the model region (eastern Scotian Shelf, NAFO 4VsW), square metres.
# The survey strata (443-466), the landings and the effort forcing are all for
# divisions 4Vs and 4W.
region_area_m2 <- 146360555008

# The years the model is calibrated to: survey biomass and landings are
# averaged over them.
calibration_years <- 1978:1981

# Years of survey and landings the fits use, and the years held back to test
# the fitted model on data it has not seen.
fitted_years   <- 1970:2004
held_out_years <- 2005:2010

# The runs stop at 2010, the end of the FishMIP 3a protocol (Ortega-Cisneros
# et al. 2025), so no years are added after 2010.
#
# The test script tests/check_coexistence_to_2100.R changes this to 90 for
# its own runs, which carry on to 2100 with temperature, plankton and effort
# forcing held at their averages for the years below.
years_after_2010 <- 0
years_averaged_after_2010 <- 2001:2010

# ---- Step 00: prepare the forcing -----------------------------------------------

# The model runs from this year. GFDL starts in 1961, so the years before are
# given the first ten years of each forcing series, repeated. The effort
# forcing before 1961 repeats on the same ten-year cycle.
first_forcing_year <- 1861L
spin_up_years_repeated <- 10L

# Depths (m) at which temperature is taken, as WOA labels them. Those above
# 50 m make the upper layer and the rest the lower layer.
temperature_depths_m <- c(2.50, 10.00, 20.00, 32.50, 51.25, 75.00, 100.00, 125.00, 156.25)

# Plankton groups from GFDL-COBALT: picophytoplankton, large phytoplankton
# (diatoms and diazotrophs), micro- and mesozooplankton. For each, the range
# of body diameter (micrometres) its biomass is spread over, and grams of wet
# weight for each gram of carbon. As in the FishMIP therMizer set-up of
# Woodworth-Jefcoats, which the main pipeline's script was adapted from.
plankton_smallest_diameter_um <- c(pico = 0.2, large = 10,  zmicro = 2,   zmeso = 200)
plankton_largest_diameter_um  <- c(pico = 10,  large = 200, zmicro = 200, zmeso = 20000)
plankton_wet_weight_per_carbon <- c(pico = 4.74, large = 26.5, zmicro = 10, zmeso = 10)

# ---- Step 01: set the therMizer fish community ---------------------------------

# Reproduction level given to the four species that come with no limit on
# recruitment (spiny dogfish, thorny skate, winter skate, longhorn sculpin):
# recruitment can rise to at most four times its calibrated value. A choice,
# not an estimate. Dogfish cannot go above about 0.4, and 0.25 leaves a
# margin; the other 15 species sit between 0.47 and 1.00.
reproduction_level_for_unlimited_species <- 0.25

# ---- Step 02: adjust the fish community ----------------------------------------

# Calibration targets (kt) for the two forage fish that trawl surveys barely
# catch. ASSUMED: no reliable biomass estimate for either on the eastern
# Scotian Shelf was found.
#   Sand lance: the stock has to be large enough to feed the seals of 2010
#   (about 170 thousand feeding in the region, most of whose fish is sand
#   lance). At 1,600 and 3,000 kt the stock was eaten down; 6,000 kt holds.
#   Herring: about the level of the Paper 1 model. Reported 4VsW catches
#   (230 kt in 1970) are many times the pipeline model's target of 6 kt.
#
# These are fixed numbers. They are NOT worked out as trawl survey biomass
# divided by a catchability. For scale: the raw trawl survey has 0.06 kt of
# sand lance and 0.17 kt of herring in 1978-1981, so 6,000 kt and 700 kt
# amount to assuming the trawl catches about 1 part in 100,000 of the sand
# lance and 1 part in 4,000 of the herring.
#
# The survey series used for plots (FishMIP3a_ESS_mizer/inputs/survey_biomass.rds, made by
# make_biomass_ts.R) has its own fixed multipliers on the raw survey: sand
# lance x3000, herring x50, capelin x200. Those were tuned in the main
# pipeline, are not catchability estimates, and are not used here: the three
# species are left out of the fits, the scores and the survey points.
sand_lance_target_kt <- 6000
herring_target_kt    <- 700

# Calibration targets (kt) put back to the survey means for 1978-1981. The
# pipeline model had 45 and 7.8 kt for no reason that could be traced.
redfish_target_kt <- 90
sculpin_target_kt <- 10.4

# Weight at which half of sand lance are mature (g). Northern sand lance are
# 50% mature at age 2 (Nelson & Ross 1991, J. Northw. Atl. Fish. Sci. 11:
# 11-27), about 10 g at the model's growth. The pipeline model had 1.8 g.
sand_lance_maturity_g <- 10

# Fishing mortality (a year) on fully selected fish in the calibration years,
# for three species whose survey biomass is too small to supply their
# landings. The stock is raised until the observed catch needs only this
# rate. ASSUMED: none has an accepted assessment for these years.
#   Pollock: survey 24 kt against landings of 23 kt a year.
#   Silver hake: survey 31 kt against landings of 87 kt a year; DFO's 2012
#   framework has 0.32 at maximum yield, and the foreign fleet fished harder.
#   Witch flounder: the pipeline model needed 0.97 a year.
fishing_mortality_wanted <- c("Pollock" = 0.5, "Silver Hake" = 0.6, "Witch Flounder" = 0.3)

# Years of landings whose median spiny dogfish's catch is calibrated to.
# Every other species is calibrated to the calibration years, but for dogfish
# those hold two exceptional years of landings (0.73 and 0.94 kt in 1980 and
# 1981, against a 1970-2004 median of 0.03 kt and mean of 0.14 kt). Dogfish
# is mostly bycatch, so the median is what the fishery takes in a typical
# year.
dogfish_landings_years <- 1970:2004

# Fishing mortality (a year) on fully selected thorny and winter skate in the
# calibration years. Skate landings are a fraction of the catch: there was no
# requirement to report incidental catches, and the fall in reported landings
# in 1977 is put down to misreporting (Simon & Frank 1995, DFO Atl. Fish.
# Res. Doc. 95/71). The stock assessment for winter skate, which counts
# discards, has an exploitation rate of 0.05-0.10 a year in the 1970s and
# 1980s (Swain, Jonsen & Myers 2006, DFO Res. Doc. 2006/004). The skates'
# catchability is set to give the middle of that range in the calibration
# years; with the effort forcing this is about 0.11 in the 1970s and 0.06 in
# the 1980s. Thorny skate is ASSUMED to be fished as winter skate is.
skate_fishing_mortality_wanted <- 0.075

# The directed skate fishery. From 1994 a fishery for skate wings took
# winter and thorny skate, mostly on Banquereau; quotas were cut from 2,000 t
# to 200 t by 2002. The bottom trawl effort forcing does not carry it (it
# follows the cod and haddock fleet). In these years both skates are fished
# at this rate whatever the effort. The assessment has fishing mortality
# near 0.1 in 2000-2004 for winter skate (DFO Sci. Advis. Rep. 2005/062);
# landings over survey biomass for the two skates together in 1994-2004 is
# 0.08. After 2004 the skates go back to the effort forcing: no landings
# were found for those years.
skate_directed_fishery_years <- 1994:2004
skate_directed_fishery_mortality <- 0.1

# Natural mortality of mature skates and grey seals (R/seal_predation_on_skates.R).
# Winter skate's adult natural mortality was estimated at 0.06 a year in the
# 1970s, 0.13 in the 1980s and 0.31 in 1990-2004 (Swain et al. 2006), when 7,
# 12 and 75 thousand seals fed in the region. The straight line through
# those is 0.062 a year without seals and 0.00335 a year for every thousand
# seals.
#   Without seals: 0.062, from that line.
#   For every thousand seals: 0.0005, about a seventh of that line. With the
#   line's own value both skates are lost by 2100 at the present number of
#   seals (187 thousand), and they are still lost with the mortality held at
#   0.31. The assessment expects no recovery at that mortality either. The
#   value here is the largest, in steps of 0.0001 and with the model
#   recalibrated for each, at which both skates settle by 2100 in the
#   coexistence check (less than 5% change over the last 20 years; at
#   0.0006 winter skate is still falling by 6%). It gives winter skate an
#   adult mortality of 0.10 at 75 thousand seals, against the published
#   0.31, so the model's skates decline about half as far as the survey.
winter_skate_adult_mortality_without_seals <- 0.062
skate_adult_mortality_per_thousand_seals <- 0.0005

# Reproduction level: recruitment in the calibrated state as a fraction of
# the most the stock can ever produce. Near 1, recruitment is pinned at its
# ceiling: the stock is stable but cannot grow. Lower, it can grow when its
# predators and fishing ease, and can fall when the spawning stock falls.
#   Sand lance 0.98: at 0.9 and below the stock collapsed under the seals
#   (ASSUMED; needs a measured stock-recruitment steepness to stand on).
#   Herring 0.9: holds the stock before 1980 and lets it rise in the 1990s.
#   Pollock and silver hake 0.87: the level of the model's other large
#   gadoids (cod 0.88, haddock 0.87); the pipeline model had 0.98 and 0.95.
reproduction_level_wanted <- c("Sand Lance" = 0.98, "Atlantic Herring" = 0.9,
                               "Pollock" = 0.87, "Silver Hake" = 0.87)

# Share of haddock's food, by weight, that is sand lance. An upper bound
# worked out from Bundy (2005, Can. J. Fish. Aquat. Sci. 62: 1453-1473,
# Tables 3 and 5, Fig. 7). The pipeline model had 32%.
haddock_sand_lance_diet_share <- 0.10

# Witch flounder has a small mouth and feeds on worms and small crustaceans:
# it eats the resource only (the pipeline model had a fifth of its food as
# sand lance). No number to set; listed here so the change is not missed.

# ---- Step 04: calibrate the seal diet ------------------------------------------

# Preferred prey of every seal, whatever its size: about 20 g, with a wide
# spread. Fitted to the mean weights of prey in seal scats (15 g sand lance
# to 200 g cod; Bowen & Harrison 1994).
seal_preferred_prey_g <- 20
seal_prey_size_spread <- 1.5

# Largest seal: the weight of an adult female. The model has one sex, and
# females set pup production.
seal_largest_weight_g <- 200000

# Age (years) at which a seal reaches maturity size (150 kg). Females at
# Sable Island first give birth at 5.6-6.5 years (den Heyer, Bowen & McMillan
# 2014, DFO Res. Doc. 2013/021), about a year after maturity. The amount
# seals eat is set so that they grow this fast.
seal_age_at_maturity <- 5

# Share of the fish seals eat that is sand lance. ASSUMED. The scat diets
# (R/seal_diet_data.R) are all from Sable Island, where sand lance is the
# main prey (0.71 on average); across the shelf seals eat more herring,
# silver hake, cod and squid (Bowen et al. 1993, Can. J. Fish. Aquat. Sci.
# 50: 1768-1778). Bundy (2005, Fig. 7) has sand lance at about half of the
# fish in the grey seal diet for the eastern shelf. The other prey keep their
# proportions.
seal_sand_lance_share <- 0.5

# Share of all the seal's food that comes from the resource spectrum, which
# stands for squid, crabs, shrimp and other invertebrates. Invertebrates were
# 28% of the grey seal diet in 1980-1985 in Bundy's (2004) Ecopath model
# (Can. Tech. Rep. Fish. Aquat. Sci. 2520, Table 2a).
seal_resource_share <- 0.28

# ---- Steps 05 and 06: fit and run ----------------------------------------------

# Share of the counted herd's feeding that is in the region. The counts are of
# the whole Sable and Eastern Shore herd, which also feeds on the western
# shelf, Georges Bank and in the Gulf. O'Boyle & Sinclair (2012, Fish. Res.
# 115-116: 1-13): 346 kt of the herd's 556 kt eaten in 2010 was in 4VsW.
seal_share_feeding_in_region <- 0.62

# The seals' reproduction. Seal NUMBERS are set from the counts every year,
# so these two values do not set how many seals there are; they keep young
# seals entering the herd so that its mix of sizes stays realistic.
#   Reproductive efficiency: fitted with the seal on its own, so that it
#   follows the counts for 1961-2010 (an earlier fit), then divided by the
#   survival of pups when few are born (0.74, R/seal_pup_survival.R).
#   Pup capacity: pups born a year at which crowding stops recruitment; the
#   model has about 77 thousand born in 2010, when the counts were levelling
#   off.
seal_reproductive_efficiency <- 0.00196584086527668 / 0.74
seal_pup_capacity <- 8e4

# From 1993 these species are fished at their own rate. All trawl species
# share one effort series, which falls to a twelfth after 1993 because it
# follows the fleet that fished cod and haddock; but the closure was by
# species. For each, the catchability from 1993 is changed so that fishing
# mortality falls by as much as landings divided by survey biomass did
# between the calibration years and the years after the closure.
species_fished_at_own_rate <- c("Atlantic Cod", "Haddock", "Pollock", "Redfish Unseparated")
own_rate_starts <- 1993
years_after_closure <- 1994:2010

# Species left out of the fits and the scores: they are not well sampled by
# trawl.
species_without_survey_series <- c("Atlantic Herring", "Sand Lance", "Capelin")

# Fish whose seal preference is fitted in step 05, and where that search
# starts (a factor on the preference from step 04). Started from no change
# the search stalls for pollock and witch flounder, because a small change in
# preference barely moves a stock that seals hardly eat; these starting
# values came from two wider preliminary fits.
species_with_fitted_seal_preference <- c("Pollock", "Witch Flounder", "Longhorn Sculpin")
seal_preference_search_start <- c("Pollock" = 94.512022383062373,
                                  "Witch Flounder" = 16.049857993975120,
                                  "Longhorn Sculpin" = 0.292582158107559)

# Weight of the penalty that holds the fitted seal preferences at "no
# change" unless the fit gains from moving them:
# weight x mean(log10(factor)^2). 0.02 over ten species in the preliminary
# fits, kept the same for each species now that three are fitted.
seal_preference_penalty <- 0.006

# A species counts as lost when it falls below this fraction of its biomass
# in 1961 in the same run.
lost_below_fraction_of_1961 <- 0.01
