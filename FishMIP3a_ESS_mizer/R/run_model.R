# Run the model through 1861-2010
#
# Steps 05 and 06 both run the model through the years, so the functions that
# do it are here. In order of use:
#
#   build_run_setup()        loads the calibrated model and everything a run
#                            needs: forcing, fishing effort, seal counts
#   spin_up_to_1961()        1861-1961, with seals near their 1960 number
#   run_from_1961()          1961 onwards, one year at a time, with the number
#                            of seals set from the counts at the start of each
#   run_model()              all of the above, and the results by year:
#                            biomass, catch, seal numbers and seal diet
#
# How seals are treated. The NUMBER of seals is an input: at the start of
# every year from 1961 the model's seals are scaled to that year's count
# (times the share of the herd feeding in the region), keeping their mix of
# sizes. What the seals EAT is worked out by the model: it depends on how
# many there are, how much each needs, and what prey is there.
#
# Taking seal numbers from outside the model, as abundance times the share of
# time spent in the area, with no effect of prey on seal numbers, is also
# what the cod assessment models of Neuenhoff et al. (2019) and Rossi et al.
# (2024) do.
#
# Needs settings.R, helpers.R and the five seal files in R/ to be sourced
# first.

# ---- Set up a run --------------------------------------------------------------

# Loads the calibrated model from step 04 and prepares everything the runs
# share. Returns a list; the other functions take it as `setup`.
#
# The model is calibrated once, to 1978-1981. Running it over other years
# needs only forcing for those years, not a new calibration. To run past
# 2010, give the temperature and plankton for the later years:
#   temperature_after_2010   a matrix with a row for each year from 2011 (row
#                            names are the years) and the two depth layers
#                            in columns, as in forcing/temperature_by_layer_1861_2010.csv
#   plankton_after_2010      a matrix with the same years in rows and log10
#                            numbers in each resource size class in columns,
#                            as step 00b writes
# The run then goes to the last year given. Without them, a run past 2010
# (years_after_2010 in settings.R) holds temperature and plankton at their
# averages for years_averaged_after_2010. Either way, effort after 2010 is
# held at its average for those years and seals stay at the average of the
# last eight counts; to use other effort, change the rows of
# setup$effort_by_year before running.
build_run_setup <- function(temperature_after_2010 = NULL, plankton_after_2010 = NULL) {
  forcing_given <- !is.null(temperature_after_2010)
  stopifnot(forcing_given == !is.null(plankton_after_2010))
  if (forcing_given) {
    stopifnot(identical(rownames(temperature_after_2010), rownames(plankton_after_2010)),
              identical(as.integer(rownames(temperature_after_2010)),
                        2010L + seq_len(nrow(temperature_after_2010))))
    years_after_2010 <- nrow(temperature_after_2010)
  }
  calibrated <- readRDS(need_file("FishMIP3a_ESS_mizer/output/calibrated_model.rds", "step 04"))
  params <- calibrated$params
  all_species <- as.character(params@species_params$species)
  fish <- setdiff(all_species, "Grey Seal")
  last_year <- 2010 + years_after_2010

  # Seal counts, thousands, by year.
  counts_table <- read.csv("FishMIP3a_ESS_mizer/inputs/grey_seal_counts.csv")
  seal_counts <- setNames(counts_table$seals_thousand, counts_table$year)

  # Fishing effort by gear and year, 1861-2010, as in the main pipeline.
  effort_table <- read.csv("FishMIP3a_ESS_mizer/inputs/effort_forcing_1861_2010.csv", check.names = FALSE)
  effort_by_year <- as.matrix(effort_table[, names(params@initial_effort)])
  rownames(effort_by_year) <- effort_table$year

  # Fishing by species from 1993 (see species_fished_at_own_rate in
  # settings.R): the factor on each named species' catchability.
  landings <- readRDS("FishMIP3a_ESS_mizer/inputs/landings.rds")
  survey <- readRDS("FishMIP3a_ESS_mizer/inputs/survey_biomass.rds")
  # Landings of a species over its survey biomass, summed over the years given.
  landings_over_survey <- function(species, years) {
    sum(landings[[species]][landings$Year %in% years], na.rm = TRUE) /
      sum(survey$Biomass[survey$Species == species & survey$Year %in% years])
  }
  gear_table <- as.data.frame(gear_params(params))
  own_rate_gear <- character(0)
  own_rate_factor <- numeric(0)
  for (species in species_fished_at_own_rate) {
    gear <- as.character(gear_table$gear[gear_table$species == species])
    stopifnot(length(gear) == 1)
    change_in_landings_rate <- landings_over_survey(species, years_after_closure) /
      landings_over_survey(species, calibration_years)
    change_in_effort <- mean(effort_by_year[as.character(years_after_closure), gear]) /
      mean(effort_by_year[as.character(calibration_years), gear])
    own_rate_gear[species] <- gear
    own_rate_factor[species] <- change_in_landings_rate / change_in_effort
  }

  # The directed skate fishery (settings.R): the gear that takes each skate.
  skate_gear <- sapply(c("Thorny Skate", "Winter Skate"), function(species) {
    gear <- as.character(gear_table$gear[gear_table$species == species])
    stopifnot(length(gear) == 1)
    gear
  })

  # After 2010 every year is given the average of a series over
  # years_averaged_after_2010.
  carry_on_at_average <- function(by_year) {
    if (years_after_2010 == 0) return(by_year)
    average <- colMeans(by_year[as.character(years_averaged_after_2010), , drop = FALSE])
    later_years <- matrix(average, nrow = years_after_2010, ncol = ncol(by_year), byrow = TRUE,
                          dimnames = list(2011:last_year, colnames(by_year)))
    extended <- rbind(by_year, later_years)
    names(dimnames(extended)) <- names(dimnames(by_year))
    extended
  }
  effort_by_year <- carry_on_at_average(effort_by_year)

  # Temperature and plankton for every year of the run: the series to 2010,
  # then the years given, or the averages carried on.
  join_years <- function(to_2010, after) {
    joined <- rbind(to_2010, after)
    names(dimnames(joined)) <- names(dimnames(to_2010))
    joined
  }
  if (forcing_given) {
    temperature_by_year <- join_years(
      calibrated$temperature_by_year,
      temperature_after_2010[, colnames(calibrated$temperature_by_year), drop = FALSE])
    # Size classes above the resource's largest hold none (-100).
    sizes_missing <- ncol(calibrated$plankton_by_year) - ncol(plankton_after_2010)
    stopifnot(sizes_missing >= 0)
    plankton_after_2010 <- cbind(plankton_after_2010,
                                 matrix(-100, nrow(plankton_after_2010), sizes_missing))
    colnames(plankton_after_2010) <- colnames(calibrated$plankton_by_year)
    plankton_by_year <- join_years(calibrated$plankton_by_year, plankton_after_2010)
  } else {
    temperature_by_year <- carry_on_at_average(calibrated$temperature_by_year)
    plankton_by_year <- carry_on_at_average(calibrated$plankton_by_year)
  }

  # The model with temperature and plankton changing from year to year.
  model <- quietly(upgradeTherParams(
    params, ocean_temp = temperature_by_year,
    n_pp_array = plankton_by_year,
    vertical_migration_array = calibrated$time_in_layer, exposure_array = calibrated$exposure,
    aerobic_effect = TRUE, metabolism_effect = TRUE))
  stopifnot(!anyNA(scaled_temp_effect(model, 1861)),
            isTRUE(all.equal(model@search_vol, params@search_vol)))
  # Fish and seals that cannot cover their metabolism die of hunger. No effect
  # in the calibrated state.
  model <- add_starvation_mortality(model)
  # Mature skates die faster the more seals there are.
  model <- add_seal_predation_on_skates(model)
  # The seal's preference shifts with prey availability, measured against the
  # calibrated state, where the shift is nil.
  model <- add_seal_prey_switching(model, reference_n = params@initial_n)

  list(calibrated_params = params, model = model, all_species = all_species, fish = fish,
       fitted_species = setdiff(fish, species_without_survey_series),
       is_seal = all_species == "Grey Seal",
       fish_size_bins = (length(params@w_full) - length(params@w) + 1):length(params@w_full),
       seal_counts = seal_counts, seals_after_last_count = mean(tail(seal_counts, 8)),
       effort_by_year = effort_by_year, own_rate_gear = own_rate_gear,
       own_rate_factor = own_rate_factor, skate_gear = skate_gear, last_year = last_year)
}

# Thousands of seals in an abundance array (species x size).
seals_in_abundance <- function(setup, abundance) {
  sum(abundance["Grey Seal", ] * setup$calibrated_params@dw) / 1000
}

# Thousands of seals feeding in the region in a year. `seals` is "counts"
# (follow the counts; after the last count, the average of the last eight) or
# "held at 1961" (the 1961 count in every year: no seal recovery).
seals_feeding_in_region <- function(setup, year, seals) {
  if (seals == "held at 1961") year <- 1961
  counted <- if (as.character(year) %in% names(setup$seal_counts)) {
    setup$seal_counts[[as.character(year)]]
  } else setup$seals_after_last_count
  counted * seal_share_feeding_in_region
}

# Fishing effort for a run: the effort forcing, or none.
effort_for <- function(setup, fished) {
  effort <- setup$effort_by_year
  if (!fished) effort[] <- 0
  effort
}

# The model with seal births as used from 1961 (see settings.R): the seal's
# reproductive efficiency, and density-dependent survival of pups in place of
# its recruitment limit. Births keep young seals entering the herd so its mix
# of sizes stays realistic; they do not set its numbers.
with_seal_births <- function(model) {
  model@species_params$erepro[model@species_params$species == "Grey Seal"] <-
    seal_reproductive_efficiency
  add_seal_pup_crowding(model, capacity = seal_pup_capacity)
}

# The model with the seal's preference for each named species multiplied by
# its fitted factor (step 05).
with_seal_preference_factors <- function(model, factors) {
  model@interaction["Grey Seal", names(factors)] <-
    model@interaction["Grey Seal", names(factors)] * factors
  model
}

# ---- Spin up, 1861-1961 --------------------------------------------------------

# Runs a model through 1861-1961 with seals near their 1960 number and returns
# the state at the start of 1961.
#
# The model is calibrated to 1978-1981, a heavily fished state, so a run that
# starts 1861 from that state spends decades moving to the state its own
# fishing and seals give. With `pre_run_passes`, the years 1861-1961 are gone
# through up to that many times first, each pass starting where the last one
# ended, and stopping early once no species changes by more than 1% over a
# pass. The effort before 1961 repeats every 10 years, so a pass of 100 years
# ends at the same point of that cycle as 1861.
spin_up_to_1961 <- function(setup, model, fished, pre_run_passes) {
  effort <- effort_for(setup, fished)[as.character(1861:1961), ]
  calibrated <- setup$calibrated_params
  seals_in_1960 <- setup$seal_counts[["1960"]] * seal_share_feeding_in_region
  seal_scale <- seals_in_1960 / seals_in_thousands(calibrated)
  # Before 1961 the seals look after their own numbers, held near the 1960
  # count by their recruitment limit.
  model@species_params$R_max[setup$is_seal] <-
    calibrated@species_params$R_max[setup$is_seal] * seal_scale
  model@initial_n["Grey Seal", ] <- calibrated@initial_n["Grey Seal", ] * seal_scale
  run_1861_to_1961 <- function(start_model) {
    quietly(project(start_model, effort = effort, progress_bar = FALSE))
  }
  for (pass in seq_len(pre_run_passes)) {
    pre_run <- run_1861_to_1961(model)
    biomass_before <- getBiomass(model)
    model@initial_n[] <- pre_run@n[dim(pre_run@n)[1], , ]
    # the seals go back to their 1960 number, as at the start of the run
    model@initial_n["Grey Seal", ] <- model@initial_n["Grey Seal", ] *
      seals_in_1960 / seals_in_thousands(model)
    model@initial_n_pp[] <- pre_run@n_pp[dim(pre_run@n_pp)[1], ]
    change <- getBiomass(model) / biomass_before
    if (max(abs(log(change))) < 0.01) break      # settled
  }
  simulation <- run_1861_to_1961(model)
  list(simulation = simulation,
       abundance = simulation@n[dim(simulation@n)[1], , ],
       resource = simulation@n_pp[dim(simulation@n_pp)[1], ])
}

# ---- Run from 1961 -------------------------------------------------------------

# Runs a model from the 1961 state to `run_to`, one year at a time. At the
# start of each year the seals are scaled to the number feeding in the region
# that year. Returns one simulation for each year.
run_from_1961 <- function(setup, model, start, fished, seals, run_to) {
  effort <- effort_for(setup, fished)
  model <- with_seal_births(model)
  size_class_weights <- setup$calibrated_params@dw
  abundance <- start$abundance
  resource  <- start$resource
  year_simulations <- list()
  for (year in 1961:(run_to - 1)) {
    abundance["Grey Seal", ] <- abundance["Grey Seal", ] *
      seals_feeding_in_region(setup, year, seals) / seals_in_abundance(setup, abundance)
    year_model <- model
    if (year >= own_rate_starts) {
      for (species in names(setup$own_rate_factor)) {
        gear <- setup$own_rate_gear[[species]]
        year_model@catchability[gear, species] <- year_model@catchability[gear, species] *
          setup$own_rate_factor[[species]]
      }
    }
    # In the years of the directed skate fishery both skates are fished at
    # its rate, whatever the effort of the gear.
    if (fished && year %in% skate_directed_fishery_years) {
      for (species in names(setup$skate_gear)) {
        gear <- setup$skate_gear[[species]]
        year_model@catchability[gear, species] <-
          skate_directed_fishery_mortality / effort[as.character(year), gear]
      }
    }
    year_model@initial_n[]    <- abundance
    year_model@initial_n_pp[] <- resource
    simulation <- quietly(project(year_model,
                                  effort = effort[as.character(c(year, year + 1)), ],
                                  progress_bar = FALSE))
    year_simulations[[length(year_simulations) + 1]] <- simulation
    abundance <- simulation@n[dim(simulation@n)[1], , ]
    resource  <- simulation@n_pp[dim(simulation@n_pp)[1], ]
  }
  year_simulations
}

# One row for each year from a list of one-year simulations: the value at the
# start of each year, and with `include_last_year` the value at the end of
# the last one too. `per_simulation` turns a simulation into a matrix with a
# row for each time.
values_by_year <- function(year_simulations, per_simulation, include_last_year = TRUE) {
  rows <- t(sapply(year_simulations, function(simulation) per_simulation(simulation)[1, ]))
  first_year <- as.integer(dimnames(year_simulations[[1]]@n)[[1]][1])
  last_year <- first_year + length(year_simulations) - 1
  if (include_last_year) {
    last_run <- per_simulation(year_simulations[[length(year_simulations)]])
    rows <- rbind(rows, last_run[nrow(last_run), ])
    last_year <- last_year + 1
  }
  rownames(rows) <- first_year:last_year
  rows
}
# The same for values at size: an array of years by species by size.
# `per_simulation` turns a simulation into an array of time by species by size.
sizes_by_year <- function(year_simulations, per_simulation) {
  first_of_each <- lapply(year_simulations, function(simulation) per_simulation(simulation)[1, , ])
  last_run <- per_simulation(year_simulations[[length(year_simulations)]])
  slices <- c(first_of_each, list(last_run[dim(last_run)[1], , ]))
  first_year <- as.integer(dimnames(year_simulations[[1]]@n)[[1]][1])
  array(unlist(slices), dim = c(dim(slices[[1]]), length(slices)),
        dimnames = c(dimnames(slices[[1]]), list(year = first_year + seq_along(slices) - 1))) |>
    aperm(c(3, 1, 2))
}
# Biomass of each species (g), and catch of each species summed over gears
# (g a year), at each time of a simulation.
biomass_in <- function(simulation) getBiomass(simulation)
catch_in <- function(simulation) apply(getYieldGear(simulation), c(1, 3), sum)

# ---- Run and summarise ---------------------------------------------------------

# kt of each fish species the seals eat in a year, given the state that year.
fish_eaten_by_seals <- function(setup, model, abundance, resource, year) {
  params <- setup$calibrated_params
  pred_rate <- quietly(getPredRate(model, n = abundance, n_pp = resource, t = year))[
    "Grey Seal", setup$fish_size_bins]
  preference <- seal_preference_now(model, abundance)["Grey Seal", ]
  eaten <- sapply(setup$fish, function(species)
    sum(preference[species] * pred_rate * abundance[species, ] * params@w * params@dw)) / 1e9
  # Mature skates the seals take in pieces (R/seal_predation_on_skates.R).
  from_seals <- skate_mortality_from_seals(model, abundance)
  is_mature <- model@other_params$other$seal_predation_on_skates$is_mature
  for (skate in names(from_seals)) {
    eaten[skate] <- eaten[skate] + from_seals[[skate]] *
      sum(abundance[skate, is_mature[skate, ]] * (params@w * params@dw)[is_mature[skate, ]]) / 1e9
  }
  eaten
}

# All the food a seal eats divided by what it needs to cover its metabolism,
# averaged over the seals in a year. At 1 nothing is left for growth or pups.
seal_food_over_need_in <- function(setup, model, abundance, resource, year) {
  params <- setup$calibrated_params
  encounter <- quietly(getEncounter(model, n = abundance, n_pp = resource, t = year))
  feeding_level <- quietly(getFeedingLevel(model, n = abundance, n_pp = resource, t = year))
  food <- (1 - feeding_level["Grey Seal", ]) * encounter["Grey Seal", ]
  need <- seal_metabolism_g_per_year(params@w) / seal_assimilation_efficiency
  seals_at_size <- abundance["Grey Seal", ] * params@dw
  sum(food / need * seals_at_size) / sum(seals_at_size)
}

# Runs the model from 1861 to `run_to` and returns its results by year.
#   fished            TRUE: the effort forcing. FALSE: no fishing.
#   seals             "counts" or "held at 1961".
#   seal_preference_factors   the fitted values from step 05 (NULL leaves
#                     them out).
run_model <- function(setup, fished, seals, pre_run_passes,
                      seal_preference_factors = NULL,
                      run_to = setup$last_year) {
  model <- setup$model
  if (!is.null(seal_preference_factors)) {
    model <- with_seal_preference_factors(model, seal_preference_factors)
  }
  start <- spin_up_to_1961(setup, model, fished, pre_run_passes)
  year_simulations <- run_from_1961(setup, model, start, fished, seals, run_to)

  # 1861-1960 from the spin-up, then the start of each year, then the end of
  # the last one.
  before_1961 <- function(per_simulation) {
    values <- per_simulation(start$simulation)
    values[-nrow(values), , drop = FALSE]
  }
  biomass <- rbind(before_1961(biomass_in), values_by_year(year_simulations, biomass_in))
  catch <- rbind(before_1961(catch_in), values_by_year(year_simulations, catch_in))[, setup$fish]

  # The state at the start of each year from 1961, for what the seals eat.
  model_with_births <- with_seal_births(model)
  years_from_1961 <- 1961:run_to
  state_in <- function(year) {
    index <- min(year - 1960, length(year_simulations))
    simulation <- year_simulations[[index]]
    abundance <- simulation@n[as.character(year), , ]
    # The last year is the end of the last one-year run, so its seals have
    # not yet been set to that year's number as every other year's have.
    if (year == run_to) {
      abundance["Grey Seal", ] <- abundance["Grey Seal", ] *
        seals_feeding_in_region(setup, year, seals) / seals_in_abundance(setup, abundance)
    }
    list(n = abundance, n_pp = simulation@n_pp[as.character(year), ])
  }
  eaten <- t(sapply(years_from_1961, function(year) {
    state <- state_in(year)
    fish_eaten_by_seals(setup, model_with_births, state$n, state$n_pp, year)
  }))
  rownames(eaten) <- years_from_1961
  seal_numbers <- sapply(years_from_1961, function(year) seals_in_abundance(setup, state_in(year)$n))
  names(seal_numbers) <- years_from_1961
  years_checked <- unique(c(1980, 2010, run_to))
  seal_food_over_need <- sapply(years_checked, function(year) {
    state <- state_in(year)
    seal_food_over_need_in(setup, model_with_births, state$n, state$n_pp, year)
  })
  names(seal_food_over_need) <- years_checked

  # Values at size for every year: 1861-1960 from the spin-up, then the start
  # of each year from 1961. Years x species x size.
  at_size_all_years <- function(per_simulation) {
    spin_up <- per_simulation(start$simulation)
    spin_up <- spin_up[-dim(spin_up)[1], , ]
    from_1961 <- sizes_by_year(year_simulations, per_simulation)
    years <- c(dimnames(spin_up)[[1]], dimnames(from_1961)[[1]])
    joined <- array(c(aperm(spin_up, c(2, 3, 1)), aperm(from_1961, c(2, 3, 1))),
                    dim = c(dim(spin_up)[2:3], length(years)),
                    dimnames = c(dimnames(from_1961)[2:3], list(year = years)))
    aperm(joined, c(3, 1, 2))
  }

  list(fished = fished, seals = seals, biomass = biomass, catch = catch,
       seal_numbers = seal_numbers, eaten = eaten, seal_food_over_need = seal_food_over_need,
       # For the FishMIP outputs (step 08): abundance at size (numbers per
       # gram) and fishing mortality at size (a year), by year from 1861.
       abundance_at_size = at_size_all_years(function(simulation) simulation@n),
       fishing_mortality_at_size = at_size_all_years(getFMort),
       # The size classes those two are given at: body weight (g) and the
       # width of each class (g), so the saved simulations can be used
       # without the model.
       size_class_weight_g = setup$calibrated_params@w,
       size_class_width_g = setup$calibrated_params@dw)
}
