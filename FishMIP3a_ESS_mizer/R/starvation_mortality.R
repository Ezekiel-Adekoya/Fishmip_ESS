# Starvation mortality for fish and seals
#
# In plain mizer an animal that takes in less energy than its metabolism
# needs stops growing and stops reproducing, but it does not die of hunger.
# Here it does. When the energy left after metabolism (mizer's "e") is
# negative, the animal dies at a rate of
#
#     energy deficit / (reserve fraction x body weight)      per year
#
# the form used in the mizer literature for starvation. The animal can live
# off its reserves for a while; the larger the deficit relative to the
# reserves, the faster it dies. When e is zero or positive the rate is zero,
# so the term has no effect where species are fed well enough, which they
# are in the calibrated state.
#
#   reserve fraction, fish: 0.1 of body weight.
#   reserve fraction, grey seal: 0.3 of body weight. Grey seals carry about a
#       quarter to two fifths of their mass as blubber. Both values are
#       assumptions, not fitted.
#
# Use:  params <- add_starvation_mortality(params)
# The functions below must stay defined while the model is run, so every
# script that projects with starvation has to source this file.

fish_reserve_fraction <- 0.1
seal_reserve_fraction <- 0.3

add_starvation_mortality <- function(params, fish_reserve = fish_reserve_fraction,
                                     seal_reserve = seal_reserve_fraction) {
  reserve <- ifelse(params@species_params$species == "Grey Seal", seal_reserve, fish_reserve)
  params@other_params$other$starvation <- list(
    reserve_weight = outer(reserve, params@w),     # species x size, in grams
    # The energy worked out earlier in the same time step is kept here, so it
    # does not have to be worked out again for the mortality. An environment
    # is shared by every copy of the model, which is what is wanted.
    latest = new.env())
  if (!inherits(params, "starvationMortality")) {
    params <- recordExtension(params, "starvationMortality")
  }
  params
}

# Starvation mortality, species x size, given the energy left after metabolism.
starvation_mortality_from <- function(params, e) {
  pmax(-e, 0) / params@other_params$other$starvation$reserve_weight
}

projectEReproAndGrowth.starvationMortality <- function(params, n, n_pp, n_other, t = 0,
                                                      encounter, feeding_level, ...) {
  e <- NextMethod()
  latest <- params@other_params$other$starvation$latest
  latest$n <- n
  latest$e <- e
  e
}

projectMort.starvationMortality <- function(params, n, n_pp, n_other, t = 0,
                                            f_mort, pred_mort, ...) {
  mort <- NextMethod()
  latest <- params@other_params$other$starvation$latest
  # Use the energy from this time step if it was for these abundances;
  # otherwise (a call from outside a projection) work it out.
  e <- if (!is.null(latest$n) && identical(latest$n, n)) latest$e
       else getEReproAndGrowth(params, n = n, n_pp = n_pp, n_other = n_other, t = t)
  mort + starvation_mortality_from(params, e)
}
