# Grey seal metabolism from measured energetics
#
# The seal was set up with Paper 2's fish-like metabolism (ks = 3.6, exponent
# 0.75) and therMizer's temperature effect cancelled at the reference
# temperature. That makes a 337 kg seal burn about 0.05 t of fish a year,
# 4% of what it assimilates, so nearly all its food went into growth: the
# model seal reached 150 kg in 1.2 years (about 5 years in real grey seals)
# and could live on a tenth of its food without starving.
#
# Here the seal's metabolism is set from measurements instead:
#
#   metabolic rate = 1.7 x Kleiber's basal rate, 293 kJ a day x (mass in kg)^0.75.
#       1.7 is the diving metabolic rate of captive adult and juvenile grey
#       seals relative to Kleiber (Sparling & Fedak 2004, J. Exp. Biol. 207:
#       1615-1624), recommended there for at-sea metabolism in ecosystem
#       models.
#   energy in the fish eaten: 5.5 kJ per gram wet weight. An assumed average
#       for a diet mostly of sand lance; not measured here.
#   share of the energy eaten that the seal can use (mizer's alpha): 0.8,
#       typical of phocid seals eating fish. Paper 2 had 0.6, a fish value.
#
#   energy in seal body tissue: 15 kJ per gram. mizer turns a gram of food
#       (as energy) into a gram of body, which is right for fish eating fish
#       but not for a seal: much of its body is blubber. 15 kJ/g is an
#       assumed average for a seal of about a third fat by mass (fat about
#       39 kJ/g, lean tissue about 5); not measured here. Without this the
#       seal reached maturity size in 1.4 years instead of about 5.
#       The same conversion applies when energy is short, so a seal in
#       deficit loses body mass (and starves) at the rate its tissue energy
#       allows.
#
# A seal is warm-blooded, so its metabolism does not follow water
# temperature: therMizer's temperature effect on metabolism is not applied to
# it. (Its effect on the seal's search rate is still cancelled at the
# reference temperature, as set in script 2.)
#
# How it is done: the seal's row of mizer's metabolism is set to zero, so
# therMizer and mizer work out the seal's energy without it, and the measured
# metabolism is then taken off. The function below must stay defined while
# the model is run, so every script that projects the model must source this
# file. Add this before starvation mortality, so that starvation sees the
# seal's full metabolism.

seal_metabolism_kleiber_multiple <- 1.7
fish_energy_kJ_per_g <- 5.5
seal_assimilation_efficiency <- 0.8
seal_tissue_energy_kJ_per_g <- 15

# Metabolism, in grams of fish a year (as energy), for seals of weight w grams.
seal_metabolism_g_per_year <- function(w) {
  seal_metabolism_kleiber_multiple * 293 * (w / 1000)^0.75 * 365 / fish_energy_kJ_per_g
}

add_seal_measured_metabolism <- function(params) {
  is_seal <- params@species_params$species == "Grey Seal"
  params@species_params$alpha[is_seal] <- seal_assimilation_efficiency
  given <- params@given_species_params
  given$alpha[given$species == "Grey Seal"] <- seal_assimilation_efficiency
  params@given_species_params <- given
  params@other_params$other$seal_metabolism <- seal_metabolism_g_per_year(params@w)
  metabolism <- params@metab
  metabolism[is_seal, ] <- 0
  params <- setMetabolicRate(params, metab = metabolism)
  if (!inherits(params, "sealMeasuredMetabolism")) {
    params <- recordExtension(params, "sealMeasuredMetabolism")
  }
  params
}

projectEReproAndGrowth.sealMeasuredMetabolism <- function(params, n, n_pp, n_other, t = 0,
                                                         encounter, feeding_level, ...) {
  e <- NextMethod()
  is_seal <- params@species_params$species == "Grey Seal"
  # Energy left after metabolism, still in grams of fish, turned into grams
  # of seal body.
  e[is_seal, ] <- (e[is_seal, ] - params@other_params$other$seal_metabolism) *
    fish_energy_kJ_per_g / seal_tissue_energy_kJ_per_g
  e
}
