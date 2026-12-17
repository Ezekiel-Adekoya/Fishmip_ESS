# Density-dependent mortality on grey seal pups
#
# At Sable Island the survival of young seals fell as the colony grew: from
# 0.74 for the 1985-1989 cohorts to 0.33 for the 1998-2002 cohorts, while
# adult survival and birth rates did not change (den Heyer, Bowen & McMillan
# 2014, DFO Res. Doc. 2013/021; den Heyer & Bowen 2017, DFO Res. Doc.
# 2017/054). The DFO assessment models put the density dependence on pup
# survival for that reason, as a theta-logistic function (Hammill et al.,
# DFO Res. Docs 2017/052 and 2023/053).
#
# Here the driver is the number of pups born in the year (crowding on the
# colony). Of the pups born, the share that survives to join the population is
#
#     survival when few pups are born  x  (1 - (pups born / capacity) ^ theta)
#
# and never less than zero. This replaces mizer's Beverton-Holt limit (R_max)
# for the seal only; the fish keep theirs. The difference matters in long
# runs: under R_max the number of recruits levels off but never falls, so the
# seals keep growing towards R_max / mortality, about four times the 2010
# count. Under crowding, survival keeps falling as births rise, so pup
# production and seal numbers level off below the capacity.
#
#   survival when few pups are born: 0.74, the measured figure for the
#       1985-1989 cohorts. It only sets how the fitted reproductive
#       efficiency splits into births and survival.
#   theta: 2.4, fixed at that value in the DFO assessment of 2017 (Hammill et
#       al., DFO Res. Doc. 2017/052, after Trzcinski et al. 2006). The 2023
#       assessment (Res. Doc. 2023/053) uses a different form with an
#       estimated shape.
#   capacity: set in settings.R.
#
# In this model the NUMBER of seals is set from the counts every year, so
# pup survival does not decide how many seals there are. It decides how many
# young seals enter the herd each year, and so the herd's mix of sizes.
#
# Use:  params <- add_seal_pup_crowding(params, capacity)
# The function seal_pup_crowding_RDD must stay defined while the model is
# run, so every script that projects with it has to source this file.

seal_pup_survival_when_few <- 0.74
seal_pup_crowding_theta <- 2.4

# Share of pups surviving, given the number born in the year.
seal_pup_survival <- function(pups_born, capacity,
                              survival_when_few = seal_pup_survival_when_few,
                              theta = seal_pup_crowding_theta) {
  survival_when_few * pmax(1 - (pups_born / capacity)^theta, 0)
}

# mizer calls this to turn the young produced by every species into recruits.
# Fish: Beverton-Holt, as before. Seal: pups born times their survival.
seal_pup_crowding_RDD <- function(rdi, species_params, ...) {
  recruits <- mizer::BevertonHoltRDD(rdi = rdi, species_params = species_params, ...)
  is_seal <- species_params$species == "Grey Seal"
  recruits[is_seal] <- rdi[is_seal] *
    seal_pup_survival(rdi[is_seal], species_params$pup_capacity[is_seal])
  recruits
}

add_seal_pup_crowding <- function(params, capacity) {
  params@species_params$pup_capacity <- NA_real_
  params@species_params$pup_capacity[params@species_params$species == "Grey Seal"] <- capacity
  setRateFunction(params, "RDD", "seal_pup_crowding_RDD")
}
