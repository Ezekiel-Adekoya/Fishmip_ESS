# Seal predation on adult skates
#
# The seal in this model eats prey of about 20 g, so it takes almost no
# adult skate (3 kg and more). But the stock assessment for winter skate on
# the eastern Scotian Shelf (Swain, Jonsen & Myers 2006, DFO Res. Doc.
# 2006/004; DFO Sci. Advis. Rep. 2005/062) found that the natural mortality
# of adults (75 cm and longer) rose as grey seals increased:
#
#     1970s  0.06 a year      1980s  0.13      1990-2004  0.31
#
# and that adult mortality was positively related to seal abundance. Seals
# are thought to take large fish in pieces, not whole. Here that is added
# as a mortality on mature skates that is proportional to the number of
# seals in the model:
#
#     mortality of mature skates = mortality without seals
#                                  + mortality per thousand seals x seals
#
# The mortality without seals is from the straight line through the three
# published values against the seals feeding in the region in those years.
# The mortality per thousand seals is about a seventh of that line's: the
# largest at which both skates persist to 2100 with seals at their present
# number (settings.R). The
# seals are counted from the model at every time step, so the term follows
# whatever the seals do in a run: it is small before 1961 and in the runs
# with seals held at 1961.
#
#   Winter skate: the line replaces its background mortality at mature
#       sizes. Immature sizes keep the background mortality.
#   Thorny skate: no estimate was found for this region. It keeps its own
#       background mortality and is given the same mortality per thousand
#       seals. ASSUMED by analogy with winter skate.
#
# The skate removed this way is about 1 kt a year, against about 300 kt of
# fish the seals eat, so it is not added to the seals' food.
#
# Use:  params <- add_seal_predation_on_skates(params)
#       params <- add_seal_predation_on_skates(params, seals_thousand = 15)
# The second form is for a model that has no seal species yet (step 02): the
# seals are then a fixed number. The function at the bottom of this file
# must stay defined while the model is run, so every script that runs the
# model has to source this file.

add_seal_predation_on_skates <- function(params, seals_thousand = NULL) {
  species <- as.character(params@species_params$species)
  has_seal <- "Grey Seal" %in% species
  stopifnot(has_seal || !is.null(seals_thousand))
  skates <- c("Winter Skate", "Thorny Skate")
  # TRUE for the mature size classes of each skate (species x size).
  is_mature <- t(sapply(skates, function(skate) params@w >= params@species_params[skate, "w_mat"]))
  # Mortality of mature skates when there are no seals, as a change from the
  # background mortality the model already applies.
  background <- params@mu_b[skates, 1]
  without_seals <- c("Winter Skate" = winter_skate_adult_mortality_without_seals,
                     "Thorny Skate" = background[["Thorny Skate"]])
  params@other_params$other$seal_predation_on_skates <- list(
    skate_rows = match(skates, species), is_mature = is_mature,
    change_without_seals = without_seals - background,
    per_thousand_seals = skate_adult_mortality_per_thousand_seals,
    seal_row = if (has_seal) which(species == "Grey Seal") else NA,
    fixed_seals_thousand = if (has_seal) NA else seals_thousand)
  if (!inherits(params, "sealPredationOnSkates")) {
    params <- recordExtension(params, "sealPredationOnSkates")
  }
  params
}

# Thousands of seals the skate mortality responds to, given the abundances.
seals_for_skate_mortality <- function(params, n) {
  stored <- params@other_params$other$seal_predation_on_skates
  if (is.na(stored$seal_row)) return(stored$fixed_seals_thousand)
  sum(n[stored$seal_row, ] * params@dw) / 1000
}

# Mortality (a year) of mature skates from seals alone, by skate.
skate_mortality_from_seals <- function(params, n) {
  stored <- params@other_params$other$seal_predation_on_skates
  setNames(rep(stored$per_thousand_seals * seals_for_skate_mortality(params, n), 2),
           rownames(stored$is_mature))
}

projectMort.sealPredationOnSkates <- function(params, n, n_pp, n_other, t = 0,
                                              f_mort, pred_mort, ...) {
  mort <- NextMethod()
  stored <- params@other_params$other$seal_predation_on_skates
  from_seals <- stored$per_thousand_seals * seals_for_skate_mortality(params, n)
  for (i in seq_along(stored$skate_rows)) {
    row <- stored$skate_rows[i]
    mort[row, stored$is_mature[i, ]] <- mort[row, stored$is_mature[i, ]] +
      stored$change_without_seals[i] + from_seals
  }
  mort
}
