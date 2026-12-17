# Small functions shared by the numbered scripts.

# Size selectivity of the "Seals" gear in the starting model (Adekoya et al.
# 2026): a log-normal preference around a prey weight. The gear is removed in
# step 03, but mizer looks this function up by name whenever a model that
# still has the gear is loaded or changed (steps 00b to 02).
gaussian_sizeweight <- function(w, species_params, w_opt, sigma, ...) {
  exp(-0.5 * ((log(w) - log(w_opt)) / sigma)^2)
}

# Runs an expression without mizer's warnings and messages.
quietly <- function(expression) suppressWarnings(suppressMessages(expression))

# Settles a model to a steady state, keeping each species' reproductive
# efficiency (erepro) as it is.
solve_steady <- function(params) {
  quietly(steady(params, t_max = 300, progress_bar = FALSE, preserve = "erepro"))
}

# Number of seals in a model's starting state, in thousands.
seals_in_thousands <- function(params) {
  sum(params@initial_n["Grey Seal", ] * params@dw) / 1000
}

# Stops with a clear message if a file made by an earlier step is missing.
need_file <- function(path, made_by) {
  if (!file.exists(path)) stop(path, " is missing: run ", made_by, " first", call. = FALSE)
  path
}
