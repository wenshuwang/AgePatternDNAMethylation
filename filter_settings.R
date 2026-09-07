# aaCpG filtering settings ---------------------------------------------------
#
# Edit this one file to run a different threshold set. The default values are
# the revised 0.5 / 0.2 / 0.2 criteria requested for the new analysis.

agepattern_filter_settings <- list(
  # Coefficient in: allowed SD = coefficient * sqrt(beta * (1 - beta))
  sd_coefficient = 0.5,

  # aaCpG trend thresholds applied to age-specific mean beta values
  correlation_cutoff = 0.5,
  young_beta_change_cutoff = 0.2,
  old_beta_change_cutoff = 0.2,

  # A CpG may exceed its allowed SD at fewer than this many age points
  maximum_high_sd_age_points = 2L,

  # Preserve the original behavior of selecting the best 100 candidates when
  # fewer than 100 CpGs pass every threshold in an age window. These fallback
  # candidates are useful for sparse windows but do not necessarily pass all
  # three trend thresholds above.
  use_top_100_fallback = TRUE
)
