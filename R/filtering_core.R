# Core aaCpG calculations used by run_filtering.R.
#
# This file deliberately has no plotting dependencies. It implements the same
# statistics and selection rules as analysis/02_filtering_helpers.Rmd without
# loading ggpubr, ggplot2, ComplexHeatmap, or dplyr.

filtering_packages <- c("data.table", "foreach", "doParallel")
missing_filtering_packages <- filtering_packages[
  !vapply(filtering_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_filtering_packages)) {
  stop(
    "Install the filtering packages before running this file: ",
    paste(missing_filtering_packages, collapse = ", "),
    call. = FALSE
  )
}

# For each 20-year age window, calculate each CpG's age correlation, fitted
# absolute beta change, and number of age points exceeding the SD limit.
extractResults <- function(avg_matrix_path, sd_matrix_path, sd_coeff_cutoff) {
  B <- as.data.frame(data.table::fread(avg_matrix_path))
  S <- as.data.frame(data.table::fread(sd_matrix_path))

  rownames(B) <- B[, 1]
  B <- B[, -1, drop = FALSE]
  rownames(S) <- S[, 1]
  S <- S[, -1, drop = FALSE]

  results_full <- data.frame()

  for (start_age in seq(0, 60, by = 5)) {
    end_age <- start_age + 20
    print(paste0("Processing start age: ", start_age))

    matrix_ages <- as.numeric(gsub("age_", "", colnames(B)))
    des_cols <- which(matrix_ages >= start_age & matrix_ages <= end_age)
    sub_B <- B[, des_cols, drop = FALSE]
    sub_S <- S[, des_cols, drop = FALSE]
    age_sequence <- as.numeric(gsub("age_", "", colnames(sub_B)))

    corr_results <- apply(
      sub_B,
      1,
      function(x) stats::cor(x, age_sequence, use = "complete.obs")
    )

    calc_abs_change <- function(x, age_seq) {
      fit <- stats::lm(x ~ age_seq)
      start_pred <- stats::predict(fit, newdata = data.frame(age_seq = start_age))
      end_pred <- stats::predict(fit, newdata = data.frame(age_seq = end_age))
      abs(end_pred - start_pred)
    }
    abs_change_results <- apply(
      sub_B,
      1,
      function(x) calc_abs_change(x, age_sequence)
    )

    adj_avg <- sd_coeff_cutoff * sqrt(sub_B * (1 - sub_B))
    sub_S_matrix <- as.matrix(sub_S)
    is_above_threshold <-
      !is.na(adj_avg) & !is.na(sub_S_matrix) & (sub_S_matrix > adj_avg)
    sd_results <- rowSums(is_above_threshold, na.rm = TRUE)

    temp_results <- data.frame(corr_results, abs_change_results, sd_results)
    colnames(temp_results) <- c(
      paste0(start_age, "-", end_age, "-corr_res"),
      paste0(start_age, "-", end_age, "-abs_res"),
      paste0(start_age, "-", end_age, "-sd_res")
    )
    rownames(temp_results) <- rownames(sub_B)

    if (ncol(results_full) == 0) {
      results_full <- temp_results
    } else {
      results_full <- cbind(results_full, temp_results)
    }
  }

  results_full
}

# Parallel form of extractResults(), used for the male and female matrices.
extractResultsParallel <- function(avg_matrix_path, sd_matrix_path, sd_coeff_cutoff) {
  B <- as.data.frame(data.table::fread(avg_matrix_path))
  S <- as.data.frame(data.table::fread(sd_matrix_path))

  rownames(B) <- B[, 1]
  B <- B[, -1, drop = FALSE]
  rownames(S) <- S[, 1]
  S <- S[, -1, drop = FALSE]

  num_cores <- max(1L, min(parallel::detectCores() - 1L, 5L))
  cl <- parallel::makeCluster(num_cores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  doParallel::registerDoParallel(cl)
  `%dopar%` <- foreach::`%dopar%`

  results_list <- foreach::foreach(
    start_age = seq(0, 60, by = 5),
    .combine = "list",
    .multicombine = TRUE
  ) %dopar% {
    end_age <- start_age + 20
    matrix_ages <- as.numeric(gsub("age_", "", colnames(B)))
    des_cols <- which(matrix_ages >= start_age & matrix_ages <= end_age)
    sub_B <- B[, des_cols, drop = FALSE]
    sub_S <- S[, des_cols, drop = FALSE]
    age_sequence <- as.numeric(gsub("age_", "", colnames(sub_B)))

    corr_results <- apply(
      sub_B,
      1,
      function(x) stats::cor(x, age_sequence, use = "complete.obs")
    )

    calc_abs_change <- function(x, age_seq) {
      fit <- stats::lm(x ~ age_seq)
      start_pred <- stats::predict(fit, newdata = data.frame(age_seq = start_age))
      end_pred <- stats::predict(fit, newdata = data.frame(age_seq = end_age))
      abs(end_pred - start_pred)
    }
    abs_change_results <- apply(
      sub_B,
      1,
      function(x) calc_abs_change(x, age_sequence)
    )

    adj_avg <- sd_coeff_cutoff * sqrt(sub_B * (1 - sub_B))
    sub_S_matrix <- as.matrix(sub_S)
    is_above_threshold <-
      !is.na(adj_avg) & !is.na(sub_S_matrix) & (sub_S_matrix > adj_avg)
    sd_results <- rowSums(is_above_threshold, na.rm = TRUE)

    temp_results <- data.frame(corr_results, abs_change_results, sd_results)
    colnames(temp_results) <- c(
      paste0(start_age, "-", end_age, "-corr_res"),
      paste0(start_age, "-", end_age, "-abs_res"),
      paste0(start_age, "-", end_age, "-sd_res")
    )
    rownames(temp_results) <- rownames(sub_B)
    temp_results
  }

  do.call(cbind, results_list)
}

# Apply the active correlation, beta-change, and SD criteria. If fewer than
# 100 sites pass in a window, reproduce the original deterministic top-100
# fallback: pass SD, rank 1,000 by |r|, then rank 100 by beta change.
extract_sites <- function(
  results,
  filtered_cpg_list,
  gender,
  cor_threshold,
  abs_threshold_young,
  abs_threshold_old,
  sd_threshold,
  extra_filter = TRUE
) {
  results <- results[filtered_cpg_list, , drop = FALSE]
  significant_counts <- data.frame(
    age_window = character(),
    count = integer(),
    Gender = character(),
    sites = I(list()),
    stringsAsFactors = FALSE
  )

  for (i in seq(1, ncol(results), by = 3)) {
    window_name <- gsub("-corr_res", "", colnames(results)[i])
    end_age <- strtoi(substr(window_name, nchar(window_name) - 1, nchar(window_name)))
    corr_values <- results[, i]
    beta_changes <- results[, i + 1]
    sd_values <- results[, i + 2]

    first_filter <-
      !is.na(corr_values) &
      !is.na(sd_values) &
      abs(corr_values) >= cor_threshold &
      sd_values < sd_threshold

    beta_cutoff <- if (end_age <= 40) {
      abs_threshold_young
    } else {
      abs_threshold_old
    }
    selected_index <- which(
      first_filter & !is.na(beta_changes) & beta_changes >= beta_cutoff
    )

    if (extra_filter && length(selected_index) < 100L) {
      sd_eligible <- which(
        !is.na(corr_values) &
        !is.na(beta_changes) &
        !is.na(sd_values) &
        sd_values < sd_threshold
      )

      correlation_rank <- order(
        -abs(corr_values[sd_eligible]),
        rownames(results)[sd_eligible],
        na.last = NA
      )
      top_correlation <- sd_eligible[
        correlation_rank[seq_len(min(1000L, length(correlation_rank)))]
      ]

      beta_rank <- order(
        -beta_changes[top_correlation],
        rownames(results)[top_correlation],
        na.last = NA
      )
      selected_index <- top_correlation[
        beta_rank[seq_len(min(100L, length(beta_rank)))]
      ]
    }

    cpg_sites <- rownames(results)[selected_index]
    significant_counts <- rbind(
      significant_counts,
      data.frame(
        Age_Window = window_name,
        Count = length(cpg_sites),
        Gender = gender,
        CpG_Sites = I(list(cpg_sites))
      )
    )
  }

  significant_counts
}

convert_to_list_format <- function(significant_counts) {
  result_list <- list()
  for (i in seq_len(nrow(significant_counts))) {
    result_list[[significant_counts$Age_Window[i]]] <-
      significant_counts$CpG_Sites[[i]]
  }
  result_list
}
