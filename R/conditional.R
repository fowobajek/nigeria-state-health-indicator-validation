replicates <- 2000L
seed_base <- 20261212L
study <- file.path(OUT, "states")
models <- c("spatial", "nonspatial")

# Use the same state-by-residence strata and PSU fallback as design_frame(),
# reading only the 2024 individual recode. Keep PSUs with no eligible children.
evaluation_frame <- function() {
  ir <- raw(2024L, "IR")
  if (is.null(ir)) stop("Missing the 2024 individual recode cache.")
  cluster <- getn(ir, "v021")
  cluster[is.na(cluster)] <- getn(ir, "v001")[is.na(cluster)]
  state_code <- getn(ir, "sstate")
  residence <- getn(ir, "v025")
  stopifnot(all(is.finite(cluster)), all(is.finite(state_code)), all(residence %in% 1:2))
  frame <- unique(data.table(year = 2024L, psu = key(2024L, cluster),
                             strata = key(2024L, state_code, residence),
                             state = state_name(getlab(ir, "sstate"))))
  assert_unique(frame, "psu", "2024 evaluation frame")
  stopifnot(nrow(frame) == 1380L, uniqueN(frame$strata) == 74L,
            !anyNA(frame$state), uniqueN(frame$state) == 37L,
            all(frame[, uniqueN(strata), by = state]$V1 == 2L),
            all(frame[, .N, by = strata]$N >= 2L))
  frame
}

evaluation_inputs <- function() {
  frame <- evaluation_frame()
  children <- cohort("zero", 2024L)[, .(id, state, psu, y, wt)]
  assert_unique(children, "id", "2024 eligible children")
  ix <- match(children$psu, frame$psu)
  stopifnot(!anyNA(ix), all(children$state == frame$state[ix]),
            all(children$y %in% 0:1), all(is.finite(children$wt) & children$wt > 0))
  # Collapse once to sums per PSU. A single multiplier applies to all its children.
  totals <- children[, .(weight = sum(wt), cases = sum(wt * y)), by = psu]
  frame[, `:=`(weight = 0, cases = 0)]
  frame[totals, on = "psu", `:=`(weight = i.weight, cases = i.cases)]
  observed <- children[, .(n = .N, events = sum(y), psus = uniqueN(psu),
                           direct = wm(y, wt)), by = state]
  setorder(observed, state)
  reference <- fread(file.path(study, "Table_direct_estimates.csv"))[
    year == 2024L & outcome == "zero"]
  assert_unique(reference, "state", "2024 direct estimates")
  stopifnot(nrow(observed) == 37L, "FCT" %in% observed$state,
            setequal(observed$state, reference$state))
  reference <- reference[match(observed$state, reference$state)]
  stopifnot(all(observed$n == reference$n), all(observed$events == reference$events),
            all(observed$psus == reference$psus),
            max(abs(observed$direct - reference$prevalence)) < 1e-12)
  predictions <- fread(file.path(study, "Table_model_estimates.csv"))[outcome == "zero"]
  assert_unique(predictions, c("state", "model"), "fixed predictions")
  stopifnot(setequal(predictions$model, models))
  for (model_name in models) {
    convergence <- fread(file.path(study, paste0(model_name, "_convergence.csv")))
    pred <- predictions[model == model_name]
    stopifnot(isTRUE(convergence$convergence_pass), setequal(pred$state, observed$state),
              all(is.finite(pred$estimate) & pred$estimate >= 0 & pred$estimate <= 1))
    observed[[model_name]] <- pred$estimate[match(observed$state, pred$state)]
  }
  list(frame = frame, observed = observed)
}

# Each column of reference is one survey draw. Every draw weights the 37 areas
# equally. Compute each difference before taking percentiles, including RMSE.
score_draws <- function(reference, observed) {
  score <- function(prediction) {
    error <- prediction - reference
    mse <- colMeans(error^2)
    cbind(MSE = mse, RMSE = sqrt(mse), MAE = colMeans(abs(error)))
  }
  spatial <- score(observed$spatial)
  nonspatial <- score(observed$nonspatial)
  difference <- spatial - nonspatial
  cbind(spatial_MSE = spatial[, "MSE"], nonspatial_MSE = nonspatial[, "MSE"],
        spatial_minus_nonspatial_MSE = difference[, "MSE"],
        spatial_RMSE = spatial[, "RMSE"], nonspatial_RMSE = nonspatial[, "RMSE"],
        spatial_minus_nonspatial_RMSE = difference[, "RMSE"],
        spatial_MAE = spatial[, "MAE"], nonspatial_MAE = nonspatial[, "MAE"],
        spatial_minus_nonspatial_MAE = difference[, "MAE"])
}

run_evaluation <- function() {
  log_msg("Checking the 2024 survey frame, observed prevalences and fixed predictions.")
  inputs <- evaluation_inputs()
  frame <- inputs$frame
  observed <- inputs$observed
  state_index <- match(frame$state, observed$state)
  stopifnot(!anyNA(state_index))
  # rowsum returns groups in numeric order, matching observed$state.
  prevalence <- function(multiplier, draw_id) {
    sums <- rowsum(cbind(frame$cases, frame$weight) * multiplier, state_index, reorder = TRUE)
    if (any(!is.finite(sums)) || any(sums[, 2] <= 0)) {
      stop("Invalid or empty state denominator in draw ", draw_id,
           ". No areas or draws were dropped. No intervals exported.")
    }
    sums[, 1] / sums[, 2]
  }
  original <- prevalence(rep(1, nrow(frame)), 0L)
  stopifnot(max(abs(original - observed$direct)) < 1e-12)
  point <- score_draws(matrix(original, ncol = 1L), observed)[1, ]
  archived <- fread(file.path(study, "Table_primary_error.csv"))
  assert_unique(archived, "model", "original MSE")
  stopifnot(setequal(archived$model, models),
            max(abs(point[1:2] - archived$equal_state_MSE[match(models, archived$model)])) < 1e-12)
  log_msg("Verified 37 areas, 1,380 PSUs, 74 strata and both original MSEs.")

  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  ids <- seq_len(replicates)
  seeds <- seed_base + ids
  reference <- matrix(NA_real_, nrow(observed), replicates)
  for (b in ids) {
    # Within each stratum of n PSUs, sample n-1 with replacement and multiply
    # counts by n/(n-1). Use the same survey prevalence for both predictions.
    multiplier <- design_multipliers(frame, seeds[b], frame)
    reference[, b] <- prevalence(multiplier, b)
    if (b %% 100L == 0L) log_msg("Held-out 2024 survey bootstrap ", b, "/", replicates)
  }
  scores <- score_draws(reference, observed)
  stopifnot(nrow(scores) == replicates, all(is.finite(scores)),
            identical(names(point), colnames(scores)))
  limits <- apply(scores, 2L, quantile, probs = c(.025, .975), names = FALSE, type = 7L)
  summary <- data.table(target = names(point), estimate = unname(point),
                        lower_95 = unname(limits[1, ]), upper_95 = unname(limits[2, ]),
                        bootstrap_se = unname(apply(scores, 2L, sd)),
                        unit = rep(c("proportion squared", "proportion", "proportion"), each = 3L),
                        replicates = replicates, areas = nrow(observed),
                        uncertainty = "post hoc, 2024 survey only, fixed predictions")
  state_limits <- t(apply(reference, 1L, quantile, probs = c(.025, .975), names = FALSE))
  state_results <- cbind(observed, data.table(
    direct_lower_95 = state_limits[, 1], direct_upper_95 = state_limits[, 2],
    spatial_error_pp = 100 * (observed$spatial - observed$direct),
    nonspatial_error_pp = 100 * (observed$nonspatial - observed$direct)))
  draws <- cbind(data.table(replicate = ids, seed = seeds), as.data.table(scores))
  stopifnot(identical(names(draws), c("replicate", "seed", names(point))))
  design <- frame[, .(PSUs = .N, PSUs_with_eligible_children = sum(weight > 0)), by = .(state, strata)]

  # Publish only a complete set. Separate run directories protect previous exports.
  dest <- file.path(study, "posthoc_2024_evaluation")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  staging <- tempfile(".working_", tmpdir = dest)
  if (!dir.create(staging)) stop("Cannot create evaluation output directory.")
  on.exit(unlink(staging, recursive = TRUE), add = TRUE)
  write_csv(summary, file.path(staging, "Table_conditional_error_2024.csv"))
  write_csv(state_results, file.path(staging, "Table_state_errors_2024.csv"))
  write_csv(draws, file.path(staging, "paired_evaluation_draws.csv"))
  write_csv(design, file.path(staging, "survey_design_2024.csv"))

  release <- file.path(dest,paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_", Sys.getpid()))
  if(!file.rename(staging,release)) stop("Unable to publish conditional interval exports")
  release
}
