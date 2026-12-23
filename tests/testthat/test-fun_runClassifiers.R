test_that("runClassifiers is deterministic within the same OS", {
  # This test ensures that runClassifiers() produces identical results
  # when run multiple times under the same conditions, OS, and R environment.
  # This is important for reproducibility: any hidden or uncontrolled sources
  # of randomness would break this expectation.
  #
  # Note: Due to numeric library and platform differences, it is expected that
  # results may differ between operating systems (e.g., macOS vs. Windows/Linux).
  # However, repeated runs on the *same* OS with the same seed and package versions
  # must produce identical outputs.

  # Load test datasets into a temporary environment for reproducibility
  test_env <- load_test_data("acc.count", "acc.clin", package = "TENTACLES")

  # Access the count matrix and clinical data
  acc.count <- test_env$acc.count
  acc.clin <- test_env$acc.clin

  # Keep only the first 100 genes to reduce test runtime
  acc.count <- acc.count[, 1:100]

  # Preprocess the data (including normalization and batch correction)
  pp <- preProcess(acc.count, acc.clin,
                   is.normalized = FALSE, batch = "patient.gender", plot = FALSE
  )

  # Ensure a high memory limit for future globals (for compatibility)
  withr::with_options(
    new = list(future.globals.maxSize = 2 * 1024^3),
    code = {
      # Run runClassifiers() twice in the exact same environment and configuration
      # This should produce identical results on the same OS, seed, and package versions
      res1 <- runClassifiers(pp,
                             models = c("bag_mlp", "rand_forest"),
                             selector.recipes = c("boruta", "roc"),
                             filter = TRUE, downsample = TRUE, plot = FALSE,
                             parallel = FALSE
      )
      res2 <- runClassifiers(pp,
                             models = c("bag_mlp", "rand_forest"),
                             selector.recipes = c("boruta", "roc"),
                             filter = TRUE, downsample = TRUE, plot = FALSE,
                             parallel = FALSE
      )
    }
  )

  # Assert that both results are strictly identical (deterministic within OS)
  expect_equal(res1, res2)
})

test_that("runClassifiers is deterministic with all options enabled (heavy test)", {
  # This test ensures that runClassifiers() returns identical results
  # when run twice with all models and selectors enabled, under the same
  # OS, seed, and R environment. This checks for hidden randomness or
  # non-determinism in complex pipelines.
  #
  # Note: Results may still differ across operating systems, but must be
  # identical on repeated runs within the same OS and environment.

  # Skip heavy tests on CRAN and unless explicitly requested
  skip_on_cran()
  skip_if(Sys.getenv("RUN_HEAVY_TESTS") != "true")
  # Suggested packages needed by some models and selectors
  for (pkg in c("xgboost", "bonsai", "lightgbm", "plsmod", "mixOmics", "earth",
                "FSelectorRcpp", "praznik")) {
    skip_if_not_installed(pkg)
  }

  # Load test datasets into a temporary environment
  test_env <- load_test_data("acc.count", "acc.clin", package = "TENTACLES")
  acc.count <- test_env$acc.count
  acc.clin <- test_env$acc.clin

  # Keep 1500 genes for a realistic heavy test
  acc.count <- acc.count[, 1:1500]

  # Preprocess the data
  pp <- preProcess(acc.count, acc.clin,
                   is.normalized = FALSE, batch = "patient.gender", plot = FALSE
  )

  all_models <- c(
    "xgboost", "bag_tree", "lightGBM",
    "pls", "logistic", "C5_rules", "mars", "bag_mars", "mlp",
    "bag_mlp", "decision_tree", "rand_forest", "svm_linear",
    "svm_poly", "svm_rbf"
  )

  all_selectors <- rep(c("boruta", "roc", "infgain", "mrmr", "corr"), each = 3)

  withr::with_options(
    new = list(future.globals.maxSize = 2 * 1024^3),
    code = {
      # Run twice under identical conditions
      res1 <- runClassifiers(pp,
                             models = all_models,
                             selector.recipes = all_selectors,
                             filter = TRUE, downsample = TRUE, plot = FALSE,
                             parallel = FALSE
      )
      res2 <- runClassifiers(pp,
                             models = all_models,
                             selector.recipes = all_selectors,
                             filter = TRUE, downsample = TRUE, plot = FALSE,
                             parallel = FALSE
      )
    }
  )

  # Assert strict equality (deterministic within OS)
  expect_equal(res1, res2)
})

test_that("make_tricky_pp keeps the non-syntactic names through preProcess", {
  pp <- make_tricky_pp()
  expect_true(all(tricky_names %in% colnames(pp@processed$adjusted.data)))
})

test_that("runClassifiers fits every workflow when feature names are non-syntactic", {
  skip_if_not_installed("FSelectorRcpp")
  skip_if_not_installed("earth")
  # Formula-based components (colino's infgain selector, baguette's bag_tree
  # and bag_mars) parse "HLA-B" as "HLA - B" and fail during tuning.
  pp <- make_tricky_pp()

  rc <- runClassifiers(pp,
                       models = c("decision_tree", "bag_tree", "bag_mars", "mlp"),
                       selector.recipes = c("infgain", "base", "base", "base"),
                       n = 2, v = 3, nsim = 1,
                       filter = FALSE, plot = FALSE, parallel = FALSE
  )

  expect_setequal(
    names(rc@models.info),
    c("decision_tree_infgain", "bag_tree_base", "bag_mars_base", "mlp_base")
  )
})

test_that("runClassifiers fits engines that may reject non-ASCII column names", {
  skip_if_not_installed("xgboost")
  skip_if_not_installed("bonsai")
  skip_if_not_installed("lightgbm")
  pp <- make_tricky_pp()

  rc <- runClassifiers(pp,
                       models = c("xgboost", "C5_rules", "lightGBM"),
                       selector.recipes = c("base", "base", "base"),
                       n = 2, v = 3, nsim = 1,
                       filter = FALSE, plot = FALSE, parallel = FALSE
  )

  expect_setequal(
    names(rc@models.info),
    c("xgboost_base", "C5_rules_base", "lightGBM_base")
  )
})

test_that("calculate_vip computes variable importances for xgboost, lightGBM and mars", {
  # vip::vi() forwards extra arguments to the engine's importance function;
  # xgb.importance, lgb.importance and evimp reject unknown ones, and the
  # model was then silently left out of model.features.
  # Fixed hyperparameters: tuned fits on small data can have no splits and
  # legitimately no important features.
  skip_if_not_installed("xgboost")
  skip_if_not_installed("bonsai")
  skip_if_not_installed("lightgbm")
  skip_if_not_installed("earth")
  loadNamespace("bonsai")

  data <- make_tricky_pp()@processed$adjusted.data
  outcome_col <- match("class", colnames(data))
  colnames(data)[-outcome_col] <- names(encode_feature_names(colnames(data)[-outcome_col]))
  rec <- recipes::recipe(class ~ ., data = data)

  specs <- list(
    xgboost = parsnip::boost_tree(trees = 20, min_n = 5) |>
      parsnip::set_engine("xgboost"),
    lightGBM = parsnip::boost_tree(trees = 20, min_n = 5) |>
      parsnip::set_engine("lightgbm"),
    mars = parsnip::mars() |>
      parsnip::set_engine("earth")
  )
  fits <- lapply(specs, function(spec) {
    wf <- workflows::workflow(rec, parsnip::set_mode(spec, "classification"))
    withr::with_seed(123, parsnip::fit(wf, data = data))
  })

  vip_list <- calculate_vip(fits,
                            test_x = data[, -outcome_col], test_y = data$class,
                            n_sim = 1, parallel = FALSE)

  expect_setequal(names(vip_list), names(specs))
})

test_that("runClassifiers returns variable importances with the original feature names", {
  # Some engines escape non-syntactic names in their importance output
  # (e.g. mlp returns `HLA-B` with backticks), so features no longer match
  # the input column names.
  pp <- make_tricky_pp()

  rc <- runClassifiers(pp,
                       models = c("mlp", "rand_forest"),
                       selector.recipes = c("base", "base"),
                       n = 2, v = 3, nsim = 1,
                       filter = FALSE, plot = FALSE, parallel = FALSE
  )

  all_features <- unique(unlist(lapply(rc@model.features, function(x) x$Variable)))
  expect_true(all(all_features %in% colnames(rc@data$adjusted.data)))
  expect_true("HLA-B" %in% rc@model.features$mlp_base$Variable)
})

test_that("runClassifiers stores a one-to-one map from internal to original names", {
  pp <- make_tricky_pp()

  rc <- runClassifiers(pp,
                       models = "rand_forest",
                       selector.recipes = "base",
                       n = 2, v = 3, nsim = 1,
                       filter = FALSE, plot = FALSE, parallel = FALSE
  )

  map <- rc@data$feature.map
  features <- setdiff(colnames(pp@processed$adjusted.data), "class")
  expect_type(map, "character")
  expect_setequal(unname(map), features)
  expect_false(anyDuplicated(names(map)) > 0)
  expect_equal(make.names(names(map)), names(map))
  # Internal names must be ASCII: C5.0 cannot parse its names file otherwise
  # (C5imp() fails with "cannot parse names file" for "\u03b2.alanine").
  expect_false(any(grepl("[^ -~]", names(map))))
  # Names that are already syntactic are kept as they are
  expect_equal(unname(map[c("HLA.B", "C18.1", "A2ML1")]), c("HLA.B", "C18.1", "A2ML1"))
})

test_that("runClassifiers aborts on missing or empty feature names", {
  pp <- make_tricky_pp()

  expect_error(
    runClassifiers(rename_pp_features(pp, "A2ML1", NA),
                   models = "rand_forest", selector.recipes = "base",
                   filter = FALSE, plot = FALSE, parallel = FALSE),
    class = "tentacles_invalid_feature_names"
  )
  expect_error(
    runClassifiers(rename_pp_features(pp, "A2ML1", ""),
                   models = "rand_forest", selector.recipes = "base",
                   filter = FALSE, plot = FALSE, parallel = FALSE),
    class = "tentacles_invalid_feature_names"
  )
})

test_that("runClassifiers aborts on duplicated feature names, naming them", {
  pp <- rename_pp_features(make_tricky_pp(), "A2ML1", "HLA-B")

  expect_error(
    runClassifiers(pp,
                   models = "rand_forest", selector.recipes = "base",
                   filter = FALSE, plot = FALSE, parallel = FALSE),
    regexp = "HLA-B",
    class = "tentacles_invalid_feature_names"
  )
})

test_that("runClassifiers aborts when a feature is named 'class'", {
  # It would collide with the outcome column.
  pp <- rename_pp_features(make_tricky_pp(), "A2ML1", "class")

  expect_error(
    runClassifiers(pp,
                   models = "rand_forest", selector.recipes = "base",
                   filter = FALSE, plot = FALSE, parallel = FALSE),
    class = "tentacles_invalid_feature_names"
  )
})

test_that("required_model_pkgs lists engines, parsnip extensions and selector backends", {
  expect_setequal(
    required_model_pkgs(c("lightGBM", "C5_rules", "pls"), c("base", "roc", "corr")),
    c("bonsai", "lightgbm", "rules", "C50", "plsmod", "mixOmics")
  )
  expect_setequal(
    required_model_pkgs("logistic", c("infgain", "mrmr", "boruta")),
    c("FSelectorRcpp", "praznik", "Boruta")
  )
  expect_null(required_model_pkgs("logistic", "base"))
})

test_that("check_required_pkgs names the model or selector behind each missing package", {
  local_mocked_bindings(is_installed = function(pkg) !pkg %in% c("plsmod", "mixOmics", "FSelectorRcpp"))

  err <- expect_error(
    check_required_pkgs(c("pls", "rand_forest"), c("infgain", "base")),
    class = "tentacles_missing_packages"
  )
  msg <- conditionMessage(err)
  expect_match(msg, 'Model "pls" needs plsmod and mixOmics', fixed = TRUE)
  expect_match(msg, 'Selector "infgain" needs FSelectorRcpp', fixed = TRUE)
  expect_no_match(msg, "rand_forest", fixed = TRUE)
})

test_that("check_required_pkgs gives install commands for CRAN and Bioconductor", {
  local_mocked_bindings(is_installed = function(pkg) !pkg %in% c("plsmod", "mixOmics", "earth"))

  err <- expect_error(check_required_pkgs(c("pls", "mars"), "base"),
                      class = "tentacles_missing_packages")
  msg <- conditionMessage(err)
  expect_match(msg, 'install.packages(c("plsmod", "earth"))', fixed = TRUE)
  expect_match(msg, 'BiocManager::install("mixOmics")', fixed = TRUE)
})

test_that("check_required_pkgs adds BiocManager when a Bioconductor package needs it", {
  local_mocked_bindings(is_installed = function(pkg) !pkg %in% c("mixOmics", "BiocManager"))

  err <- expect_error(check_required_pkgs("pls", "base"),
                      class = "tentacles_missing_packages")
  expect_match(conditionMessage(err), 'install.packages("BiocManager")', fixed = TRUE)
})

test_that("check_required_pkgs passes when every package is installed", {
  local_mocked_bindings(is_installed = function(pkg) TRUE)

  expect_invisible(check_required_pkgs(c("pls", "mars"), "infgain"))
})

test_that("build_metric_set keeps the yardstick names and puts the selection metric first", {
  # tune_bayes, tune_sim_anneal and racing optimize the first metric of the set
  ms <- build_metric_set(c("accuracy", "recall", "roc_auc"), "roc_auc")
  expect_named(attr(ms, "metrics"), c("roc_auc", "accuracy", "recall"))
})

test_that("availableMetrics lists metrics that work with two classes", {
  am <- availableMetrics()
  expect_named(am, c("metric", "computed_from", "best"))
  row <- function(name) unlist(am[am$metric == name, -1], use.names = FALSE)
  expect_equal(row("bal_accuracy"), c("class", "higher"))
  expect_equal(row("roc_auc"), c("probability", "higher"))
  expect_equal(row("mn_log_loss"), c("probability", "lower"))

  # Every listed metric can be computed; the event is well predicted here
  withr::local_seed(1)
  data <- data.frame(class = factor(rep(c("0", "1"), c(30, 18))), x = rnorm(48))
  data$x <- data$x + (data$class == "1")
  fit <- parsnip::fit(workflows::workflow(class ~ x, parsnip::logistic_reg()), data = data)
  res <- predict_and_score(fit, "m", data, build_metric_set(am$metric, "accuracy"))
  expect_setequal(res$metrics$.metric, am$metric)
  expect_false(anyNA(res$metrics$.estimate))
})

test_that("build_metric_set points to availableMetrics when a metric is not available", {
  expect_error(build_metric_set("auc", "auc"), "availableMetrics()", fixed = TRUE)
  expect_error(build_metric_set("accuracy", "roc_auc"), "availableMetrics()", fixed = TRUE)
  # Multiclass only
  expect_error(build_metric_set("roc_aunp", "roc_aunp"), "roc_aunp")
})

test_that("build_metric_set aborts on invalid metrics", {
  expect_error(build_metric_set(c("accuracy", "not_a_metric"), "accuracy"), "not_a_metric")
  # Exported by yardstick, but not classification metrics
  expect_error(build_metric_set("rmse", "rmse"), "rmse")
  expect_error(build_metric_set("metric_set", "metric_set"), "metric_set")
  expect_error(build_metric_set(character(), "accuracy"), "at least one")
})

test_that("runClassifiers aborts when metric is not one of metrics", {
  expect_error(
    runClassifiers(make_tricky_pp(), models = "rand_forest", selector.recipes = "base", metric = "roc_auc"),
    "must be one of"
  )
})

test_that("runClassifiers aborts when finetune is needed but not installed", {
  local_mocked_bindings(is_installed = function(pkg) pkg != "finetune")
  expect_error(
    runClassifiers(make_tricky_pp(),
                   models = "rand_forest", selector.recipes = "base",
                   tuning.method = "tune_race_anova"),
    "finetune",
    class = "tentacles_missing_packages"
  )
})

test_that("tuning_control uses the case (second level) as the event for every tuning method", {
  expect_equal(tuning_control("tune_grid")$event_level, "second")
  expect_equal(tuning_control("tune_bayes")$event_level, "second")
  skip_if_not_installed("finetune")
  expect_equal(tuning_control("tune_race_anova")$event_level, "second")
  expect_equal(tuning_control("tune_race_win_loss")$event_level, "second")
  expect_equal(tuning_control("tune_sim_anneal")$event_level, "second")
})

test_that("predict_and_score uses the case as the event and its probability", {
  withr::local_seed(1)
  data <- data.frame(class = factor(rep(c("0", "1"), c(30, 18))), x = rnorm(48))
  data$x <- data$x + (data$class == "1")
  wf <- workflows::workflow(class ~ x, parsnip::logistic_reg())
  fit <- parsnip::fit(wf, data = data)

  res <- predict_and_score(fit, "m", data, build_metric_set(c("recall", "precision", "roc_auc"), "roc_auc"))
  value <- function(metric) res$metrics$.estimate[res$metrics$.metric == metric]
  pred <- res$predictions

  expect_equal(value("recall"), mean(pred$.pred_class[pred$class == "1"] == "1"))
  expect_equal(value("precision"), mean(pred$class[pred$.pred_class == "1"] == "1"))
  # AUC = probability that a case scores above a control
  cases <- pred$.pred_1[pred$class == "1"]
  controls <- pred$.pred_0[pred$class == "0"]
  expect_equal(value("roc_auc"), mean(outer(cases, 1 - controls, ">")))

  # Class metrics alone leave the predictions as they were
  res <- predict_and_score(fit, "m", data, build_metric_set("accuracy", "accuracy"))
  expect_named(res$predictions, c(".pred_class", "class", "ID", "model"))
})

test_that("runClassifiers tunes, selects and scores with metrics other than the default ones", {
  metrics <- c("accuracy", "roc_auc", "bal_accuracy", "mn_log_loss")
  rc <- runClassifiers(make_tricky_pp(),
                       models = "decision_tree", selector.recipes = "base",
                       n = 2, v = 3, nsim = 1, metric = "roc_auc", metrics = metrics,
                       filter = FALSE, plot = FALSE, parallel = FALSE
  )

  expect_setequal(rc@performances$tuning_metrics$.metric, metrics)
  expect_setequal(rc@performances$final_metrics$.metric, metrics)
})

test_that("runClassifiers computes the tuning metrics with the case as the event", {
  run <- function(pp) {
    rc <- runClassifiers(pp,
                         models = "decision_tree", selector.recipes = "base",
                         n = 2, v = 3, nsim = 1, metrics = c("accuracy", "recall", "spec"),
                         filter = FALSE, plot = FALSE, parallel = FALSE
    )
    tm <- rc@performances$tuning_metrics
    stats::setNames(tm$mean, tm$.metric)
  }
  pp <- make_tricky_pp()
  case <- run(pp)

  # The order of the levels in the input does not change the event
  reversed <- pp
  reversed@processed$adjusted.data$class <- factor(pp@processed$adjusted.data$class, levels = c("1", "0"))
  expect_equal(run(reversed), case)

  # With the control as the event, recall and specificity trade places
  local_mocked_bindings(tuning_control = function(tuning.method) tune::control_grid(event_level = "first"))
  control <- run(pp)
  expect_equal(control[["recall"]], case[["spec"]])
  expect_equal(control[["spec"]], case[["recall"]])
  expect_false(isTRUE(all.equal(case[["recall"]], case[["spec"]])))
})
