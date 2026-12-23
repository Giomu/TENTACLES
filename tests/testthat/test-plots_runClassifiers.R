make_performances <- function(metrics) {
  methods::new("runClassifiers.obj", performances = list(
    tuning_metrics = data.frame(wflow_id = "m", .metric = metrics, mean = 0.5),
    final_metrics = data.frame(model = "m", .metric = metrics, .estimate = 0.6)
  ))
}

test_that("performances.plot keeps the labels and order of the default metrics", {
  p <- performances.plot(make_performances(c("accuracy", "precision", "recall", "f_meas")))
  expect_equal(levels(p$data$metric), c("Accuracy", "F1-Score", "Precision", "Recall"))
})

test_that("performances.plot shows every metric in the data", {
  p <- performances.plot(make_performances(c("accuracy", "roc_auc", "mcc", "kap")))
  # "kap" has no label, so it keeps its yardstick name
  expect_equal(levels(p$data$metric), c("Accuracy", "kap", "MCC", "ROC AUC"))
  expect_false(anyNA(p$data$metric))
})

test_that("performances.plot frees the score axis only when a metric exceeds 1", {
  # One score scale per facet when free, a single one when shared
  n_scales <- function(obj) length(ggplot2::ggplot_build(performances.plot(obj))$layout$panel_scales_y)
  obj <- make_performances(c("accuracy", "mn_log_loss"))
  expect_equal(n_scales(obj), 1)
  obj@performances$tuning_metrics$mean <- c(0.5, 19)
  expect_equal(n_scales(obj), 2)
})
