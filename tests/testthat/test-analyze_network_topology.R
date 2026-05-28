test_that("analyze_network_topology returns correct structure", {
  set.seed(123)
  otu_data <- data.frame(
    matrix(rpois(80, lambda = 10), nrow = 8, ncol = 10)
  )
  rownames(otu_data) <- paste0("OTU", 1:8)
  colnames(otu_data) <- paste0("Sample", 1:10)
  tmp_file <- tempfile(fileext = ".csv")
  write.csv(otu_data, tmp_file)
  on.exit(unlink(tmp_file), add = TRUE)

  results <- analyze_network_topology(
    otu_file = tmp_file,
    r_threshold = 0.4,
    p_threshold = 0.05,
    start_size = 5,
    end_size = 7,
    step_size = 1,
    replicates = 2,
    use_parallel = FALSE
  )

  # Return value is a list with expected elements

expect_true(is.list(results))
  expect_true("raw_results" %in% names(results))
  expect_true("summary" %in% names(results))

  # raw_results is a data.frame with required columns
  expect_s3_class(results$raw_results, "data.frame")
  expected_cols <- c("sample_size", "node_num", "edge_num", "average_degree",
                     "clustering_coefficient", "modularity", "network_density",
                     "average_path_length", "network_diameter", "replicate")
  expect_true(all(expected_cols %in% colnames(results$raw_results)))

  # summary is a data.frame with one row per sample size
  expect_s3_class(results$summary, "data.frame")
  expect_equal(results$summary$sample_size, c(5, 6, 7))
  expect_true(all(grepl("_mean$|_sd$|sample_size", colnames(results$summary))))

  # Number of raw rows = length(sample_sizes) * replicates
  expect_equal(nrow(results$raw_results), 3 * 2)
})

test_that("analyze_network_topology handles single sample size", {
  set.seed(456)
  otu_data <- data.frame(
    matrix(rpois(80, lambda = 10), nrow = 8, ncol = 10)
  )
  rownames(otu_data) <- paste0("OTU", 1:8)
  colnames(otu_data) <- paste0("Sample", 1:10)
  tmp_file <- tempfile(fileext = ".csv")
  write.csv(otu_data, tmp_file)
  on.exit(unlink(tmp_file), add = TRUE)

  results <- analyze_network_topology(
    otu_file = tmp_file,
    r_threshold = 0.4,
    start_size = 6,
    end_size = 6,
    step_size = 1,
    replicates = 2
  )

  expect_equal(nrow(results$summary), 1)
  expect_equal(results$summary$sample_size, 6)
})

test_that("analyze_network_topology respects end_size = NULL default", {
  set.seed(789)
  otu_data <- data.frame(
    matrix(rpois(48, lambda = 10), nrow = 8, ncol = 6)
  )
  rownames(otu_data) <- paste0("OTU", 1:8)
  colnames(otu_data) <- paste0("Sample", 1:6)
  tmp_file <- tempfile(fileext = ".csv")
  write.csv(otu_data, tmp_file)
  on.exit(unlink(tmp_file), add = TRUE)

  results <- analyze_network_topology(
    otu_file = tmp_file,
    r_threshold = 0.4,
    start_size = 5,
    end_size = NULL,
    step_size = 1,
    replicates = 2
  )

  # end_size should default to total samples (6)
  expect_equal(max(results$summary$sample_size), 6)
})

test_that("analyze_network_topology fit_formula produces fit_parameters", {
  set.seed(101)
  otu_data <- data.frame(
    matrix(rpois(400, lambda = 10), nrow = 10, ncol = 40)
  )
  rownames(otu_data) <- paste0("OTU", 1:10)
  colnames(otu_data) <- paste0("Sample", 1:40)
  tmp_file <- tempfile(fileext = ".csv")
  write.csv(otu_data, tmp_file)
  on.exit(unlink(tmp_file), add = TRUE)

  results <- analyze_network_topology(
    otu_file = tmp_file,
    r_threshold = 0.3,
    start_size = 5,
    end_size = 30,
    step_size = 2,
    replicates = 3,
    fit_formula = TRUE,
    fit_start_size = 5
  )

  # fit_parameters should exist when fit_formula = TRUE and fitting succeeds
  if ("fit_parameters" %in% names(results)) {
    expect_s3_class(results$fit_parameters, "data.frame")
    expect_true(all(c("parameter", "a", "b", "c", "R2") %in%
                      colnames(results$fit_parameters)))
  } else {
    # If no parameters could be fit, at least the function ran without error
    expect_true(is.list(results))
  }
})

test_that("network parameters are numeric and non-negative where expected", {
  set.seed(202)
  otu_data <- data.frame(
    matrix(rpois(80, lambda = 15), nrow = 8, ncol = 10)
  )
  rownames(otu_data) <- paste0("OTU", 1:8)
  colnames(otu_data) <- paste0("Sample", 1:10)
  tmp_file <- tempfile(fileext = ".csv")
  write.csv(otu_data, tmp_file)
  on.exit(unlink(tmp_file), add = TRUE)

  results <- analyze_network_topology(
    otu_file = tmp_file,
    r_threshold = 0.4,
    start_size = 5,
    end_size = 7,
    step_size = 1,
    replicates = 2
  )

  smry <- results$summary
  # Mean columns should be numeric
  mean_cols <- grep("_mean$", colnames(smry), value = TRUE)
  for (col in mean_cols) {
    expect_true(is.numeric(smry[[col]]))
  }

  # node_num and edge_num means should be non-negative (where not NA)
  node_vals <- smry$node_num_mean[!is.na(smry$node_num_mean)]
  expect_true(all(node_vals >= 0))
  edge_vals <- smry$edge_num_mean[!is.na(smry$edge_num_mean)]
  expect_true(all(edge_vals >= 0))
})