utils::globalVariables(c("sample_size", "mean_value", "x", "y"))
#' Analyze Network Topology Parameters with Rarefaction
#'
#' Calculate network topology parameters from OTU tables with customizable
#' correlation thresholds, parallel processing options, and visualization
#' capabilities including topology parameter plots, exponential formula fitting,
#' prediction of future sample sizes, and AR1 analysis.
#'
#' @param otu_file OTU table file name (full path)
#' @param r_threshold Correlation coefficient threshold (default: 0.6)
#' @param p_threshold P-value threshold (default: 0.05)
#' @param cor_method Correlation method: "spearman" or "pearson" (default: "spearman")
#' @param start_size Starting sample size (default: 5)
#' @param end_size Ending sample size (default: NULL, uses total samples)
#' @param step_size Step size for sample sizes (default: 1)
#' @param replicates Number of replicates (default: 50)
#' @param use_parallel Use parallel processing (default: FALSE)
#' @param output_prefix Output file prefix (default: "network_parameters")
#' @param plot_topology Whether to plot topology parameters vs sample size (default: FALSE)
#' @param plot_start_size Starting sample size for topology plots (default: 11)
#' @param fit_formula Whether to perform exponential formula fitting (default: FALSE)
#' @param fit_start_size Starting sample size for formula fitting (default: 11)
#' @param predict_end_size End sample size for prediction (default: NULL, no prediction)
#' @param run_ar1 Whether to run AR1 analysis (default: FALSE)
#' @param ar1_input_file Input file name for AR1 analysis (default: NULL, auto-select)
#' @param ar1_windows Sliding window sizes for AR1 (default: c(5, 10, 15))
#'
#' @return A list containing raw results, summary statistics, fit parameters, and predictions
#'
#' @importFrom stats sd lm coef nls nls.control predict
#' @importFrom utils read.csv write.csv
#' @importFrom graphics abline par
#' @importFrom rlang .data
#'
#' @examples
#' # Create a small toy dataset (8 OTUs x 10 samples)
#' set.seed(42)
#' otu_data <- data.frame(
#'   matrix(rpois(80, lambda = 10), nrow = 8, ncol = 10)
#' )
#' rownames(otu_data) <- paste0("OTU", 1:8)
#' colnames(otu_data) <- paste0("Sample", 1:10)
#' tmp_file <- tempfile(fileext = ".csv")
#' write.csv(otu_data, tmp_file)
#'
#' results <- analyze_network_topology(
#'   otu_file = tmp_file,
#'   r_threshold = 0.4,
#'   p_threshold = 0.05,
#'   start_size = 5,
#'   end_size = 7,
#'   step_size = 1,
#'   replicates = 2,
#'   use_parallel = FALSE
#' )
#' # Check structure of returned list
#' names(results)
#' head(results$summary)
#'
#' \donttest{
#' # Larger run with fitting and prediction (takes longer)
#' set.seed(100)
#' otu_big <- data.frame(
#'   matrix(rpois(200, lambda = 10), nrow = 10, ncol = 20)
#' )
#' rownames(otu_big) <- paste0("OTU", 1:10)
#' colnames(otu_big) <- paste0("Sample", 1:20)
#' tmp_file2 <- tempfile(fileext = ".csv")
#' write.csv(otu_big, tmp_file2)
#'
#' results2 <- analyze_network_topology(
#'   otu_file = tmp_file2,
#'   r_threshold = 0.4,
#'   start_size = 5,
#'   end_size = 18,
#'   step_size = 1,
#'   replicates = 5,
#'   fit_formula = TRUE,
#'   fit_start_size = 5,
#'   predict_end_size = 25
#' )
#' str(results2$fit_parameters)
#' }
#'
#' @export
analyze_network_topology <- function(otu_file,
                                     r_threshold = 0.6,
                                     p_threshold = 0.05,
                                     cor_method = "spearman",
                                     start_size = 5,
                                     end_size = NULL,
                                     step_size = 1,
                                     replicates = 50,
                                     use_parallel = FALSE,
                                     output_prefix = "network_parameters",
                                     plot_topology = FALSE,
                                     plot_start_size = 11,
                                     fit_formula = FALSE,
                                     fit_start_size = 11,
                                     predict_end_size = NULL,
                                     run_ar1 = FALSE,
                                     ar1_input_file = NULL,
                                     ar1_windows = c(5, 10, 15)) {

  otu_table <- read.csv(otu_file, header = TRUE, row.names = 1, check.names = FALSE)
  otu_table <- t(otu_table)

  total_samples <- nrow(otu_table)

  if (is.null(end_size)) {
    end_size <- total_samples
  }

  sample_sizes <- seq(start_size, end_size, by = step_size)

  # =========================================================
  # Internal: compute network parameters for one subsample
  # =========================================================
  get_network_params <- function(sample_size, otu_table, r_thresh, p_thresh, method) {
    samples <- sample(rownames(otu_table), sample_size)
    otu_sub <- otu_table[samples, ]

    otu_sub <- otu_sub[, colSums(otu_sub) > 0]

    if (ncol(otu_sub) < 2) {
      return(data.frame(
        sample_size = sample_size,
        node_num = NA,
        edge_num = NA,
        average_degree = NA,
        clustering_coefficient = NA,
        modularity = NA,
        network_density = NA,
        average_path_length = NA,
        network_diameter = NA
      ))
    }

    cor_matrix <- Hmisc::rcorr(as.matrix(otu_sub), type = method)
    R <- cor_matrix$r
    P <- cor_matrix$P

    adjacency_matrix <- ifelse(!is.na(R) & abs(R) > r_thresh & P < p_thresh, 1, 0)
    diag(adjacency_matrix) <- 0

    if (sum(adjacency_matrix, na.rm = TRUE) == 0) {
      return(data.frame(
        sample_size = sample_size,
        node_num = ncol(otu_sub),
        edge_num = 0,
        average_degree = 0,
        clustering_coefficient = 0,
        modularity = 0,
        network_density = 0,
        average_path_length = 0,
        network_diameter = 0
      ))
    }

    net <- igraph::graph_from_adjacency_matrix(adjacency_matrix, mode = "undirected", diag = FALSE)

    node_num <- igraph::vcount(net)
    edge_num <- igraph::ecount(net)
    average_degree <- mean(igraph::degree(net))
    clustering_coefficient <- igraph::transitivity(net, type = "average")
    fc <- igraph::cluster_fast_greedy(net)
    modularity_value <- igraph::modularity(fc)
    network_density <- igraph::edge_density(net)
    average_path_length <- igraph::mean_distance(net)
    network_diameter <- igraph::diameter(net)

    data.frame(
      sample_size = sample_size,
      node_num = node_num,
      edge_num = edge_num,
      average_degree = average_degree,
      clustering_coefficient = clustering_coefficient,
      modularity = modularity_value,
      network_density = network_density,
      average_path_length = average_path_length,
      network_diameter = network_diameter
    )
  }

  # =========================================================
  # Step 1: compute raw topology results (parallel or serial)
  # =========================================================
  if (use_parallel) {

    calculate_parallel <- function(n, otu_table, replicates, r_thresh, p_thresh, method) {

      n_cores <- parallel::detectCores()
      n_cores <- if (is.na(n_cores)) 2L else max(1L, n_cores - 1L)
      cl <- parallel::makeCluster(n_cores)
      on.exit(parallel::stopCluster(cl), add = TRUE)

      parallel::clusterExport(cl, c("get_network_params", "otu_table", "n", "r_thresh", "p_thresh", "method"), envir = environment())

      parallel::clusterEvalQ(cl, {
        library(igraph)
        library(Hmisc)
      })

      results <- parallel::parLapply(cl, 1:replicates, function(rep) {
        result <- tryCatch({
          params <- get_network_params(n, otu_table, r_thresh, p_thresh, method)
          params$replicate <- rep
          params
        }, error = function(e) {
          data.frame(sample_size = n,
                     node_num = NA,
                     edge_num = NA,
                     average_degree = NA,
                     clustering_coefficient = NA,
                     modularity = NA,
                     network_density = NA,
                     average_path_length = NA,
                     network_diameter = NA,
                     replicate = rep)
        })
        return(result)
      })

      do.call(rbind, results)
    }

    final_results <- list()
    for (n in sample_sizes) {
      message("Processing sample size: ", n)
      res <- calculate_parallel(n, otu_table, replicates, r_threshold, p_threshold, cor_method)
      final_results[[as.character(n)]] <- res
    }

    final_df <- do.call(rbind, final_results)

  } else {

    results_list <- list()
    for (n in sample_sizes) {
      message("Processing sample size: ", n)
      for (rep in 1:replicates) {
        params <- get_network_params(n, otu_table, r_threshold, p_threshold, cor_method)
        params$replicate <- rep
        results_list[[length(results_list) + 1]] <- params
      }
    }

    final_df <- do.call(rbind, results_list)
  }

  write.csv(final_df, file.path(tempdir(), paste0(output_prefix, "_raw_results.csv")), row.names = FALSE)

  # =========================================================
  # Step 2: compute summary (mean / sd for each sample size)
  # =========================================================
  params_names <- c("node_num", "edge_num", "average_degree", "clustering_coefficient",
                    "modularity", "network_density", "average_path_length", "network_diameter")

  summary_df <- data.frame()

  for (n in sample_sizes) {
    sub_df <- final_df[final_df$sample_size == n, ]

    if (nrow(sub_df) == 0) next

    row_data <- data.frame(sample_size = n)

    for (param in params_names) {
      values <- sub_df[[param]]
      values <- values[!is.na(values)]

      if (length(values) > 0) {
        mean_val <- mean(values)
        sd_val <- sd(values)
      } else {
        mean_val <- NA
        sd_val <- NA
      }

      row_data[[paste0(param, "_mean")]] <- mean_val
      row_data[[paste0(param, "_sd")]] <- sd_val
    }

    summary_df <- rbind(summary_df, row_data)
  }

  write.csv(summary_df, file.path(tempdir(), paste0(output_prefix, "_summary.csv")), row.names = FALSE)

  # =========================================================
  # Step 3 (optional): plot topology parameters vs sample size
  # =========================================================
  if (plot_topology) {

    summary_df_data <- summary_df

    topo_params <- colnames(summary_df_data)[grepl("_mean$", colnames(summary_df_data))]
    topo_params <- gsub("_mean$", "", topo_params)

    filtered_data <- summary_df_data[summary_df_data$sample_size >= plot_start_size, ]

    for (param in topo_params) {
      mean_col <- paste0(param, "_mean")
      sd_col <- paste0(param, "_sd")

      if (!(mean_col %in% colnames(filtered_data) && sd_col %in% colnames(filtered_data))) {
        next
      }

      p <- ggplot2::ggplot(filtered_data, ggplot2::aes(x = sample_size, y = .data[[mean_col]])) +
        ggplot2::geom_point(size = 2, color = "#2E86AB") +
        ggplot2::geom_line(linewidth = 0.8, color = "#2E86AB", alpha = 0.7) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = .data[[mean_col]] - .data[[sd_col]],
                          ymax = .data[[mean_col]] + .data[[sd_col]]),
                      width = 0.8, color = "#2E86AB", alpha = 0.6) +
        ggplot2::labs(x = "Sample Size", y = param,
             title = paste(param, "vs Sample Size"),
             subtitle = paste("From sample size =", plot_start_size)) +
        ggplot2::scale_x_continuous(breaks = seq(min(filtered_data$sample_size),
                                        max(filtered_data$sample_size), by = 5)) +
        ggplot2::theme_minimal() +
        ggplot2::theme(panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1))

      print(p)

      ggplot2::ggsave(file.path(tempdir(), paste0("topology_", param, "_from_", plot_start_size, ".png")),
             p, width = 8, height = 6, dpi = 300)
    }
  }

  # =========================================================
  # Step 4 (optional): exp3P fitting with nls()
  # =========================================================
  fit_summary <- NULL

  if (fit_formula) {

    # Internal function: fit y = a * exp(b * x) + c using nls()
    fit_exp3P <- function(x, y) {
      c_init <- min(y) - 0.01 * diff(range(y))
      if (c_init < 0 && all(y > 0)) c_init <- min(y) * 0.9

      # Ensure y - c_init is strictly positive for log transformation
      if (any((y - c_init) <= 0)) {
        c_init <- min(y) - 0.1 * (max(y) - min(y)) - 1e-6
      }
      if (any((y - c_init) <= 0)) {
        c_init <- min(y) - abs(min(y)) - 1
      }

      y_shifted <- y - c_init
      if (any(y_shifted <= 0) || any(!is.finite(y_shifted))) {
        warning("Cannot compute valid initial values for exp3P fit")
        return(NULL)
      }

      y_trans <- log(y_shifted)
      if (any(!is.finite(y_trans))) {
        warning("Non-finite values in log-transformed y, skipping fit")
        return(NULL)
      }

      lm_fit <- lm(y_trans ~ x)
      a_init <- exp(coef(lm_fit)[1])
      b_init <- coef(lm_fit)[2]

      tryCatch({
        fit <- nls(y ~ a * exp(b * x) + c,
                   start = list(a = a_init, b = b_init, c = c_init),
                   control = nls.control(maxiter = 100, warnOnly = TRUE))

        a_coef <- coef(fit)["a"]
        b_coef <- coef(fit)["b"]
        c_coef <- coef(fit)["c"]

        y_pred <- predict(fit)
        RSS <- sum((y - y_pred)^2)
        TSS <- sum((y - mean(y))^2)
        R2 <- 1 - RSS / TSS

        formula_str <- sprintf("y = %.4f * exp(%.4f * x) + %.4f   (R^2 = %.4f)",
                               a_coef, b_coef, c_coef, R2)
        return(list(fit = fit, params = coef(fit), formula = formula_str, R2 = R2))
      }, error = function(e) {
        warning("Fit failed: ", e$message)
        return(NULL)
      })
    }

    topo_params <- colnames(summary_df)[grepl("_mean$", colnames(summary_df))]
    topo_params <- gsub("_mean$", "", topo_params)

    fit_summary <- data.frame(
      parameter = character(),
      formula = character(),
      a = numeric(),
      b = numeric(),
      c = numeric(),
      R2 = numeric(),
      stringsAsFactors = FALSE
    )

    for (param in topo_params) {

      dat <- data.frame(
        sample_size = summary_df$sample_size,
        param_mean = summary_df[[paste0(param, "_mean")]]
      )
      colnames(dat)[2] <- "mean_value"

      dat_filtered <- dat[dat$sample_size >= fit_start_size & !is.na(dat$mean_value), ]

      if (nrow(dat_filtered) < 4) {
        warning(paste("Parameter", param, "has insufficient data points (", nrow(dat_filtered), "), skipping fit"))
        next
      }

      x_vals <- dat_filtered$sample_size
      y_vals <- dat_filtered$mean_value

      fit_result <- fit_exp3P(x_vals, y_vals)

      if (is.null(fit_result)) {
        warning(paste("Fit failed for parameter", param, ", skipping plot"))
        next
      }

      message("Parameter: ", param)
      message("Fit formula: ", fit_result$formula)
      message(sprintf("Fit parameters: a=%.4f, b=%.4f, c=%.4f", fit_result$params[["a"]], fit_result$params[["b"]], fit_result$params[["c"]]))

      fit_summary <- rbind(
        fit_summary,
        data.frame(
          parameter = param,
          formula = fit_result$formula,
          a = fit_result$params[["a"]],
          b = fit_result$params[["b"]],
          c = fit_result$params[["c"]],
          R2 = fit_result$R2,
          stringsAsFactors = FALSE
        )
      )

      # Generate prediction curve for the plot
      x_pred <- seq(min(x_vals), max(x_vals), length.out = 100)
      y_pred <- predict(fit_result$fit, newdata = list(x = x_pred))
      pred_df_plot <- data.frame(x = x_pred, y = y_pred)

      p <- ggplot2::ggplot() +
        ggplot2::geom_point(data = dat_filtered,
                            ggplot2::aes(x = .data$sample_size, y = .data$mean_value),
                            size = 2, color = "#2E86AB") +
        ggplot2::geom_line(data = pred_df_plot,
                           ggplot2::aes(x = x, y = y),
                           color = "darkgreen", linewidth = 0.8) +
        ggplot2::labs(x = "Sample Size", y = param,
                      title = paste(param, "vs Sample Size"),
                      subtitle = paste0("Exponential fit (exp3P) from sample size = ", fit_start_size)) +
        ggplot2::theme_minimal() +
        ggplot2::theme(panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1))

      # Add formula annotation
      x_pos <- max(x_vals) - 0.1 * diff(range(x_vals))
      y_pos <- max(y_vals) - 0.1 * diff(range(y_vals))
      p <- p + ggplot2::annotate("text", x = x_pos, y = y_pos,
                                  label = fit_result$formula,
                                  hjust = 1, vjust = 1, size = 3, color = "black")

      print(p)

      ggplot2::ggsave(file.path(tempdir(), paste0("trendline_", param, "_from_", fit_start_size, ".png")),
                      p, width = 8, height = 6, dpi = 300)
    }

    # Save all fit parameters
    write.csv(fit_summary, file.path(tempdir(), "exp3P_fit_parameters.csv"), row.names = FALSE)
    message("All fit parameters saved to ", file.path(tempdir(), "exp3P_fit_parameters.csv"))
  }

  # =========================================================
  # Step 5 (optional): predict future sample sizes
  # =========================================================
  pred_df <- NULL

  if (!is.null(predict_end_size) && !is.null(fit_summary) && nrow(fit_summary) > 0) {

    new_sample_sizes <- (end_size + 1):predict_end_size

    if (length(new_sample_sizes) > 0) {
      pred_df <- data.frame(sample_size = new_sample_sizes)

      for (i in 1:nrow(fit_summary)) {
        param <- fit_summary$parameter[i]
        a <- fit_summary$a[i]
        b <- fit_summary$b[i]
        c_val <- fit_summary$c[i]
        pred_values <- a * exp(b * new_sample_sizes) + c_val
        pred_df[[param]] <- pred_values
      }

      pred_file <- file.path(tempdir(), paste0("predicted_topology_params_", end_size + 1, "_to_", predict_end_size, ".csv"))
      write.csv(pred_df, pred_file, row.names = FALSE)
      message("Predicted values saved to ", pred_file)
    }
  }

  # =========================================================
  # Step 6: generate combined and original CSVs per parameter
  # =========================================================
  summary_file <- file.path(tempdir(), paste0(output_prefix, "_summary.csv"))
  raw_df <- read.csv(summary_file, check.names = FALSE)

  mean_cols <- grep("_mean$", names(raw_df), value = TRUE)

  # --- Original CSVs (observed only) ---
  for (col in mean_cols) {
    param_name <- gsub("_mean$", "", col)
    out_data <- raw_df[, c("sample_size", col)]
    names(out_data) <- c("year", "area")
    out_file <- file.path(tempdir(), paste0(param_name, "_original.csv"))
    write.csv(out_data, out_file, row.names = FALSE)
    message("Generated file: ", out_file)
  }
  message("All original parameter tables generated.")

  # --- Combined CSVs (observed + predicted) ---
  if (!is.null(pred_df) && nrow(pred_df) > 0) {

    param_clean <- gsub("_mean$", "", mean_cols)

    # Build observed long format
    raw_long <- data.frame()
    for (col in mean_cols) {
      param_name <- gsub("_mean$", "", col)
      tmp <- data.frame(
        sample_size = raw_df$sample_size,
        parameter = param_name,
        area = raw_df[[col]],
        source = "observed",
        stringsAsFactors = FALSE
      )
      raw_long <- rbind(raw_long, tmp[!is.na(tmp$area), ])
    }

    # Build predicted long format
    pred_long <- data.frame()
    pred_param_cols <- setdiff(names(pred_df), "sample_size")
    for (param_name in pred_param_cols) {
      tmp <- data.frame(
        sample_size = pred_df$sample_size,
        parameter = param_name,
        area = pred_df[[param_name]],
        source = "predicted",
        stringsAsFactors = FALSE
      )
      pred_long <- rbind(pred_long, tmp)
    }

    combined_long <- rbind(raw_long, pred_long)
    combined_long <- combined_long[order(combined_long$parameter, combined_long$sample_size), ]

    for (param in unique(combined_long$parameter)) {
      param_data <- combined_long[combined_long$parameter == param, c("sample_size", "area")]
      names(param_data) <- c("year", "area")
      param_data <- param_data[order(param_data$year), ]
      out_file <- file.path(tempdir(), paste0(param, "_combined.csv"))
      write.csv(param_data, out_file, row.names = FALSE)
      message("Generated file: ", out_file)
    }
    message("All combined parameter tables generated.")
  }

  # =========================================================
  # Step 7 (optional): AR1 analysis (pure R implementation)
  # =========================================================
  if (run_ar1) {

    # Auto-select input file if not specified
    if (is.null(ar1_input_file)) {
      ar1_input_file <- "node_num_combined.csv"
      if (!file.exists(file.path(tempdir(), ar1_input_file))) {
        ar1_input_file <- "node_num_original.csv"
      }
    }

    message(paste(rep("=", 40), collapse = ""))
    message("AR1 Analysis using: ", ar1_input_file)
    message(paste(rep("=", 40), collapse = ""))

    if (!file.exists(file.path(tempdir(), ar1_input_file))) {
      warning(paste("AR1 input file not found:", ar1_input_file))
    } else {

      # --- AR1 helper functions ---
      AR_func <- function(a1, a2) {
        std_a1 <- sd(a1)
        std_a2 <- sd(a2)
        if (std_a1 == 0 || std_a2 == 0) return(0)
        value <- mean(((a1 - mean(a1)) / std_a1) * ((a2 - mean(a2)) / std_a2))
        return(value)
      }

      CalAR1 <- function(var, wlen) {
        AR1_result <- c()
        for (i in 1:(length(var) - wlen)) {
          a1 <- var[i:(i + wlen - 1)]
          a2 <- var[(i + 1):(i + wlen)]
          AR1_result <- c(AR1_result, AR_func(a1, a2))
        }
        return(AR1_result)
      }

      # --- Plot settings ---
      color1_line <- "#2c4ca0"
      color2_line <- "#aa4843"

      # Read data
      df <- read.csv(file.path(tempdir(), ar1_input_file))
      if (!("year" %in% names(df))) {
        names(df) <- c("year", "value")[1:ncol(df)]
      }

      time1 <- as.integer(df$year)
      val11 <- as.numeric(df[[2]])

      # Detrend
      val11de <- val11 - predict(lm(val11 ~ seq_along(val11)))

      # Store all AR1 minimum results
      all_min_results <- data.frame(
        file = character(),
        window = integer(),
        Nmin = integer(),
        min_AR1 = numeric(),
        stringsAsFactors = FALSE
      )

      # Create PDF
      pdf_filename <- file.path(tempdir(), paste0(gsub("\\.csv$", "", ar1_input_file), "_results.pdf"))
      grDevices::pdf(pdf_filename, width = 12, height = 4)
      on.exit(grDevices::dev.off(), add = TRUE)

      oldpar <- par(no.readonly = TRUE)
      on.exit(par(oldpar), add = TRUE)

      for (w1 in ar1_windows) {

        # Detrended data for AR1
        val1 <- val11de

        AR1Val <- CalAR1(val1, w1)

        # Time axis for AR1 (center of window)
        half_w <- w1 %/% 2
        wt <- time1[(half_w + 1):(length(time1) - half_w)]
        wt_ar1 <- wt[1:length(AR1Val)]

        # Save AR1 values to CSV
        output_ar1 <- data.frame(year = wt_ar1, AR1 = AR1Val)
        output_filename <- file.path(tempdir(), paste0(gsub("\\.csv$", "", ar1_input_file), "_window", w1, "_AR1.csv"))
        write.csv(output_ar1, output_filename, row.names = FALSE)
        message("Saved AR1 values to ", output_filename)

        # Find AR1 minimum
        if (length(AR1Val) > 0) {
          min_ar1_idx <- which.min(AR1Val)
          nmin_year <- wt_ar1[min_ar1_idx]
          min_ar1_val <- AR1Val[min_ar1_idx]

          all_min_results <- rbind(all_min_results, data.frame(
            file = ar1_input_file,
            window = w1,
            Nmin = nmin_year,
            min_AR1 = min_ar1_val,
            stringsAsFactors = FALSE
          ))
          message(sprintf("AR1 minimum at year %d (value=%.4f)", nmin_year, min_ar1_val))
        }

        # Plot: Original data + AR1
        par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))

        # Left panel: Original data
        plot(time1, val11, type = "l", lwd = 1.5, col = color1_line,
             xlab = "Sample Size", ylab = "Original Value",
             main = paste0(gsub("\\.csv$", "", ar1_input_file), " (Window=", w1, ")"))

        # Right panel: AR1 coefficient
        plot(wt_ar1, AR1Val, pch = 16, col = color1_line, cex = 0.8,
             xlab = "Sample Size", ylab = "AR1 Coefficient",
             main = paste0("AR1 (Window=", w1, ")"))
        if (length(AR1Val) > 1) {
          # Add trend line for AR1
          ar1_lm <- lm(AR1Val ~ wt_ar1)
          abline(ar1_lm, col = color2_line, lwd = 1.5, lty = 2)
        }
      }

      message("Created PDF: ", pdf_filename)

      # Save AR1 minimum summary
      if (nrow(all_min_results) > 0) {
        write.csv(all_min_results, file.path(tempdir(), "AR1_min.csv"), row.names = FALSE)
        message("Saved AR1 minimum years summary to ", file.path(tempdir(), "AR1_min.csv"))
      }
    }

    message("AR1 processing complete.")
  }

  # =========================================================
  # Return results
  # =========================================================
  result <- list(
    raw_results = final_df,
    summary = summary_df
  )

  if (!is.null(fit_summary)) {
    result$fit_parameters <- fit_summary
  }

  if (!is.null(pred_df)) {
    result$predictions <- pred_df
  }

  return(result)
}