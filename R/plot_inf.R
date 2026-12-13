library(ggplot2)


read_inference_file <- function(path) {
  #' Flatten one inference file into a data frame (one row per n_obs level)
  x <- readRDS(path)
  md <- x$metadata
  
  rows <- lapply(x$results, function(r) {
    est <- r$model$estimates
    data.frame(
      file          = basename(path),
      simulation_id = md$simulation_id,
      replicate     = md$replicate,
      seed          = md$seed,
      n_obs         = r$n_obs,
      nu_true       = md$nu,
      nu_fixed_used = if ("nu" %in% names(est)) FALSE else 1,
      sigma_e_true  = sqrt(md$sigma_N2),   # estimates["sigma_e"] is an SD
      sigma_true    = md$sigma,
      rho_true      = md$rho,
      nu_hat        = if ("nu" %in% names(est)) unname(est["nu"]) else NA,
      sigma_hat     = unname(est["sigma"]),
      rho_hat       = unname(est["range"]),
      sigma_e_hat   = unname(est["sigma_e"]),
      converged     = identical(as.integer(r$model$optim$convergence), 0L),
      RMSE          = r$scores$RMSE,
      CRPS          = r$scores$mean_CRPS,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}


load_inference_results <- function(x,
                                   pattern = "^inference_.*\\.rds$",
                                   converged_only = FALSE) {
  
  #' Load many inference files into one data frame
  #'
  #' @param x A directory, or a character vector of .rds paths.
  #' @param pattern File-name pattern used when `x` is a directory.
  #' @param converged_only Drop fits where optim did not converge?

  files <- if (length(x) == 1L && dir.exists(x)) {
    list.files(x, pattern = pattern, full.names = TRUE)
  } else {
    x
  }
  if (length(files) == 0L) stop("No inference files found.", call. = FALSE)
  
  res <- do.call(rbind, lapply(files, read_inference_file))
  if (converged_only) res <- res[res$converged, , drop = FALSE]
  
  # Ordered factors with readable labels, so facets/boxes sort sensibly.
  res$n_obs_f <- factor(res$n_obs, levels = sort(unique(res$n_obs)))
  res$nu_f <- factor(res$nu_true, levels = sort(unique(res$nu_true)),
                     labels = paste0("nu = ", sort(unique(res$nu_true))))
  se <- sort(unique(signif(res$sigma_e_true, 6)))
  res$sigma_e_f <- factor(signif(res$sigma_e_true, 6), levels = se,
                          labels = paste0("sigma_e = ", signif(se, 3)))
  rownames(res) <- NULL
  res
}


# Shared styling
# -----------------
.theme_sim <- function() {
  ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      strip.background = ggplot2::element_rect(fill = "grey95"),
      legend.position = "none"
    )
}

# log2 y-scale that works on old (`trans`) and new (`transform`) ggplot2.
.scale_y_log2 <- function() {
  args <- list(breaks = 2^seq(-8, 4, by = 2),
               labels = function(b) format(b, digits = 2))
  if (utils::packageVersion("ggplot2") >= "3.5.0") {
    args$transform <- "log2"
  } else {
    args$trans <- "log2"
  }
  do.call(ggplot2::scale_y_continuous, args)
}

# Boxplot + the individual runs on top (few reps per box, so show them).
.box_layers <- function() {
  list(
    ggplot2::geom_boxplot(outlier.shape = NA, fill = "grey85",
                          colour = "grey30", width = 0.6)
  )
}

# Facet layout: rows = nu, columns = true sigma_e. Drops a dimension that
# only has one level, so a single (nu, sigma_e) combination gives no facets.
.facet_nu_sigma_e <- function(res, scales = "fixed") {
  one_nu <- nlevels(droplevels(res$nu_f)) == 1L
  one_se <- nlevels(droplevels(res$sigma_e_f)) == 1L
  if (one_nu && one_se) return(NULL)
  ggplot2::facet_grid(
    rows = if (one_nu) NULL else ggplot2::vars(nu_f),
    cols = if (one_se) NULL else ggplot2::vars(sigma_e_f),
    scales = scales
  )
}


# Score plots (RMSE, CRPS)
# ------------------------

plot_score_boxplot <- function(
  res, 
  score = c("RMSE", "CRPS"), 
  log_y = FALSE,
  res2 = NULL, 
  labels = c("Model 1", "Model 2"),
  show_outliers = FALSE,
  fill = c("#66C2A5", "#FC8D62")) {
  
  #' Boxplots of RMSE or CRPS against n_obs
  #'
  #' Rows = nu, columns = true sigma_e (the noise level sets the floor of both
  #' scores, so levels should not share a box). Boxes = n_obs. If a second
  #' results object is supplied, each n_obs gets two side-by-side boxes (one
  #' per results object, distinguished by fill); otherwise one box per n_obs.
  #'
  #' @param res Output of [load_inference_results()].
  #' @param score "RMSE" or "CRPS".
  #' @param log_y Use a log10 y-axis (helpful if sigma_e levels span decades
  #'   and you drop the facetting).
  #' @param res2 Optional second output of [load_inference_results()] to
  #'   compare against `res`. Must have the same columns as `res`.
  #' @param labels Length-2 character vector naming `res` and `res2` in the
  #'   legend. Ignored if `res2` is NULL.
  #' @param show_outliers Logical; if `TRUE` outliers are shown with the
  #'  boxplots. Defaults to `TRUE` in which outliers are hidden.
  #' @param fill Length-2 character vector with colors for boxplots of `res`
  #'  and `res2` respectively.

  score <- match.arg(score)
  two <- !is.null(res2)
  
  if (two) {
    stopifnot(length(labels) == 2, length(fill) >= 2)
    cols <- intersect(names(res), names(res2))
    res  <- as.data.frame(res)[, cols, drop = FALSE]
    res2 <- as.data.frame(res2)[, cols, drop = FALSE]
    res$.source  <- labels[1]
    res2$.source <- labels[2]
    lv <- union(levels(factor(res$n_obs_f)), levels(factor(res2$n_obs_f)))
    res <- rbind(res, res2)
    res$n_obs_f <- factor(res$n_obs_f, levels = lv)
    res$.source <- factor(res$.source, levels = labels)
  }
  
  p <- ggplot2::ggplot(res, ggplot2::aes(x = n_obs_f, y = .data[[score]]))
  
  if (two) {
    p <- p +
      ggplot2::geom_boxplot(
        ggplot2::aes(fill = .source),
        position = ggplot2::position_dodge2(preserve = "single"),
        outliers = show_outliers,          # FALSE = drop + don't affect y-axis
        outlier.size = 0.6, linewidth = 0.3
      ) +
      ggplot2::scale_fill_manual(
        values = setNames(fill[1:2], labels),  # colour per model
        name = "Model"
      )
  } else {
    p <- p +
      ggplot2::geom_boxplot(
        fill = fill[1],
        outliers = show_outliers,
        outlier.size = 0.6, linewidth = 0.3
      )
  }
  
  p <- p +
    .facet_nu_sigma_e(res, scales = "free_y") +
    ggplot2::labs(x = "Number of observations", y = score,
                  title = paste(score, "by sample size")) +
    .theme_sim() +
    ggplot2::theme(legend.position = if (two) "bottom" else "none")
  
  if (log_y) p <- p + ggplot2::scale_y_log10()
  p
}


# Parameter estimates
# -------------------

plot_estimate_boxplot <- function(
    res,
    parameter = c("nu", "sigma", "rho", "sigma_e"),
    relative = NULL,
    res2 = NULL,
    labels = c("Model 1", "Model 2"),
    fill = c("#66C2A5", "#FC8D62")) {
  
  #' Boxplots of estimated parameters against n_obs
  #'
  #' @param res First result set.
  #' @param parameter "nu", "sigma", "rho" or "sigma_e".
  #' @param relative If TRUE, plot estimate / true value on a log2 axis.
  #' @param res2 Optional second result set for comparison.
  #' @param labels Labels for the two result sets.
  #' @param show_outliers Logical; if `TRUE` outliers are shown with the
  #'  boxplots. Defaults to `TRUE` in which outliers are hidden.
  #' @param fill Length-2 character vector with colors for boxplots of `res`
  #'  and `res2` respectively.
  
  parameter <- match.arg(parameter)
  if (is.null(relative)) relative <- (parameter == "sigma_e")
  
  # nu is only plotted for the first result set
  two <- !is.null(res2) && parameter != "nu"
  
  est_col  <- paste0(parameter, "_hat")
  true_col <- paste0(parameter, "_true")
  
  sym <- c(nu = "nu", sigma = "sigma",
           rho = "rho (range)", sigma_e = "sigma_e")[[parameter]]
  
  # Prepare data
  if (two) {
    stopifnot(length(labels) == 2, length(fill) >= 2)
    
    cols <- intersect(names(res), names(res2))
    res  <- as.data.frame(res)[, cols, drop = FALSE]
    res2 <- as.data.frame(res2)[, cols, drop = FALSE]
    
    res$.source  <- labels[1]
    res2$.source <- labels[2]
    
    lv <- union(levels(factor(res$n_obs_f)),
                levels(factor(res2$n_obs_f)))
    
    d <- rbind(res, res2)
    d$n_obs_f <- factor(d$n_obs_f, levels = lv)
    d$.source <- factor(d$.source, levels = labels)
    
  } else {
    d <- as.data.frame(res)
  }
  
  # Calculate plotted values
  if (relative) {
    d$y <- d[[est_col]] / d[[true_col]]
    ylab <- paste0("Estimated / true ", sym)
  } else {
    d$y <- d[[est_col]]
    d$true <- d[[true_col]]
    ylab <- paste("Estimated", sym)
  }
  
  # Base plot
  p <- ggplot2::ggplot(d, ggplot2::aes(x = n_obs_f, y = y))
  
  # Boxplots
  if (two) {
    p <- p +
      ggplot2::geom_boxplot(
        ggplot2::aes(fill = .source),
        position = ggplot2::position_dodge2(preserve = "single"),
        outliers = show_outliers,          # FALSE = drop + don't affect y-axis
        outlier.size = 0.6,
        linewidth = 0.3
      ) +
      ggplot2::scale_fill_manual(
        values = setNames(fill[1:2], labels),
        name = "Model"
      )
  } else {
    p <- p +
      ggplot2::geom_boxplot(
        fill = fill[1],
        outliers = show_outliers,
        outlier.size = 0.6,
        linewidth = 0.3
      )
  }
  
  # Facets and labels
  p <- p +
    .facet_nu_sigma_e(d) +
    ggplot2::labs(
      x = "Number of observations",
      y = ylab,
      title = paste("Estimates of", sym, "by sample size")
    ) +
    .theme_sim() +
    ggplot2::theme(
      legend.position = if (two) "bottom" else "none"
    )
  
  # Reference lines
  if (relative) {
    p <- p +
      ggplot2::geom_hline(
        yintercept = 1,
        linetype = "dashed",
        colour = "firebrick"
      ) +
      .scale_y_log2()
  } else {
    p <- p +
      ggplot2::geom_hline(
        ggplot2::aes(yintercept = true),
        linetype = "dashed",
        colour = "firebrick"
      )
  }
  
  p
}