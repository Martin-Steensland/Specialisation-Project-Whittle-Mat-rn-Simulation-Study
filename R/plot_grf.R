library(ggplot2)

plot_latent_field_2d_heatmap <- function(
    n_grid, 
    mesh, 
    result, 
    domain, 
    title = "True latent field", 
    file = NULL, 
    width = 12, 
    height = 10, 
    dpi = 300
) {
  #' Plot a Heatmap of Simulated Latent Field in Two Dimensions
  #'
  #' Evaluates the finite-element representation of a simulated latent field
  #' on a regular grid and displays the result as a raster plot.
  #'
  #' The field coefficients are evaluated at the grid locations using
  #' `fmesher::fm_basis()`. The resulting plot can optionally be saved
  #' to a file.
  #'
  #' @param n_grid Integer specifying the number of grid points along each
  #'   coordinate axis. The resulting grid contains `n_grid^2` locations.
  #' @param mesh An `fm_mesh_2d` mesh object used to represent the field.
  #' @param result A list returned by [simulate_field()], containing
  #'   the mesh coefficients in `result$field`.
  #' @param domain Numeric vector of length two specifying the lower and
  #'   upper bounds of the square plotting domain. Defaults are not supplied
  #'   because the domain should be chosen explicitly.
  #' @param title Character string specifying the plot title.
  #' @param file Optional output filename. If `NULL`, the plot is not saved.
  #'   Supported file extensions are `.png`, `.pdf`, and `.jpeg`.
  #' @param width Plot width in inches when saving.
  #' @param height Plot height in inches when saving.
  #' @param dpi Resolution in dots per inch when saving raster images.
  #'
  #' @return A `ggplot` object. The plot is also saved to `file` if a filename
  #'   is supplied.
  #'
  #' @examples
  #' locations <- generate_locations(100)
  #' mesh <- generate_2d_mesh(locations)
  #'
  #' result <- simulate_field(
  #'   mesh = mesh, alpha = 2, d = 2,
  #'   sigma = 1, rho = 0.4, m = 2
  #' )
  #'
  #' p <- plot_latent_field_2d_heatmap(
  #'   n_grid = 200,
  #'   mesh = mesh,
  #'   result = result,
  #'   domain = c(0, 1),
  #'   title = "True latent field",
  #'   file = "matern_true_latent_field.png"
  #' )
  
  # Validate inputs
  stopifnot(
    length(n_grid) == 1,
    is.finite(n_grid),
    n_grid >= 2,
    n_grid == as.integer(n_grid),
    length(domain) == 2,
    all(is.finite(domain)),
    domain[1] < domain[2],
    is.numeric(result$field),
    length(result$field) > 0,
    is.character(title),
    length(title) == 1
  )
  
  nx <- as.integer(n_grid)
  ny <- as.integer(n_grid)
  
  # Construct the regular evaluation grid
  grid <- expand.grid(
    x = seq(domain[1], domain[2], length.out = nx),
    y = seq(domain[1], domain[2], length.out = ny)
  )
  
  # Evaluate the finite-element field at grid locations
  A_grid <- fmesher::fm_basis(
    mesh,
    loc = as.matrix(grid[, c("x", "y")])
  )
  
  grid$value <- as.numeric(A_grid %*% result$field)
  
  # Construct the plot
  p <- ggplot2::ggplot(grid, ggplot2::aes(x = x, y = y, fill = value)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_viridis_c(name = "Field value") +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = "x", y = "y") +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 25, face = "bold", margin = ggplot2::margin(b = 8)),
      plot.subtitle = ggplot2::element_text(size = 15, margin = ggplot2::margin(b = 15)),
      strip.text = ggplot2::element_text(size = 17, face = "bold"),
      axis.title = ggplot2::element_text(size = 13),
      axis.text = ggplot2::element_text(size = 11),
      legend.title = ggplot2::element_text(size = 12),
      legend.text = ggplot2::element_text(size = 11),
      panel.spacing = grid::unit(1.5, "lines"),
      plot.margin = ggplot2::margin(15, 15, 15, 15)
    )
  
  # Save only if a filename was supplied
  if (!is.null(file)) {
    ggplot2::ggsave(
      filename = file,
      plot = p,
      width = width,
      height = height,
      units = "in",
      dpi = dpi
    )
  }
  
  return(p)
}



plot_latent_field_3d_surface <- function(
    n_grid, 
    mesh, 
    result, 
    domain, 
    theta = 35, 
    phi = 30, 
    n_col = 100, 
    title = "True latent field", 
    file = NULL, 
    width = 12, 
    height = 10) {
  #' Plot a 3D surface of a Simulated Latent Field in Three Dimensions
  #'
  #' Evaluates a simulated latent field on a regular grid and displays it
  #' as a three-dimensional surface using `graphics::persp()`. Surface
  #' facets are coloured according to their average field value.
  #'
  #' A colour bar is displayed alongside the surface. The plot can optionally
  #' be saved as a PNG, PDF, or EPS file.
  #'
  #' @param n_grid Integer specifying the number of grid points along each
  #'   coordinate axis.
  #' @param mesh An `fm_mesh_2d` mesh object used to represent the field.
  #' @param result A list returned by [sim_true_latent_field()], containing
  #'   the mesh coefficients in `result$field`.
  #' @param domain Numeric vector of length two specifying the lower and
  #'   upper bounds of the square plotting domain.
  #' @param theta Numeric scalar specifying the azimuthal viewing angle
  #'   passed to `graphics::persp()`.
  #' @param phi Numeric scalar specifying the colatitude viewing angle
  #'   passed to `graphics::persp()`.
  #' @param n_col Positive integer specifying the number of colours used
  #'   for the surface and colour bar.
  #' @param title Character string specifying the main plot title.
  #' @param file Optional output filename. If `NULL`, the plot is not saved.
  #'   Supported extensions are `.png`, `.pdf`, and `.eps`.
  #' @param width Plot width in inches when saving.
  #' @param height Plot height in inches when saving.
  #'
  #' @return Invisibly returns the output filename, or `NULL` if the plot
  #'   was not saved. The plot is drawn on the active graphics device.
  #'
  #' @seealso [sim_true_latent_field()]
  #'
  #' @examples
  #' locations <- generate_locations(100)
  #' mesh <- generate_2d_mesh(locations)
  #'
  #' result <- simulate_field(
  #'   mesh = mesh, alpha = 2, d = 2,
  #'   sigma = 1, rho = 0.4, m = 2
  #' )
  #'
  #' plot_latent_field_3d_surface(
  #'   n_grid = 100,
  #'   mesh = mesh,
  #'   result = result,
  #'   domain = c(0, 1),
  #'   title = "True latent field (3D)",
  #'   file = "matern_true_latent_field_3d.pdf"
  #' )
  
  # Validate inputs
  stopifnot(
    length(n_grid) == 1,
    is.finite(n_grid),
    n_grid >= 2,
    n_grid == as.integer(n_grid),
    length(domain) == 2,
    all(is.finite(domain)),
    domain[1] < domain[2],
    length(theta) == 1,
    is.finite(theta),
    length(phi) == 1,
    is.finite(phi),
    length(n_col) == 1,
    is.finite(n_col),
    n_col >= 2,
    n_col == as.integer(n_col),
    is.numeric(result$field),
    length(result$field) > 0,
    is.character(title),
    length(title) == 1
  )
  
  n_grid <- as.integer(n_grid)
  n_col <- as.integer(n_col)
  
  # Construct the regular evaluation grid
  x_seq <- seq(domain[1], domain[2], length.out = n_grid)
  y_seq <- seq(domain[1], domain[2], length.out = n_grid)
  
  grid <- expand.grid(x = x_seq, y = y_seq)
  
  # Evaluate the finite-element field at grid locations
  A_grid <- fmesher::fm_basis(
    mesh,
    loc = as.matrix(grid[, c("x", "y")])
  )
  
  # expand.grid varies x fastest
  z <- matrix(
    as.numeric(A_grid %*% result$field),
    nrow = n_grid,
    ncol = n_grid
  )
  
  # Calculate the mean value of each surface facet
  nr <- nrow(z)
  nc <- ncol(z)
  
  z_facet <- (
    z[-1, -1] +
      z[-1, -nc] +
      z[-nr, -1] +
      z[-nr, -nc]
  ) / 4
  
  zlim <- range(z)
  
  # Build a colour palette and robust colour breaks
  pal <- viridisLite::viridis(n_col)
  
  if (diff(zlim) == 0) {
    # Avoid duplicate breaks if the surface is constant
    facet_col <- matrix(
      pal[ceiling(n_col / 2)],
      nrow = n_grid - 1,
      ncol = n_grid - 1
    )
  } else {
    breaks <- seq(zlim[1], zlim[2], length.out = n_col + 1)
    
    col_idx <- cut(
      z_facet,
      breaks = breaks,
      include.lowest = TRUE,
      labels = FALSE
    )
    
    facet_col <- matrix(
      pal[as.integer(col_idx)],
      nrow = n_grid - 1,
      ncol = n_grid - 1
    )
  }
  
  # Open an output device if saving was requested
  if (!is.null(file)) {
    ext <- tolower(tools::file_ext(file))
    
    if (ext == "pdf") {
      grDevices::pdf(file, width = width, height = height)
    } else if (ext == "eps") {
      grDevices::postscript(
        file,
        width = width,
        height = height,
        horizontal = FALSE,
        onefile = FALSE,
        paper = "special"
      )
    } else if (ext == "png") {
      grDevices::png(
        file,
        width = width,
        height = height,
        units = "in",
        res = 300
      )
    } else {
      stop(
        "Unsupported file extension. Use .png, .pdf, .eps, or file = NULL."
      )
    }
    
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  
  # Set up the surface and colour-bar panels
  graphics::layout(
    matrix(1:2, nrow = 1),
    widths = c(6, 1)
  )
  
  # Draw the surface
  graphics::par(mar = c(1, 1, 6, 1))
  
  graphics::persp(
    x_seq,
    y_seq,
    z,
    theta = theta,
    phi = phi,
    expand = 0.6,
    col = facet_col,
    border = NA,
    zlim = zlim,
    ticktype = "detailed",
    nticks = 5,
    xlab = "x",
    ylab = "y",
    zlab = "Field value",
    cex.axis = 0.8,
    cex.lab = 1.1,
    main = title,
    adj = 0,
    line = 3.5,
    cex.main = 2,
    font.main = 2
  )
  
  # Draw the colour bar
  graphics::par(mar = c(5, 1, 6, 5))
  
  zz <- seq(zlim[1], zlim[2], length.out = n_col)
  
  if (diff(zlim) == 0) {
    # Give image() a non-degenerate vertical range for a constant field
    zz <- seq(zlim[1] - 0.5, zlim[2] + 0.5, length.out = n_col)
  }
  
  graphics::image(
    x = c(0, 1),
    y = zz,
    z = matrix(zz, nrow = 1),
    col = pal,
    axes = FALSE,
    xlab = "",
    ylab = ""
  )
  
  graphics::axis(4, las = 1)
  graphics::mtext("Field value", side = 4, line = 3)
  graphics::box()
  
  invisible(file)
}



plot_observations <- function(
    observations, 
    value = "y_obs", 
    title = "Spatial observations", 
    file = NULL, 
    point_size = 2) {
  #' Plot Simulated Spatial Observations
  #'
  #' Visualizes spatial observations as a scatter plot, with point colours
  #' representing either the observed values or the true latent field.
  #'
  #' The function is intended for exploring simulated spatial datasets
  #' generated by [sim_observations()].
  #'
  #' @param observations Data frame returned by [sim_observations()],
  #'   containing spatial coordinates and simulated observations.
  #' @param value Character string specifying which variable to visualize.
  #'   Must be either `"y_obs"` (noisy observations) or `"u_true"`
  #'   (true latent field values). Defaults to `"y_obs"`.
  #' @param title Character string specifying the plot title.
  #' @param file Optional output filename. If `NULL`, the plot is not saved.
  #' @param point_size Numeric scalar specifying the point size.
  #'
  #' @return A `ggplot` object.
  #'
  #' @examples
  #' p <- plot_observations(
  #'   observations,
  #'   value = "y_obs",
  #'   title = "Simulated observations"
  #' )
  #'
  #' print(p)
  
  # Validate inputs
  stopifnot(
    is.data.frame(observations),
    all(c("x", "y", "y_obs", "u_true") %in% names(observations)),
    value %in% c("y_obs", "u_true"),
    is.numeric(observations[[value]]),
    all(is.finite(observations[[value]])),
    length(point_size) == 1,
    is.finite(point_size),
    point_size > 0
  )
  
  # Construct the plot
  p <- ggplot2::ggplot(
    observations,
    ggplot2::aes(
      x = x,
      y = y,
      colour = .data[[value]]
    )
  ) +
    ggplot2::geom_point(size = point_size) +
    ggplot2::scale_colour_viridis_c(name = if (value == "y_obs") "Observed value" else "True field") +
    ggplot2::coord_fixed() +
    ggplot2::labs(title = title, x = "x", y = "y") +
    ggplot2::theme_minimal(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text( size = 20, face = "bold"),
      axis.title = ggplot2::element_text(size = 13),
      legend.title = ggplot2::element_text(size = 12),
      legend.text = ggplot2::element_text(size = 11)
    )
  
  # Save if requested
  if (!is.null(file)) {
    ggplot2::ggsave(
      filename = file,
      plot = p,
      width = 10,
      height = 8,
      units = "in",
      dpi = 300
    )
  }
  
  return(p)
}