library(fmesher)

generate_locations <- function(n_obs, domain = c(0, 1)) {
  #' Generate Random Observation Locations in a 2D Domain
  #'
  #' Generates uniformly distributed random observation locations within a
  #' square domain. Each location consists of an independently sampled
  #' x-coordinate and y-coordinate.
  #'
  #' This function can be used to generate observation locations for
  #' simulating and fitting two-dimensional Whittle-Matérn SPDE models.
  #' Setting the random seed before calling the function makes the
  #' generated locations reproducible.
  #'
  #' @param n_obs Integer. Number of observation locations to generate.
  #'   Must be a positive integer.
  #' @param domain Numeric vector of length two specifying the lower and
  #'   upper bounds of the domain. The same bounds are used for both
  #'   coordinates. Defaults to c(0, 1), corresponding to the unit square.
  #'
  #' @return A numeric matrix with n_obs rows and two columns, named
  #'   x and y, containing the generated observation coordinates.
  #'   All coordinates lie within the specified domain.
  #'
  #' @examples
  #' set.seed(1)
  #' locations <- generate_locations(n_obs = 100)
  #'
  #' # Generate locations in the square [-1, 1] x [-1, 1]
  #' locations <- generate_locations(
  #'   n_obs = 200,
  #'   domain = c(-1, 1)
  #' )
  
  # Argument safety checks
  stopifnot(
    length(domain) == 2,
    is.finite(domain[1]),
    is.finite(domain[2]),
    domain[1] < domain[2],
    length(n_obs) == 1,
    is.finite(n_obs),
    n_obs >= 1,
    n_obs == as.integer(n_obs)
  )
  
  # Uniformly random distributed locations
  locations <- cbind(
    x = runif(n_obs, domain[1], domain[2]),
    y = runif(n_obs, domain[1], domain[2])
  )
  
  return(locations)
}



generate_2d_mesh <- function(
    locations  = NULL,
    loc.domain = cbind(c(0, 1, 1, 0), c(0, 0, 1, 1)),
    max.edge   = c(0.05, 0.15),
    cutoff     = 0.005,
    offset     = c(0.1, 0.5)
) {
  #' Generate a Two-Dimensional Triangular Mesh
  #'
  #' Constructs a triangular finite element mesh using the fmesher package.
  #' If `locations` is supplied, the mesh is built around those points. If it is
  #' `NULL`, the mesh is built from the spatial domain `loc.domain` instead.
  #'
  #' The resulting mesh can be used to represent a spatial field through
  #' piecewise linear finite element basis functions when approximating a
  #' Whittle-Matérn SPDE.
  #'
  #' @param locations Numeric matrix with two columns (x, y), at least three
  #'   rows, or `NULL` (default). When `NULL`, `loc.domain` is used instead.
  #' @param loc.domain Numeric matrix with two columns defining the spatial
  #'   domain, used only when `locations` is `NULL`. Defaults to the corners of
  #'   the unit square [0, 1]^2.
  #' @param max.edge Numeric vector of length two: maximum triangle edge lengths
  #'   in the inner and outer mesh regions. Defaults to c(0.05, 0.15).
  #' @param cutoff Non-negative scalar: minimum separation used when handling
  #'   nearby points. Defaults to 0.005.
  #' @param offset Numeric vector of length two: extension of the mesh beyond the
  #'   inner and outer boundaries. See [fmesher::fm_mesh_2d()]. Defaults to
  #'   c(0.1, 0.5).
  #'
  #' @return An fm_mesh_2d object.
  #'
  #' @seealso [fmesher::fm_mesh_2d()]
  #'
  #' @examples
  #' # Mesh over the default unit square
  #' mesh <- generate_2d_mesh()
  #'
  #' # Mesh around observed locations
  #' set.seed(1)
  #' locations <- generate_locations(n_obs = 100)
  #' mesh <- generate_2d_mesh(locations, max.edge = c(0.05, 0.15))
  #' plot(mesh)
  
  # Argument safety checks (shared)
  stopifnot(
    length(max.edge) == 2,
    all(is.finite(max.edge)),
    all(max.edge > 0),
    length(cutoff) == 1,
    is.finite(cutoff),
    cutoff >= 0,
    length(offset) == 2,
    all(is.finite(offset))
  )
  
  if (is.null(locations)) {
    # No observation locations: build the mesh from the domain
    stopifnot(
      is.matrix(loc.domain),
      ncol(loc.domain) == 2,
      nrow(loc.domain) >= 3,
      all(is.finite(loc.domain))
    )
    mesh <- fmesher::fm_mesh_2d(
      loc.domain = loc.domain,
      max.edge   = max.edge,
      cutoff     = cutoff,
      offset     = offset
    )
  } else {
    stopifnot(
      is.matrix(locations),
      ncol(locations) == 2,
      nrow(locations) >= 3,
      all(is.finite(locations))
    )
    mesh <- fmesher::fm_mesh_2d(
      loc      = locations,
      max.edge = max.edge,
      cutoff   = cutoff,
      offset   = offset
    )
  }
  
  return(mesh)
}



plot_2d_mesh <- function(
    mesh,
    loc.domain = cbind(c(0, 1, 1, 0), c(0, 0, 1, 1)),
    locations  = NULL,
    main       = "Triangular mesh",
    mesh.col   = "grey40",
    domain.col = "firebrick",
    pad        = 0.02,
    ...
) {
  #' Plot a 2D Mesh with Axes and the Spatial Domain
  #'
  #' Draws the triangulation of an fm_mesh_2d object together with labelled
  #' axes, a light grid, and the outline of the spatial domain `loc.domain`
  #' (the convex hull of its points). Observation locations can optionally be
  #' overlaid.
  #'
  #' @param mesh An fm_mesh_2d object, e.g. from [generate_2d_mesh()].
  #' @param loc.domain Numeric matrix with two columns defining the spatial
  #'   domain. Defaults to the unit square [0, 1]^2.
  #' @param locations Optional numeric matrix with two columns of observation
  #'   locations to overlay as points.
  #' @param main Plot title.
  #' @param mesh.col Colour of the triangle edges.
  #' @param domain.col Colour of the domain outline.
  #' @param pad Fraction of the mesh extent added as margin around the plot.
  #' @param ... Further arguments passed to [graphics::plot()] (e.g. `xlab`).
  #'
  #' @return Invisibly, the mesh.
  #'
  #' @examples
  #' mesh <- generate_2d_mesh()
  #' plot_2d_mesh(mesh)
  #'
  #' set.seed(1)
  #' locations <- generate_locations(n_obs = 100)
  #' mesh <- generate_2d_mesh(locations)
  #' plot_2d_mesh(mesh, locations = locations)
  
  stopifnot(
    inherits(mesh, "fm_mesh_2d"),
    is.matrix(loc.domain),
    ncol(loc.domain) == 2,
    nrow(loc.domain) >= 3,
    all(is.finite(loc.domain)),
    is.null(locations) || (is.matrix(locations) && ncol(locations) == 2),
    length(pad) == 1,
    pad >= 0
  )
  
  # Mesh geometry: vertex coordinates and triangle vertex indices
  x  <- mesh$loc[, 1]
  y  <- mesh$loc[, 2]
  tv <- mesh$graph$tv
  
  # Plot limits cover the full mesh, so the outer extension is visible
  xr <- range(x)
  yr <- range(y)
  xlim <- xr + c(-1, 1) * pad * diff(xr)
  ylim <- yr + c(-1, 1) * pad * diff(yr)
  
  # Empty plot with axes and grid, equal aspect ratio
  plot(
    NA, xlim = xlim, ylim = ylim, asp = 1,
    xlab = "x", ylab = "y", main = main,
    axes = FALSE, ...
  )
  axis(1)
  axis(2, las = 1)
  box()
  grid(col = "grey90", lty = 1)
  
  # Triangles: one NA-separated polygon path for all of them
  xs <- as.vector(rbind(x[tv[, 1]], x[tv[, 2]], x[tv[, 3]], NA))
  ys <- as.vector(rbind(y[tv[, 1]], y[tv[, 2]], y[tv[, 3]], NA))
  polygon(xs, ys, col = NA, border = mesh.col, lwd = 0.5)
  
  # Domain outline (convex hull of loc.domain)
  hull <- chull(loc.domain)
  hull <- c(hull, hull[1])
  lines(loc.domain[hull, 1], loc.domain[hull, 2],
        col = domain.col, lwd = 2, lty = 2)
  
  # Optional observation locations
  if (!is.null(locations)) {
    points(locations, pch = 16, cex = 0.5, col = "steelblue")
  }
  
  # Legend
  items <- c("Mesh", "Domain")
  cols  <- c(mesh.col, domain.col)
  ltys  <- c(1, 2)
  lwds  <- c(1, 2)
  pchs  <- c(NA, NA)
  if (!is.null(locations)) {
    items <- c(items, "Locations")
    cols  <- c(cols, "steelblue")
    ltys  <- c(ltys, NA)
    lwds  <- c(lwds, NA)
    pchs  <- c(pchs, 16)
  }
  legend("topright", legend = items, col = cols, lty = ltys,
         lwd = lwds, pch = pchs, bg = "white", cex = 0.8)
  
  invisible(mesh)
}