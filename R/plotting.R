
#' Plot a continuous planar SPDE spatial field
#'
#' Evaluates the piecewise-linear FEM field defined on a 2D planar `fmesher`
#' mesh over a regular grid and renders it as a continuous raster map using
#' `ggplot2`. Grid points falling outside the mesh boundary are left
#' transparent.
#'
#' @param mesh A planar `fm_mesh_2d` mesh object created with `fmesher`.
#' @param beta_vector Numeric vector of length `mesh$n` containing field values
#'   associated with the mesh vertices (e.g., posterior mean).
#' @param main_title Character string or plotmath `expression` for the plot
#'   title. Default is `"Spatial Field"`.
#' @param resolution Integer. Grid resolution along each axis
#'   (`resolution x resolution`). Default is `100L`.
#' @param xlim,ylim Numeric length-2 vectors giving the plotting window, or
#'   `NULL` to infer limits from the mesh vertex coordinates. Default is
#'   `c(0, 10)`.
#' @param zlim Optional numeric length-2 vector for the color-scale limits
#'   `c(min, max)`. Values outside `zlim` are clamped to the boundary colors.
#'   If `NULL` (default), limits are inferred from the evaluated field.
#' @param symmetric Logical. If `TRUE` and `zlim` is `NULL`, centers the color
#'   scale symmetrically around zero. Default is `FALSE`.
#' @param palette Character scalar naming an HCL palette (e.g., `"Spectral"`,
#'   `"RdBu"`, `"Viridis"`, `"Inferno"`) or a vector of custom colors.
#' @param rev_palette Logical. Whether to reverse the color scale (default
#'   `TRUE`).
#' @param legend_title Character string or plotmath `expression` for the
#'   colorbar title. Default is `"Value"`.
#'
#' @return A `ggplot` object that can be printed, customized with additional
#'   `ggplot2` layers, or saved with `ggplot2::ggsave()`.
#' @export
plot_spde_field <- function(
  mesh,
  beta_vector,
  main_title = "Spatial Field",
  resolution = 100L,
  xlim = c(0, 10),
  ylim = c(0, 10),
  zlim = NULL,
  symmetric = FALSE,
  palette = "Spectral",
  rev_palette = TRUE,
  legend_title = "Value"
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop(
      "Package 'ggplot2' is required for plot_spde_field(). ",
      "Install it with install.packages('ggplot2').",
      call. = FALSE
    )
  }

  if (length(beta_vector) != mesh$n) {
    stop(
      "Length of 'beta_vector' must match the number of mesh vertices (mesh$n).",
      call. = FALSE
    )
  }

  if (is.null(xlim)) xlim <- range(mesh$loc[, 1], na.rm = TRUE)
  if (is.null(ylim)) ylim <- range(mesh$loc[, 2], na.rm = TRUE)

  grid_df <- expand.grid(
    x = seq(xlim[1], xlim[2], length.out = resolution),
    y = seq(ylim[1], ylim[2], length.out = resolution)
  )

  # Evaluate the piecewise-linear FEM field on the 2D grid (NA outside mesh)
  grid_df$value <- as.numeric(
    fmesher::fm_evaluate(
      mesh,
      loc = as.matrix(grid_df),
      field = beta_vector
    )
  )

  # Determine color scale limits
  if (is.null(zlim)) {
    if (symmetric) {
      max_abs <- max(abs(grid_df$value), na.rm = TRUE)
      zlim <- c(-max_abs, max_abs)
    } else {
      zlim <- range(grid_df$value, na.rm = TRUE)
    }
  }
  if (diff(zlim) == 0) {
    zlim <- zlim + c(-1e-6, 1e-6)
  }

  # Clamp values to zlim (preserves NAs outside the mesh without needing 'scales')
  grid_df$value_plot <- pmax(pmin(grid_df$value, zlim[2]), zlim[1])

  colors <- .resolve_palette(palette = palette, rev_palette = rev_palette)

  p <- ggplot2::ggplot(
    grid_df,
    ggplot2::aes(x = x, y = y, fill = value_plot)
  ) +
    ggplot2::geom_raster(interpolate = FALSE) +
    ggplot2::scale_fill_gradientn(
      colours = colors,
      limits = zlim,
      na.value = "transparent",
      name = legend_title
    ) +
    ggplot2::coord_fixed(
      ratio = 1,
      xlim = xlim,
      ylim = ylim,
      expand = FALSE
    ) +
    ggplot2::labs(
      title = main_title,
      x = "X",
      y = "Y"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())

  p
}


#' Project a spherical FEM field onto a regular longitude-latitude grid
#'
#' Evaluates a piecewise-linear finite element field defined on the vertices of
#' a spherical mesh over a regular 2D longitude-latitude grid by mapping each
#' grid point to Cartesian coordinates on the unit sphere \eqn{S^2}.
#'
#' @param mesh An `fm_mesh_2d` spherical mesh object from `fmesher`.
#' @param field_vector Numeric vector of length `mesh$n` containing the field
#'   values at the mesh vertices.
#' @param n_lon Integer. Number of grid points along longitude (`-180` to `180`).
#' @param n_lat Integer. Number of grid points along latitude (`-90` to `90`).
#'
#' @return A `data.frame` with columns `lon`, `lat`, and `value`.
#' @keywords internal
.project_field_to_grid <- function(mesh, field_vector, n_lon = 360L, n_lat = 180L) {
  if (length(field_vector) != mesh$n) {
    stop("Length of 'field_vector' must match the number of mesh vertices (mesh$n).")
  }

  lon_seq <- seq(-180, 180, length.out = n_lon)
  lat_seq <- seq(-90, 90, length.out = n_lat)
  grid_df <- expand.grid(lon = lon_seq, lat = lat_seq)

  # Convert (lon, lat) in degrees to 3D Cartesian coordinates on the unit sphere
  lon_rad <- grid_df$lon * pi / 180
  lat_rad <- grid_df$lat * pi / 180
  is_pole <- abs(grid_df$lat) == 90

  loc_3d <- cbind(
    x = ifelse(is_pole, 0, cos(lat_rad) * cos(lon_rad)),
    y = ifelse(is_pole, 0, cos(lat_rad) * sin(lon_rad)),
    z = ifelse(is_pole, sign(grid_df$lat), sin(lat_rad))
  )

  # Interpolate the FEM field linearly from mesh vertices onto the 3D grid points
  grid_df$value <- as.numeric(
    fmesher::fm_evaluate(mesh, loc = loc_3d, field = field_vector)
  )

  grid_df
}

#' Resolve a color palette specification into hex color values
#'
#' Accepts either the name of a built-in HCL palette (see `grDevices::hcl.pals()`)
#' or a custom character vector of colors, optionally reversing the order.
#'
#' @param palette Character scalar naming an HCL palette (e.g. `"Spectral"`,
#'   `"RdBu"`, `"Viridis"`, `"Inferno"`), or a character vector of custom colors.
#' @param rev_palette Logical. If `TRUE`, reverses the color order.
#' @param n_colors Integer. Number of discrete color stops to generate when
#'   `palette` is a palette name.
#'
#' @return A character vector of hex colors suitable for `ggplot2::scale_fill_gradientn()`.
#' @keywords internal
.resolve_palette <- function(palette, rev_palette = FALSE, n_colors = 100L) {
  if (length(palette) == 1L) {
    grDevices::hcl.colors(n_colors, palette = palette, rev = rev_palette)
  } else {
    if (rev_palette) rev(palette) else palette
  }
}

#' Plot a spatial SPDE field on the sphere as a 2D equirectangular map
#'
#' Projects a spatial field defined on the vertices of a spherical `fmesher`
#' mesh onto a regular longitude-latitude grid and renders it as a continuous
#' 2D raster map using `ggplot2`, with optional world coastlines and customizable
#' color scales.
#'
#' @param mesh An `fm_mesh_2d` spherical mesh object from `fmesher`.
#' @param field_vector Numeric vector of length `mesh$n` with field values at
#'   the mesh vertices.
#' @param main_title Character string or plotmath `expression` for the plot title.
#' @param n_lon Integer. Horizontal grid resolution in pixels (default `360L`).
#' @param n_lat Integer. Vertical grid resolution in pixels (default `180L`).
#' @param zlim Optional numeric vector of length 2 giving color scale limits
#'   `c(min, max)`. Values outside `zlim` are squished to the boundary colors.
#'   If `NULL`, limits are inferred from the projected field.
#' @param symmetric Logical. If `TRUE` and `zlim` is `NULL`, centers the color
#'   scale symmetrically around zero (useful for anomalies and trends).
#' @param palette Character scalar naming an HCL palette (e.g. `"Spectral"`,
#'   `"RdBu"`, `"Viridis"`, `"Inferno"`) or a vector of custom colors.
#' @param rev_palette Logical. Whether to reverse the color scale (default `TRUE`
#'   so diverging palettes like `"Spectral"` and `"RdBu"` map blue to low values
#'   and red to high values).
#' @param legend_title Character string or plotmath `expression` for the colorbar
#'   title (default `"Value"`).
#' @param add_coast Logical. If `TRUE` and the `maps` package is installed,
#'   overlays world coastline boundaries.
#' @param coast_color Character string specifying the coastline stroke color.
#' @param coast_lwd Numeric. Line width for coastline boundaries.
#'
#' @return A `ggplot` object that can be printed, customized with additional
#'   `ggplot2` layers, or saved with `ggplot2::ggsave()`.
#' @export
plot_spde_field_sphere <- function(
  mesh,
  field_vector,
  main_title = "Spatial Field",
  n_lon = 360L,
  n_lat = 180L,
  zlim = NULL,
  symmetric = FALSE,
  palette = "Spectral",
  rev_palette = TRUE,
  legend_title = "Value",
  add_coast = TRUE,
  coast_color = "grey20",
  coast_lwd = 0.25
) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required for plot_spde_field_sphere().", call. = FALSE)
}
  grid_df <- .project_field_to_grid(
    mesh = mesh,
    field_vector = field_vector,
    n_lon = n_lon,
    n_lat = n_lat
  )

  # Determine color scale limits
  if (is.null(zlim)) {
    if (symmetric) {
      max_abs <- max(abs(grid_df$value), na.rm = TRUE)
      zlim <- c(-max_abs, max_abs)
    } else {
      zlim <- range(grid_df$value, na.rm = TRUE)
    }
  }
  if (diff(zlim) == 0) {
    zlim <- zlim + c(-1e-6, 1e-6)
  }

  colors <- .resolve_palette(palette = palette, rev_palette = rev_palette)
  grid_df$value_plot <- pmax(pmin(grid_df$value, zlim[2]), zlim[1])

  p <- ggplot2::ggplot(grid_df, ggplot2::aes(x = lon, y = lat, fill = value_plot)) + 
    ggplot2::geom_raster(interpolate = TRUE) +
    ggplot2::scale_fill_gradientn(
      colours = colors,
      limits = zlim,
      name = legend_title
    ) +
    ggplot2::coord_fixed(
      ratio = 1,
      xlim = c(-180, 180),
      ylim = c(-90, 90),
      expand = FALSE
    ) +
    ggplot2::labs(
      title = main_title,
      x = "Longitude",
      y = "Latitude"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank())

  # Overlay world coastlines without inheriting fill aesthetics
  if (add_coast && requireNamespace("maps", quietly = TRUE)) {
    world_df <- ggplot2::map_data("world")
    p <- p + ggplot2::geom_path(
      data = world_df,
      mapping = ggplot2::aes(x = long, y = lat, group = group),
      color = coast_color,
      linewidth = coast_lwd,
      inherit.aes = FALSE
    )
  }

  p
}