#' Build SPDE Matrices (Isotropic)
#'
#' This function takes a spatial mesh and constructs the finite element
#' matrices (Mass matrix C and Stiffness matrix K) required for SPDE modeling.
#'
#' @param mesh An `fm_mesh_2d` object created via `fmesher`.
#' @param manifold Character string. Either `"planar"` or `"spherical"`.
#'
#' @return A list containing two sparse matrices: `C` (Mass) and `K` (Stiffness).
#' @export
#'
#' @examples
#' # mesh <- fmesher::fm_rcdt_2d_inla(...)
#' # matrices <- build_spde_matrices(mesh, manifold = "planar")
build_spde_matrices <- function(mesh, manifold = c("planar", "spherical")) {
  manifold <- match.arg(manifold)

  if (!inherits(mesh, "fm_mesh_2d")) {
    stop(
      "Input 'mesh' must be an 'fm_mesh_2d' object from the fmesher package."
    )
  }

  V <- mesh$loc
  F_r <- mesh$graph$tv

  F_cpp <- F_r - 1L

  matrices <- .build_spde_matrices_cpp(V, F_cpp, manifold)

  return(matrices)
}
