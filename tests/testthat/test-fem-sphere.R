test_that("Spherical assembler matches fmesher in the isotropic case", {
  mesh <- fmesher::fm_rcdt_2d_inla(globe = 5)
  fem <- fmesher::fm_fem(mesh, order = 1)
  res <- build_spde_matrices(mesh, manifold = "spherical")

  # Comparing our mass matrix with fmesher one
  # FMesher uses the projection of the triangles on the sphere to compute the area
  expect_lt(max(abs(res$C - fem$c0)), 1e-3)
  expect_lt(max(abs((res$K11 + res$K22) - fem$g1)), 1e-12)

  # Checking symmetries
  expect_lt(max(abs(res$K11 - Matrix::t(res$K11))), 1e-12)
  expect_lt(max(abs(res$K22 - Matrix::t(res$K22))), 1e-12)
  expect_lt(max(abs(res$K12 - Matrix::t(res$K12))), 1e-12)

  # Checking properties of matrices
  expect_lt(max(abs(Matrix::rowSums(res$K11))), 1e-12)
  expect_lt(max(abs(Matrix::rowSums(res$K22))), 1e-12)
  expect_lt(max(abs(Matrix::rowSums(res$K12))), 1e-12)
})

test_that("Spherical mass matrix C converges to fmesher spherical area as mesh refines", {
  mesh_coarse <- fmesher::fm_rcdt_2d_inla(globe = 5)
  mesh_fine <- fmesher::fm_rcdt_2d_inla(globe = 10)

  err_coarse <- max(abs(
    build_spde_matrices(mesh_coarse, "spherical")$C -
      fmesher::fm_fem(mesh_coarse, order = 1)$c0
  ))
  err_fine <- max(abs(
    build_spde_matrices(mesh_fine, "spherical")$C -
      fmesher::fm_fem(mesh_fine, order = 1)$c0
  ))

  expect_lt(err_fine, err_coarse / 3)
})
