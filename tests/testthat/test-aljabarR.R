test_that("determinan dihitung dengan benar", {
  A <- matrix(c(2, 1, 3, 4), 2, byrow = TRUE)
  expect_equal(determinan(A), 5)
  expect_equal(determinan(matrix(c(1, 2, 2, 4), 2)), 0)
  expect_equal(determinan(matrix(7, 1, 1)), 7)
})

test_that("determinan menolak input yang tidak sesuai", {
  expect_error(determinan(matrix(1:6, 2, 3)), "persegi")
  expect_error(determinan(c(1, 2, 3)), "dua dimensi")
})

test_that("determinan sama dengan det() bawaan R pada matriks acak", {
  set.seed(1)
  for (n in 2:6) {
    A <- matrix(rnorm(n * n), n)
    expect_equal(determinan(A), det(A), tolerance = 1e-10)
  }
})

test_that("matriks bernilai kecil tetapi tidak singular tidak dianggap singular", {
  A <- diag(1e-9, 2)
  expect_equal(determinan(A), 1e-18)
})

test_that("invers matriks menghasilkan identitas saat dikalikan", {
  A <- matrix(c(2, 1, 3, 4), 2, byrow = TRUE)
  hasil <- invers_matriks(A)
  expect_equal(A %*% hasil, diag(2), tolerance = 1e-8)
})

test_that("invers menolak matriks singular", {
  A <- matrix(c(1, 2, 2, 4), 2)
  expect_error(invers_matriks(A), "singular")
})

test_that("invers sama dengan solve() bawaan R pada matriks acak", {
  set.seed(2)
  for (n in 2:6) {
    A <- matrix(rnorm(n * n), n)
    expect_equal(invers_matriks(A), solve(A), tolerance = 1e-10)
  }
})

test_that("invers matriks bernilai kecil tetap dapat dihitung", {
  expect_equal(invers_matriks(diag(1e-9, 2)), diag(1e9, 2))
})

test_that("nama baris dan kolom invers mengikuti aturan transpos", {
  A <- matrix(c(2, 1, 3, 4), 2, byrow = TRUE,
              dimnames = list(c("p", "q"), c("x", "y")))
  hasil <- invers_matriks(A)
  expect_equal(rownames(hasil), c("x", "y"))
  expect_equal(colnames(hasil), c("p", "q"))
})

test_that("perkalian matriks menghasilkan nilai yang benar", {
  A <- matrix(c(1, 2, 3, 4), 2)
  B <- matrix(c(2, 0, 1, 2), 2)
  expect_equal(perkalian_matriks(A, B), A %*% B)
})

test_that("perkalian menolak dimensi yang tidak cocok", {
  A <- matrix(1:6, 2, 3)
  B <- matrix(1:4, 2, 2)
  expect_error(perkalian_matriks(A, B), "Jumlah kolom")
})

test_that("perkalian sama dengan %*% pada matriks tidak persegi", {
  set.seed(3)
  A <- matrix(rnorm(12), 3, 4)
  B <- matrix(rnorm(8), 4, 2)
  expect_equal(perkalian_matriks(A, B), A %*% B)
})

test_that("sistem linear diselesaikan dengan benar", {
  A <- matrix(c(2, 1, 3, 4), 2, byrow = TRUE)
  b <- c(5, 11)
  expect_equal(unname(sistem_linear(A, b)), c(1.8, 1.4), tolerance = 1e-8)
})

test_that("sistem linear menolak input tidak sesuai", {
  A <- diag(2)
  expect_error(sistem_linear(A, c(1, 2, 3)), "panjang")
  expect_error(sistem_linear(matrix(c(1, 2, 2, 4), 2), c(3, 6)), "solusi tunggal")
})

test_that("solusi sama dengan solve() bawaan R pada sistem acak", {
  set.seed(4)
  for (n in 2:6) {
    A <- matrix(rnorm(n * n), n)
    b <- rnorm(n)
    expect_equal(sistem_linear(A, b), solve(A, b), tolerance = 1e-10)
  }
})
