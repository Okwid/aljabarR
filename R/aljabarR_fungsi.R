# =====================================================================
#  aljabarR_fungsi.R
#  Kode fungsi package aljabarR (komputasi aljabar linear)
#  Penulis: Dwi Oktarini, Oktafiani Widya, dan Ayu Tias Aulia Rahman
#
#  File ini dimasukkan ke package lewat tombol "Add..." saat membuat
#  project R Package di RStudio (Step 6 modul).
# =====================================================================

#' aljabarR: Komputasi Aljabar Linear Menggunakan R
#'
#' Kumpulan fungsi untuk menghitung determinan, invers matriks,
#' perkalian matriks, dan penyelesaian sistem persamaan linear.
#'
#' @keywords internal
"_PACKAGE"

# Validasi matriks numerik yang digunakan oleh fungsi-fungsi package.
.validasi_matriks <- function(x, nama = "x", harus_persegi = FALSE) {
  if (is.null(dim(x)) || length(dim(x)) != 2L) {
    stop(sprintf("'%s' harus berupa matriks dua dimensi.", nama), call. = FALSE)
  }
  if (!is.numeric(x)) {
    stop(sprintf("'%s' harus berisi nilai numerik.", nama), call. = FALSE)
  }
  x <- as.matrix(x)
  if (nrow(x) < 1L || ncol(x) < 1L) {
    stop(sprintf("'%s' tidak boleh berupa matriks kosong.", nama), call. = FALSE)
  }
  if (any(!is.finite(x))) {
    stop(sprintf("'%s' tidak boleh mengandung NA, NaN, atau Inf.", nama), call. = FALSE)
  }
  if (harus_persegi && nrow(x) != ncol(x)) {
    stop(sprintf("'%s' harus berupa matriks persegi.", nama), call. = FALSE)
  }
  x
}

.validasi_toleransi <- function(tol) {
  if (!is.numeric(tol) || length(tol) != 1L || is.na(tol) ||
      !is.finite(tol) || tol <= 0) {
    stop("'tol' harus berupa satu bilangan numerik positif.", call. = FALSE)
  }
  as.numeric(tol)
}

# Memilih baris pivot dengan nilai absolut terbesar pada kolom aktif.
.pilih_pivot <- function(A, kolom, baris_awal) {
  indeks <- which.max(abs(A[baris_awal:nrow(A), kolom])) + baris_awal - 1L
  indeks
}

#' Menghitung determinan matriks persegi
#'
#' Menghitung determinan menggunakan eliminasi Gauss dengan pivoting parsial.
#'
#' @param A Matriks numerik persegi.
#' @param tol Toleransi numerik untuk mendeteksi pivot mendekati nol.
#'
#' @return Satu bilangan numerik, yaitu determinan matriks.
#' @examples
#' A <- matrix(c(2, 1, 3, 4), nrow = 2, byrow = TRUE)
#' determinan(A)
#' @export
determinan <- function(A, tol = sqrt(.Machine$double.eps)) {
  A <- .validasi_matriks(A, "A", harus_persegi = TRUE)
  tol <- .validasi_toleransi(tol)
  n <- nrow(A)

  if (n == 1L) return(as.numeric(A[1, 1]))

  skala <- max(abs(A))  # toleransi relatif terhadap besar elemen matriks
  hasil <- 1
  tanda <- 1

  for (k in seq_len(n - 1L)) {
    pivot <- .pilih_pivot(A, k, k)

    if (abs(A[pivot, k]) <= tol * skala) {
      return(0)
    }

    if (pivot != k) {
      sementara <- A[k, ]
      A[k, ] <- A[pivot, ]
      A[pivot, ] <- sementara
      tanda <- -tanda
    }

    nilai_pivot <- A[k, k]
    hasil <- hasil * nilai_pivot

    for (i in (k + 1L):n) {
      faktor <- A[i, k] / nilai_pivot
      A[i, k:n] <- A[i, k:n] - faktor * A[k, k:n]
    }
  }

  pivot_akhir <- A[n, n]
  if (abs(pivot_akhir) <= tol * skala) return(0)

  as.numeric(tanda * hasil * pivot_akhir)
}

#' Menghitung invers matriks
#'
#' Menghitung invers matriks persegi menggunakan metode Gauss-Jordan
#' dengan pivoting parsial.
#'
#' @param A Matriks numerik persegi dan tidak singular.
#' @param tol Toleransi numerik untuk mendeteksi matriks singular.
#'
#' @return Matriks invers dengan dimensi yang sama seperti \code{A}. Nama
#'   baris hasil mengikuti nama kolom \code{A} dan sebaliknya.
#' @examples
#' A <- matrix(c(2, 1, 3, 4), nrow = 2, byrow = TRUE)
#' invers_matriks(A)
#' @export
invers_matriks <- function(A, tol = sqrt(.Machine$double.eps)) {
  A <- .validasi_matriks(A, "A", harus_persegi = TRUE)
  tol <- .validasi_toleransi(tol)
  n <- nrow(A)
  skala <- max(abs(A))  # toleransi relatif terhadap besar elemen matriks
  gabung <- cbind(A, diag(n))

  for (k in seq_len(n)) {
    pivot <- .pilih_pivot(gabung[, seq_len(n), drop = FALSE], k, k)

    if (abs(gabung[pivot, k]) <= tol * skala) {
      stop("Matriks singular atau hampir singular sehingga tidak memiliki invers numerik.", call. = FALSE)
    }

    if (pivot != k) {
      sementara <- gabung[k, ]
      gabung[k, ] <- gabung[pivot, ]
      gabung[pivot, ] <- sementara
    }

    gabung[k, ] <- gabung[k, ] / gabung[k, k]

    for (i in seq_len(n)) {
      if (i != k) {
        faktor <- gabung[i, k]
        gabung[i, ] <- gabung[i, ] - faktor * gabung[k, ]
      }
    }
  }

  hasil <- gabung[, (n + 1L):(2L * n), drop = FALSE]
  # Baris invers mengikuti kolom A, kolom invers mengikuti baris A
  if (!is.null(colnames(A)) || !is.null(rownames(A))) {
    dimnames(hasil) <- list(colnames(A), rownames(A))
  } else {
    dimnames(hasil) <- NULL
  }
  hasil
}

#' Mengalikan dua matriks
#'
#' Melakukan perkalian matriks menggunakan perulangan komputasional.
#'
#' @param A Matriks numerik pertama.
#' @param B Matriks numerik kedua. Jumlah baris \code{B} harus sama dengan
#'   jumlah kolom \code{A}.
#'
#' @return Matriks hasil perkalian \code{A} dan \code{B}.
#' @examples
#' A <- matrix(c(1, 2, 3, 4), nrow = 2)
#' B <- matrix(c(2, 0, 1, 2), nrow = 2)
#' perkalian_matriks(A, B)
#' @export
perkalian_matriks <- function(A, B) {
  A <- .validasi_matriks(A, "A")
  B <- .validasi_matriks(B, "B")

  if (ncol(A) != nrow(B)) {
    stop("Jumlah kolom A harus sama dengan jumlah baris B.", call. = FALSE)
  }

  hasil <- matrix(0, nrow = nrow(A), ncol = ncol(B))

  for (i in seq_len(nrow(A))) {
    for (j in seq_len(ncol(B))) {
      total <- 0
      for (k in seq_len(ncol(A))) {
        total <- total + A[i, k] * B[k, j]
      }
      hasil[i, j] <- total
    }
  }

  if (!is.null(rownames(A)) || !is.null(colnames(B))) {
    dimnames(hasil) <- list(rownames(A), colnames(B))
  }
  hasil
}

#' Menyelesaikan sistem persamaan linear
#'
#' Menyelesaikan sistem \code{A x = b} menggunakan eliminasi Gauss dan
#' substitusi balik. Fungsi ini ditujukan untuk sistem persegi yang memiliki
#' solusi tunggal.
#'
#' @param A Matriks koefisien numerik persegi.
#' @param b Vektor numerik ruas kanan dengan panjang sama dengan jumlah baris A.
#' @param tol Toleransi numerik untuk mendeteksi pivot mendekati nol.
#'
#' @return Vektor numerik berisi solusi untuk setiap variabel.
#' @examples
#' A <- matrix(c(2, 1, 3, 4), nrow = 2, byrow = TRUE)
#' b <- c(5, 11)
#' sistem_linear(A, b)
#' @export
sistem_linear <- function(A, b, tol = sqrt(.Machine$double.eps)) {
  A <- .validasi_matriks(A, "A", harus_persegi = TRUE)
  tol <- .validasi_toleransi(tol)
  n <- nrow(A)

  if (!is.numeric(b) || !is.null(dim(b)) || length(b) != n ||
      any(!is.finite(b))) {
    stop("'b' harus berupa vektor numerik finite dengan panjang sama dengan jumlah baris A.", call. = FALSE)
  }

  b <- as.numeric(b)
  skala <- max(abs(A))  # toleransi relatif terhadap besar elemen matriks
  aug <- cbind(A, b)

  # Eliminasi maju
  for (k in seq_len(n - 1L)) {
    pivot <- .pilih_pivot(aug[, seq_len(n), drop = FALSE], k, k)

    if (abs(aug[pivot, k]) <= tol * skala) {
      stop("Sistem tidak memiliki solusi tunggal (matriks koefisien singular atau hampir singular).", call. = FALSE)
    }

    if (pivot != k) {
      sementara <- aug[k, ]
      aug[k, ] <- aug[pivot, ]
      aug[pivot, ] <- sementara
    }

    for (i in (k + 1L):n) {
      faktor <- aug[i, k] / aug[k, k]
      aug[i, k:(n + 1L)] <- aug[i, k:(n + 1L)] -
        faktor * aug[k, k:(n + 1L)]
    }
  }

  if (abs(aug[n, n]) <= tol * skala) {
    stop("Sistem tidak memiliki solusi tunggal (matriks koefisien singular atau hampir singular).", call. = FALSE)
  }

  # Substitusi balik
  x <- numeric(n)
  for (i in n:1L) {
    if (i == n) {
      jumlah <- 0
    } else {
      jumlah <- sum(aug[i, (i + 1L):n] * x[(i + 1L):n])
    }
    x[i] <- (aug[i, n + 1L] - jumlah) / aug[i, i]
  }

  names(x) <- colnames(A)
  x
}
