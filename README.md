# aljabarR

**Komputasi Aljabar Linear Menggunakan R**

Package `aljabarR` menyediakan fungsi untuk melakukan beberapa operasi dasar
aljabar linear secara komputasional, yaitu menghitung determinan, invers
matriks, perkalian matriks, dan menyelesaikan sistem persamaan linear.

## Instalasi

Dari GitHub:

```r
# install.packages("remotes")
remotes::install_github("Okwid/aljabarR")
```

Jika folder package sudah tersedia di komputer, package dapat di-install
melalui RStudio dengan memilih **Build > Install** pada project package.
Alternatifnya, dari file tarball:

```r
install.packages("aljabarR_1.0.0.tar.gz", repos = NULL, type = "source")
```

Kemudian panggil package:

```r
library(aljabarR)
```

## Fungsi yang tersedia

| Fungsi | Kegunaan |
|---|---|
| `determinan(A)` | Menghitung determinan matriks persegi dengan eliminasi Gauss |
| `invers_matriks(A)` | Menghitung invers matriks dengan Gauss-Jordan |
| `perkalian_matriks(A, B)` | Mengalikan dua matriks |
| `sistem_linear(A, b)` | Menyelesaikan sistem `A x = b` dengan eliminasi Gauss |

## Contoh penggunaan

```r
library(aljabarR)

A <- matrix(c(2, 1,
              3, 4), nrow = 2, byrow = TRUE)

B <- matrix(c(1, 2,
              3, 1), nrow = 2, byrow = TRUE)

determinan(A)
invers_matriks(A)
perkalian_matriks(A, B)
sistem_linear(A, c(5, 11))
```

## Catatan

- `determinan()` dan `invers_matriks()` memerlukan matriks persegi.
- `invers_matriks()` hanya dapat digunakan pada matriks yang tidak singular.
- Perkalian matriks mensyaratkan jumlah kolom matriks pertama sama dengan
  jumlah baris matriks kedua.
- `sistem_linear()` ditujukan untuk sistem persegi yang mempunyai solusi tunggal.
- Argumen `tol` mengatur toleransi numerik pada fungsi yang menggunakan
  eliminasi matriks.

## Pengujian

Hasil setiap fungsi diuji dengan `testthat` dan dibandingkan dengan fungsi
bawaan R (`det()`, `solve()`, dan `%*%`) pada matriks acak:

```r
devtools::test()
```

## Pengembang

Dwi Oktarini, Oktafiani Widya, dan Ayu Tias Aulia Rahman
