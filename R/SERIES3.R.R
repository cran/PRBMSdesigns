#' Series 3 PRBMS Design
#'
#' @description
#' This function generates a new series of PRBMS designs using initial sequence q1: [1, v, 2, v-1, ..., v/2, v/2+1] with parameters (v, s = 2, m = (v - 2)/2, p = v),
#' and calculates the canonical efficiency factors.
#'
#' @param v Total number of products
#' @param verbose Logical; if TRUE, prints design layout and efficiency factors
#'
#' @return A list containing design and efficiency measures
#'
#' @examples
#' SERIES3(8, verbose = FALSE)
#'
#' @export
SERIES3 <- function(v, verbose = TRUE) {

  if (v %% 2 != 0) stop("v must be even")

  # ============================================================
  # 1. WILLIAM SQUARE
  # ============================================================

  construct_williams_square <- function(n) {
    square <- matrix(0, n, n)
    for (i in 1:n) {
      if (i %% 2 == 1) {
        start <- ((i - 1)/2 + 1) %% n
      } else {
        start <- (n - i/2 + 1) %% n
      }
      if (start == 0) start <- n

      row_vals <- (start:(start + n - 1)) %% n
      row_vals[row_vals == 0] <- n
      square[i, ] <- row_vals
    }
    square
  }

  ws <- construct_williams_square(v)

  # ============================================================
  # 2. DELETE ROWS
  # ============================================================

  a <- ws[-c(v/2, v), ]

  n_panel   <- v
  n_session <- 2
  periods_per_session <- rep(v/2 - 1, 2)
  n_rows <- nrow(a)
  n_obs  <- n_rows * n_panel

  # ============================================================
  # 3. BUILD c MATRIX
  # ============================================================

  b <- matrix(0, nrow = 2, ncol = v)
  cmat <- matrix(0, n_rows, v)

  k <- 2
  kk <- 1

  for (i in 1:n_session) {
    for (j in 1:(periods_per_session[i] - 1)) {
      cmat[k, ] <- a[kk, ]
      k <- k + 1
      kk <- kk + 1
    }
    k <- k + 1
    kk <- kk + 1
  }

  kk <- 1
  for (i in 1:nrow(cmat)) {
    if (all(cmat[i, ] == 0)) {
      cmat[i, ] <- b[kk, ]
      kk <- kk + 1
    }
  }

  # ============================================================
  # 4. DIRECT MATRIX
  # ============================================================

  trt <- matrix(0, n_obs, v)

  k <- 1
  for (i in 1:n_rows) {
    for (j in 1:n_panel) {
      trt[k, a[i, j]] <- 1
      k <- k + 1
    }
  }

  # ============================================================
  # 5. CARRYOVER MATRIX
  # ============================================================

  residual <- matrix(0, n_obs, v)

  k <- 1
  for (i in 1:n_rows) {
    for (j in 1:n_panel) {
      if (cmat[i, j] > 0) {
        residual[k, cmat[i, j]] <- 1
      }
      k <- k + 1
    }
  }

  residual <- residual[, colSums(residual) > 0]

  # ============================================================
  # 6. PERIOD
  # ============================================================

  period_mat <- matrix(0, n_obs, n_rows)

  r <- 1
  col <- 1

  for (s in 1:n_session) {
    for (p in 1:(v/2 - 1)) {
      for (j in 1:n_panel) {
        period_mat[r, col] <- 1
        r <- r + 1
      }
      col <- col + 1
    }
  }

  # ============================================================
  # 7. PANELIST
  # ============================================================

  panel <- matrix(0, n_obs, n_panel)

  k <- 1
  for (i in 1:n_rows) {
    for (j in 1:n_panel) {
      panel[k, j] <- 1
      k <- k + 1
    }
  }

  # ============================================================
  # 8. SESSION
  # ============================================================

  session_mat <- matrix(0, n_obs, n_session)

  k <- 1
  for (s in 1:n_session) {
    for (p in 1:(v/2 - 1)) {
      for (j in 1:n_panel) {
        session_mat[k, s] <- 1
        k <- k + 1
      }
    }
  }

  intercept <- matrix(1, n_obs, 1)

  # ============================================================
  # 9. C-MATRIX
  # ============================================================

  X1 <- cbind(trt, residual)
  X2 <- cbind(intercept, period_mat, panel, session_mat)

  Cjoint <- t(X1) %*% X1 -
    t(X1) %*% X2 %*%
    MASS::ginv(t(X2) %*% X2) %*%
    t(X2) %*% X1

  t_cols <- ncol(trt)
  r_cols <- ncol(residual)

  C11 <- Cjoint[1:t_cols, 1:t_cols]

  C22 <- Cjoint[
    (t_cols + 1):(t_cols + r_cols),
    (t_cols + 1):(t_cols + r_cols)
  ]

  C12 <- Cjoint[
    1:t_cols,
    (t_cols + 1):(t_cols + r_cols)
  ]

  C_direct <- C11 -
    C12 %*% MASS::ginv(C22) %*% t(C12)

  C_carry <- C22 -
    t(C12) %*% MASS::ginv(C11) %*% C12

  # ============================================================
  # PRINT DESIGN
  # ============================================================

  if (verbose) {

    cat("\nPRBMS Design:\n\n")

    cat(sprintf("%-16s %s\n", "", "Panelist"))

    cat(sprintf("%-8s %-8s", "Session", "Period"))
    for (j in 1:n_panel) {
      cat(sprintf("P%-4d", j))
    }
    cat("\n\n")

    to_roman <- function(num) {
      roman_map <- c(
        M = 1000, CM = 900, D = 500, CD = 400,
        C = 100, XC = 90, L = 50, XL = 40,
        X = 10, IX = 9, V = 5, IV = 4, I = 1
      )

      result <- ""

      for (sym in names(roman_map)) {
        while (num >= roman_map[sym]) {
          result <- paste0(result, sym)
          num <- num - roman_map[sym]
        }
      }

      return(result)
    }

    roman_periods <- sapply(1:100, to_roman)

    row_counter <- 1

    for (s in 1:n_session) {

      for (p in 1:(v/2 - 1)) {

        if (p == 1) {
          cat(sprintf("%-8s ", paste0("S", s)))
        } else {
          cat(sprintf("%-8s ", ""))
        }

        cat(sprintf("%-8s", roman_periods[row_counter]))

        for (j in 1:n_panel) {
          cat(sprintf("%-5d", a[row_counter, j]))
        }

        cat("\n")
        row_counter <- row_counter + 1
      }

      cat("\n")
    }
  }

  # ============================================================
  # EFFICIENCY FACTORS
  # ============================================================

  eig_d <- eigen(C_direct)$values
  eig_d <- eig_d[eig_d > 1e-7]

  rep_d <- t(trt) %*% trt
  eff_d <- length(eig_d) / sum(1/(eig_d / rep_d[1,1]))

  eig_r <- eigen(C_carry)$values
  eig_r <- eig_r[eig_r > 1e-7]

  rep_r <- t(residual) %*% residual
  eff_r <- length(eig_r) / sum(1/(eig_r / rep_r[1,1]))

  if (verbose) {
    cat("\nEfficiency Factors:\n\n")
    cat(sprintf("Direct effect: %.3f\n", eff_d))
    cat(sprintf("Carryover effect: %.3f\n", eff_r))
  }

  invisible(list(
    design = a,
    C_direct = C_direct,
    C_carry = C_carry,
    efficiency = c(
      Direct = eff_d,
      Carryover = eff_r
    )
  ))
}

