#' Constrained Weighted Least Squares (CWLS)
#'
#' @description
#' This function performs a Weighted Least Squares regression with optional sign 
#' constraints on the slope coefficients. It is useful for 
#' Return-Based Style Analysis (RBSA) where factor exposures are required 
#' to be non-negative or non-positive.
#'
#' @param y A numeric vector of the dependent variable.
#' @param X A numeric matrix or data.frame of independent variables.
#' @param w A numeric vector of non-negative weights for the observations.
#' @param slope_sign_constraint A numeric vector of length \code{ncol(X)}. 
#'    Use \code{1} for \eqn{\beta \ge 0}, \code{-1} for \eqn{\beta \le 0}, 
#'    and \code{0} for no constraint. The intercept (if included) is always unconstrained.
#' @param intercept Logical; if \code{TRUE} (default), an intercept term is added to \code{X}.
#'
#' @details
#' The function minimizes the weighted sum of squared residuals:
#' \deqn{\min_{\beta} \sum_{t=1}^{T} w_t (y_t - x_t^T \beta)^2}
#' subject to the sign constraints specified in \code{slope_sign_constraint}.
#'
#' If \code{intercept = TRUE}, an intercept column is prepended to the design matrix. 
#' The intercept is always unconstrained. If \code{intercept = FALSE}, the design matrix 
#' is used as supplied and constraints are applied to all columns as indexed.
#'
#' The optimization is solved via Quadratic Programming:
#' \deqn{\min_{\beta} \left( \frac{1}{2} \beta^T (X^T W X) \beta - (X^T W y)^T \beta \right)}
#' where \eqn{W} is a diagonal matrix of weights.
#'
#' @return A list containing:
#' \itemize{
#'    \item \code{coefficients}: Vector of estimated constrained coefficients.
#'    \item \code{fitted}: The fitted values (\eqn{\hat{y}}).
#'    \item \code{residuals}: The residuals (\eqn{y - \hat{y}}).
#'    \item \code{weighted_r_squared}: The weighted R-squared of the fit.
#'    \item \code{obj_value}: The value of the quadratic objective function at the solution.
#' }
#'
#' @author Pavlos Pantatosakis \email{pantatosakisp@@yahoo.com}, Georgios Skoulakis \email{georgios.skoulakis@@unipi.gr}
#'
#' @examples
#' # Simulate fund returns and 3 factor benchmarks
#' set.seed(123)
#' x_factors <- matrix(rnorm(300), ncol = 3)
#' colnames(x_factors) <- c("Market", "Value", "Size")
#' y_fund <- 0.5 * x_factors[,1] + 0.2 * x_factors[,2] + rnorm(100, 0, 0.1)
#' 
#' # Define weights (e.g., more weight on recent data)
#' obs_weights <- seq(0.1, 1, length.out = 100)
#' 
#' # Constraint: all slopes must be non-negative
#' constraints <- c(1, 1, 1)
#' 
#' fit <- solve_cwls(y_fund, x_factors, obs_weights, constraints)
#' print(fit$coefficients)
#' 
#' # Unconstrained slope signs reduces to base R lm().
#' fit_uncon <- solve_cwls(y_fund, x_factors, obs_weights, rep(0, 3))
#' all.equal(as.numeric(fit_uncon$coefficients), 
#'           as.numeric(coef(lm(y_fund ~ x_factors, weights = obs_weights))))
#'           
#'           
#' # Unconstrained slope signs with equal weights reduces to Ordinary Least Squares (OLS).
#' fit_ols <- solve_cwls(y_fund, x_factors, rep(1,100), rep(0,3))
#' fit_ols$coefficients
#' coef(lm(y_fund ~ x_factors))
#' 
#' @export
solve_cwls <- function(y, X, w, slope_sign_constraint, intercept = TRUE) {
  
  # --- Input Preparation ---
  X <- as.matrix(X)
  X_orig_cols <- ncol(X)
  y <- as.numeric(y)
  w <- as.numeric(w)
  
  if (anyNA(y) || anyNA(X) || anyNA(w)) stop("Inputs contain missing values (NA).")
  
  if (intercept) {
    X <- cbind(1, X)
    colnames(X)[1] <- "(Intercept)"
  }
  
  p <- ncol(X)
  n <- nrow(X)
  
  # --- Input Validation ---
  if (length(y) != n) stop("Length of 'y' must equal nrow(X).")
  if (length(w) != n) stop("'w' must be a numeric vector of length nrow(X).")
  if (any(w < 0)) stop("'w' must be non-negative.")
  
  if (length(slope_sign_constraint) != X_orig_cols) {
    stop(paste("'slope_sign_constraint' must have length", X_orig_cols))
  }
  if (!all(slope_sign_constraint %in% c(-1L, 0L, 1L))) {
    stop("'slope_sign_constraint' values must be -1, 0, or 1.")
  }
  
  # --- Quadratic Programming Setup ---
  Xw <- X * w
  H <- t(Xw) %*% X
  f <- as.numeric(t(Xw) %*% y)
  
  # Ridge Regularization for collinearity
  if (rcond(H) < 1e-10) {
    warning("'H' is near-singular; applying ridge regularization.")
    H <- H + 1e-8 * diag(p)
  }
  
  # --- Constraint Matrix Building ---
  A <- matrix(0, nrow = p, ncol = 0)
  bvec <- numeric(0)
  offset <- if (intercept) 1L else 0L
  
  for (j in seq_along(slope_sign_constraint)) {
    if (slope_sign_constraint[j] == 1L) {
      a <- rep(0, p); a[j + offset] <- 1
      A <- cbind(A, a); bvec <- c(bvec, 0)
    } else if (slope_sign_constraint[j] == -1L) {
      a <- rep(0, p); a[j + offset] <- -1
      A <- cbind(A, a); bvec <- c(bvec, 0)
    }
  }
  
  # --- Solve ---
  if (ncol(A) == 0) {
    # Unconstrained WLS solution
    beta <- solve(H, f)
    obj_val <- 0.5 * as.numeric(t(beta) %*% H %*% beta) - as.numeric(t(f) %*% beta)
  } else {
    # Constrained Quadratic Programming
    out <- quadprog::solve.QP(Dmat = H, dvec = f, Amat = A, bvec = bvec)
    beta <- out$solution
    obj_val <- out$value
  }
  
  names(beta) <- colnames(X)
  fitted <- as.numeric(X %*% beta)
  residuals <- y - fitted
  
  # --- weighted_r_squared ---
  ss_res <- sum(w * residuals^2)
  ss_tot <- sum(w * (y - weighted.mean(y, w))^2)
  r2 <- if (ss_tot > 0) 1 - ss_res / ss_tot else NA_real_
  
  return(list(
    coefficients = beta,
    fitted = fitted,
    residuals = residuals,
    weighted_r_squared = r2,
    obj_value = obj_val
  ))
}