#' Exponentially Weighted Moving Average
#'
#' @description
#' This function calculates an exponentially weighted moving average vector, and an exponentially weighted moving covariance matrix
#' for a given numeric matrix or data.frame. It is designed for applications where recent observations receive higher weights than past ones.
#'
#' @param x A numeric matrix or data.frame. Rows represent time periods, columns represent variables.
#' @param lambda A single numeric value in the interval (0, 1] representing the decay factor.
#'    When lambda = 1, all observations receive equal weight.    
#' @param center Logical; if \code{TRUE} (default), the weighted mean is subtracted from
#'    the observations before computing the covariance matrix. If \code{FALSE}, the covariance
#'    matrix is computed around zero.
#'
#' @details
#' The weight for each time \eqn{t} is calculated as:
#' \deqn{w_t = \frac{1 - \lambda}{1 - \lambda^T} \lambda^{T-t}}
#' When \code{lambda = 1}, all weights equal \eqn{1/T} and the function returns the
#' equal-weighted mean and covariance.
#' The weighted mean vector \eqn{\hat{\mu}^w} is:
#' \deqn{\hat{\mu}^w = \sum_{t=1}^{T} w_t x_t}
#' When \code{center = FALSE}, \eqn{\hat{\mu}^w} is set to zero and the covariance matrix
#' is computed around zero instead.
#'
#' The weighted covariance matrix \eqn{\hat{\Sigma}} is:
#' \deqn{\hat{\Sigma} = \sum_{t=1}^{T} w_t (x_t - \hat{\mu}^w)(x_t - \hat{\mu}^w)'}
#'
#'
#' @return A list with three elements:
#' \itemize{
#'   \item \code{weights}: A numeric vector of length \eqn{T} containing the exponential weights,
#'      ordered from oldest (smallest weight) to most recent (largest weight). \eqn{\sum_{t=1}^{T}w_t=1}
#'   \item \code{EWMA_mu}: A numeric vector of length \eqn{p} containing the weighted mean of
#'      each column of \code{x}. If \code{center = FALSE}, this is a zero vector.
#'   \item \code{EWMA_sigma}: A \eqn{p \times p} numeric matrix containing the weighted
#'      covariance matrix.
#' }
#'
#' @author Pavlos Pantatosakis \email{pantatosakisp@@yahoo.com}, Georgios Skoulakis \email{georgios.skoulakis@@unipi.gr}
#'
#' @references
#' J.P.Morgan/Reuters (Longerstaey, J., & Spencer, M., 1996). Riskmetrics—Technical Document.
#'
#' Pafka, S., Potters, M., & Kondor, I. (2004). Exponential weighting and random-matrix-theory-based
#' filtering of financial covariance matrices for portfolio optimization. arXiv preprint cond-mat/0402573.
#'
#' @examples
#' y <- matrix(rnorm(600, 0, 1), ncol = 3)
#' colnames(y) <- c("X1", "X2", "X3")
#' example1 <- EWMA(y, 0.97)
#' print(example1$EWMA_mu) # Weighted Mean
#' print(example1$EWMA_sigma) # Weighted Covariance Matrix
#'
#' # Weights sum to 1 and decrease exponentially over time.
#' sum(example1$weights) ; ts.plot(example1$weights)
#'
#' #Equal Weight
#' example2 <- EWMA(y, 1)
#' print(example2$EWMA_mu) # Mean 
#' print(example2$EWMA_sigma) # Covariance Matrix
#'
#' sum(example2$weights) ; ts.plot(example2$weights)
#' 
#' @export
EWMA <- function(x, lambda, center = TRUE) {
  x <- as.matrix(x)
  if (!is.numeric(lambda) || length(lambda) != 1 || lambda <= 0 || lambda > 1) stop("'lambda' must be a single numeric value in (0, 1].")
  if (nrow(x) < 2) stop("'x' must have at least 2 rows.")
  if (anyNA(x)) stop("'x' contains missing values.")
  
  T_length <- nrow(x)
  p <- ncol(x)
  
  # lambda = 1: equal weights (no decay)
  if (lambda == 1) {
    x_mean <- if (center) colMeans(x) else rep(0, p)
    if (center) {
      x_centered <- sweep(x, 2, x_mean, "-")
      cov_matrix <- crossprod(x_centered) / T_length
    } else {
      cov_matrix <- t(x) %*% x / T_length
    }
    return(list(weights = rep(1 / T_length, T_length), EWMA_mu = x_mean, EWMA_sigma = cov_matrix))
  }
  
  # Weights calculation
  w <- ((1 - lambda) / (1 - lambda^T_length)) * lambda^(T_length - (1:T_length))
  # Weighted Mean
  x_mean <- if (center) as.vector(t(w) %*% x) else rep(0, p)
  # Covariance Matrix calculation
  demeaned <- if (center) sweep(x, 2, x_mean, "-") else x
  weighted_demeaned <- sweep(demeaned, 1, sqrt(w), "*")
  cov_matrix <- t(weighted_demeaned) %*% weighted_demeaned
  colnames(cov_matrix) <- rownames(cov_matrix) <- colnames(x)
  
  return(list(weights = w, EWMA_mu = x_mean, EWMA_sigma = cov_matrix))
}