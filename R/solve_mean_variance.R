#' Mean-Variance Portfolio Optimization with Bound Constraints
#'
#' @description
#' Solves a mean-variance optimization problem to find the optimal risky asset
#' weights that maximize a quadratic utility function, subject to individual
#' asset bounds and risk-free asset allocation constraints. The risk-free asset
#' absorbs any wealth not invested in risky assets, with its weight determined
#' implicitly as the residual of the risky weights.
#'
#' @param mu A numeric vector of length \eqn{N} representing the expected
#'    \strong{excess returns} of the risky assets (i.e., simple returns minus the
#'    risk-free rate)
#' @param Sigma A symmetric positive definite \eqn{N \times N} numeric
#'    covariance matrix of the risky asset returns.
#' @param risky_lb A numeric vector of length \eqn{N} specifying the lower
#'    bounds for each risky asset weight. Set to 0 to disallow short selling.
#' @param risky_ub A numeric vector of length \eqn{N} specifying the upper
#'    bounds for each risky asset weight.
#' @param rf_lb A single numeric value specifying the minimum weight of the
#'    risk-free asset. Must satisfy \code{rf_lb <= rf_ub}.
#' @param rf_ub A single numeric value specifying the maximum weight of the
#'    risk-free asset.
#' @param risk_aversion A single positive numeric value representing the
#'    investor's risk aversion coefficient (\eqn{\gamma}). Default is 3.
#'
#' @details
#' \strong{Utility Function}
#'
#' The investor maximizes a mean-variance utility defined over the full
#' portfolio, including the risk-free asset. Let \eqn{w} be the
#' \eqn{N \times 1} vector of risky weights. The risk-free weight is the
#' implicit residual:
#' \deqn{w_{rf} = 1 - \mathbf{1}^\top w}
#'
#' The full portfolio utility is:
#' \deqn{U(w) = r_f \cdot (1 - \mathbf{1}^\top w) + w^\top \hat{\mu} - \frac{\gamma}{2} w^\top \hat{\Sigma} w}
#'
#' Expanding the risk-free term:
#' \deqn{U(w) = r_f + w^\top (\hat{\mu} - r_f \cdot \mathbf{1}) - \frac{\gamma}{2} w^\top \hat{\Sigma} w}
#'
#' Since \eqn{\hat{\mu}} is supplied as \strong{excess returns}
#' and \eqn{r_f} is a constant that does not affect the optimizer solution,
#' the effective objective passed to the solver is:
#' \deqn{\max_{w} \left\{ w^\top \hat{\mu} - \frac{\gamma}{2} w^\top \hat{\Sigma} w \right\}}
#'
#' \strong{QP Mapping}
#'
#' Internally, the problem is mapped to the \code{quadprog::solve.QP}
#' minimization framework:
#' \deqn{\min_{w} \left( \frac{1}{2} w^\top D w - d^\top w \right)}
#' where \eqn{D = \gamma \hat{\Sigma}} and \eqn{d = \hat{\mu}}.
#'
#' \strong{Constraints}
#' \itemize{
#'   \item \strong{Asset-specific bounds}:
#'     \deqn{lb_i \le w_i \le ub_i, \quad \forall i \in \{1, \dots, N\}}
#'   \item \strong{Risk-free lower bound}:
#'     \deqn{1 - \mathbf{1}^\top w \ge rf_{lb} \;\Longleftrightarrow\; -\mathbf{1}^\top w \ge rf_{lb} - 1}
#'   \item \strong{Risk-free upper bound}:
#'     \deqn{1 - \mathbf{1}^\top w \le rf_{ub} \;\Longleftrightarrow\; \mathbf{1}^\top w \ge 1 - rf_{ub}}
#' }
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{weights}: Full weight vector for all assets, including
#'     the risk-free asset.
#'   \item \code{risky_weights}: Vector of optimal risky asset weights
#'     \eqn{w^*}.
#'   \item \code{rf_weight}: Scalar weight allocated to the risk-free asset:
#'     \eqn{1 - \mathbf{1}^\top w^*}.
#'   \item \code{expected_return}: Expected \strong{excess} return of the
#'     risky portfolio \eqn{w^\top \hat{\mu}}.
#'   \item \code{variance}: Portfolio variance \eqn{w^\top \hat{\Sigma} w}.
#'   \item \code{volatility}: Portfolio volatility \eqn{\sqrt{w^\top \hat{\Sigma} w}}.
#' }
#'
#' @author Pavlos Pantatosakis \email{pantatosakisp@@yahoo.com}, Georgios Skoulakis \email{georgios.skoulakis@@unipi.gr} 
#'    
#' @examples
#' # 1. Define Inputs (3 Assets: Stocks, Bonds, Real Estate)
#' # Note: mu must be excess returns (raw return - rf), computed upstream
#' example_mu <- c(Stocks = 0.08, Bonds = 0.04, RealEstate = 0.06)
#'
#' example_Sigma <- matrix(c(0.040, 0.005, 0.015,
#'                    0.005, 0.010, 0.002,
#'                    0.015, 0.002, 0.025),
#'                nrow = 3, byrow = TRUE)
#' colnames(example_Sigma) <- rownames(example_Sigma) <- names(example_mu)
#'
#' # 2. Set Constraints
#' # No short-selling (lb = 0), max 60% in any single risky asset (ub = 0.6)
#' example_lb <- rep(0, 3)
#' example_ub <- rep(0.6, 3)
#'
#' # Risk-free asset must be between 10% and 30% of total wealth
#' example_rf_low  <- 0.10
#' example_rf_high <- 0.30
#'
#' # 3. Solve for gamma = 3
#' example_result <- solve_mean_variance(example_mu, 
#'                                       example_Sigma, 
#'                                       example_lb, 
#'                                       example_ub, 
#'                                       example_rf_low, 
#'                                       example_rf_high, 
#'                                       risk_aversion = 3)
#'
#' # 4. View Results
#' print(example_result$weights)
#' cat("Portfolio Volatility:", round(example_result$volatility, 4), "\n")
#'
#' @export
solve_mean_variance <- function(mu, Sigma, risky_lb, risky_ub, rf_lb, rf_ub, risk_aversion = 3) {
  
  # --- Input Validation ---
  N <- length(mu)
  
  if (anyNA(mu) || anyNA(Sigma) || anyNA(risky_lb) || anyNA(risky_ub) || 
      anyNA(rf_lb) || anyNA(rf_ub) || anyNA(risk_aversion)) {
    stop("Inputs contain missing values (NA).")
  }
  
  if (!is.numeric(mu) || N < 1)
    stop("'mu' must be a non-empty numeric vector of expected returns.")
  if (!is.matrix(Sigma) || !isTRUE(all.equal(Sigma, t(Sigma))) || nrow(Sigma) != N || !is.numeric(Sigma))
    stop("'Sigma' must be a symmetric numeric N x N matrix, where N = length(mu).")
  if (!is.numeric(risky_lb) || length(risky_lb) != N)
    stop("'risky_lb' must be a numeric vector of length N.")
  if (!is.numeric(risky_ub) || length(risky_ub) != N)
    stop("'risky_ub' must be a numeric vector of length N.")
  if (any(risky_lb > risky_ub))
    stop("'risky_lb' must be <= 'risky_ub' for all assets.")
  if (!is.numeric(rf_lb) || length(rf_lb) != 1)
    stop("'rf_lb' must be a single numeric value.")
  if (!is.numeric(rf_ub) || length(rf_ub) != 1)
    stop("'rf_ub' must be a single numeric value.")
  if (rf_lb > rf_ub)
    stop("'rf_lb' must be <= 'rf_ub'.")
  if (!is.numeric(risk_aversion) || length(risk_aversion) != 1 || risk_aversion <= 0)
    stop("'risk_aversion' must be a single positive numeric value.")
  
  # --- Feasibility Pre-check ---
  if (sum(risky_lb) > 1 - rf_lb + 1e-8)
    stop("Infeasible constraints: sum(risky_lb) exceeds capital available given 'rf_lb'.")
  if (sum(risky_ub) < 1 - rf_ub - 1e-8)
    stop("Infeasible constraints: sum(risky_ub) is too restrictive given 'rf_ub'.")
  
  # --- Positive Definiteness Check ---
  eig_vals <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  if (any(eig_vals <= 0))
    warning("'Sigma' is not positive definite. The solver may fail or produce unstable results.")
  
  # --- Ridge Regularization if Near-Singular ---
  if (rcond(Sigma) < 1e-10) {
    warning("'Sigma' is near-singular; applying ridge regularization (1e-8 * I) for numerical stability.")
    Sigma <- Sigma + 1e-8 * diag(N)
  }
  
  # --- QP Setup ---
  Dmat <- risk_aversion * Sigma
  dvec <- mu
  
  Amat_risky_lower <- diag(N)
  bvec_risky_lower <- risky_lb
  
  Amat_risky_upper <- -diag(N)
  bvec_risky_upper <- -risky_ub
  
  Amat_rf <- rbind(-rep(1, N), rep(1, N))
  bvec_rf <- c(rf_lb - 1, 1 - rf_ub)
  
  Amat <- t(rbind(Amat_risky_lower, Amat_risky_upper, Amat_rf))
  bvec <- c(bvec_risky_lower, bvec_risky_upper, bvec_rf)
  
  # --- Solve ---
  sol <- quadprog::solve.QP(Dmat = Dmat, dvec = dvec,
                            Amat = Amat, bvec = bvec,
                            meq = 0)$solution
  
  # --- Risk-Free Weight ---
  w_rf <- 1 - sum(sol)
  
  # --- Weights ---
  asset_names <- if (!is.null(names(mu))) names(mu) else paste0("Asset_", seq_len(N))
  names(sol) <- asset_names
  
  w_full <- c(sol, RiskFree = as.numeric(w_rf))
  
  # --- Portfolio Summary ---
  port_return <- as.numeric(t(sol) %*% mu)
  port_variance <- as.numeric(t(sol) %*% Sigma %*% sol)
  port_vol <- sqrt(port_variance)
  
  # --- Return ---
  return(list(
    weights = w_full,
    risky_weights = sol,
    rf_weight = as.numeric(w_rf),
    expected_return = port_return,
    variance = port_variance,
    volatility = port_vol
  ))
}