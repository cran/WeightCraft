#' Performance Measures for Portfolio Strategies
#'
#' @description
#' This function computes various performance measures for one or more return series.
#' It is designed for evaluating and comparing different investment 
#' strategies. 
#'
#' @param R A numeric matrix or data.frame with the returns of each strategy. Rows represent time periods, 
#' and columns represent different strategies or assets.
#' @param rf A numeric scalar or a vector representing the risk-free rate. 
#' If a vector, its length must match the number of rows in \code{R}.
#' @param risk_aversion A single positive numeric value representing the 
#' coefficient of risk aversion (\eqn{\gamma}). Default is 3.
#' @param FREQ The frequency of the data. Can be a character string: 
#' 'Annual', 'Monthly', 'Weekly', or 'Daily', or a numeric value 
#' (1 for Annual, 12 for Monthly, 52 for Weekly, and 252 for Daily). Default is 'Monthly'.
#'
#' @details
#' The function computes annualized metrics based on the specified frequency \eqn{f}. 
#' Let \eqn{r_t} be the return and \eqn{r_{f,t}} be the risk-free rate at time \eqn{t}. 
#' The performance measures are defined as follows:
#' 
#' \itemize{
#'    \item \strong{Certainty Equivalent Return (CER)}:
#'    \deqn{CER = f \times (\hat{\mu} - 0.5 \gamma \hat{\sigma}^2)}
#'    where \eqn{\hat{\mu}=\bar{r}= \frac{1}{T} \sum_{t=1}^{T} r_t} and \eqn{\hat{\sigma}^2=\frac{1}{T}\sum_{t=1}^{T} (r_t-\bar{r})^2}.
#'    
#'    \item \strong{Compound Annual Growth Rate (CAGR)}:
#'    \deqn{CAGR = \left( \prod_{t=1}^{T} (1 + r_t) \right)^{f/T} - 1}
#' 
#'    \item \strong{Risk Premium (Annualized Excess Returns)}:
#'    \deqn{Premium = f \times \frac{1}{T} \sum_{t=1}^{T} (r_t - r_{f,t})}
#' 
#'    \item \strong{Annualized Volatility}:
#'    \deqn{Volatility = \sqrt{f} \times \sqrt{\frac{1}{T} \sum_{t=1}^{T} (x_t - \bar{x})^2}}
#'    where \eqn{x_t = r_t - r_{f,t}}. 
#' 
#'    \item \strong{Sharpe Ratio}:
#'    \deqn{Sharpe = \frac{Premium}{Volatility}}
#' 
#'    \item \strong{Sortino Ratio}:
#'    \deqn{Sortino = \frac{Premium}{\sigma_{DS}}} 
#'    where \eqn{\sigma_{DS} = \sqrt{f \times \frac{1}{T}\sum_{t=1}^{T} \min(x_t, 0)^2}}.
#'      
#'    \item \strong{Maximum Drawdown (MaxDD)}: 
#'    \deqn{MaxDD = \left|  \min \left( \frac{W_t}{RMax_t} - 1 \right) \right|}
#'    where \eqn{W_t = \prod_{s=1}^{t}(1+r_s)} is the cumulative wealth series, and \eqn{RMax_t=\max\{W_1,\dots,W_t\}}.
#' 
#'    \item \strong{Terminal Wealth}:
#'    \deqn{Wealth = \prod_{t=1}^{T} (1 + r_t)}
#' }
#'
#' @return A data.frame where each row corresponds to a strategy.
#'    The columns CER, CAGR, Premium, Volatility, and MaxDD are returned as 
#'    percentages (multiplied by 100).
#'
#' @author Pavlos Pantatosakis \email{pantatosakisp@@yahoo.com}, Georgios Skoulakis \email{georgios.skoulakis@@unipi.gr}
#'
#' @examples
#' set.seed(123)
#' 
#' # Time-varying risk-free rate, monthly data, default risk aversion = 3
#' example1 <- matrix(rnorm(120, 0.01, 0.04), ncol = 2)
#' colnames(example1) <- c("Strategy_A", "Strategy_B")
#' rf_vec <- rnorm(60, 0.005, 0.001)
#' perf1 <- PerformanceMeasures(example1, rf = rf_vec, FREQ = "Monthly")
#' print(perf1)
#' 
#' # Constant risk-free rate, annual data, risk aversion = 4
#' example2 <- matrix(rnorm(100, 0.10, 0.15), ncol = 2)
#' colnames(example2) <- c("Strategy_C", "Strategy_D")
#' perf2 <- PerformanceMeasures(example2, rf = 0.02, risk_aversion = 4, FREQ = "Annual")
#' print(perf2)
#'
#' @export
PerformanceMeasures <- function(R, rf, risk_aversion = 3, FREQ = "Monthly") {
  
  # --- Input Validation & Setup ---
  if (!is.numeric(rf)) stop("'rf' must be numeric.")
  if (anyNA(rf)) stop("'rf' contains missing values.")
  R <- as.matrix(R)
  if (!is.numeric(R)) stop("'R' must be a numeric matrix or data.frame.")
  if (anyNA(R)) stop("'R' contains missing values.")
  if (nrow(R) < 2) stop("'R' must have at least 2 rows.")
  if (length(rf) > 1 && length(rf) != nrow(R)) stop("'rf' length must match nrow(R).")
  if (!is.numeric(risk_aversion) || length(risk_aversion) != 1 || risk_aversion <= 0) {
    stop("'risk_aversion' must be a single positive numeric value.")
  }
  
  # Names
  strat_names <- colnames(R)
  if (is.null(strat_names)) strat_names <- paste0("Strategy_", seq_len(ncol(R)))
  
  # --- Frequency Handling ---
  freq_map <- c(Annual = 1, Monthly = 12, Weekly = 52, Daily = 252)
  freq <- if (is.character(FREQ)) freq_map[[FREQ]] else FREQ
  if (is.null(freq) || is.na(freq)) stop("'FREQ' must be 'Annual', 'Monthly', 'Weekly', 'Daily', or a numeric value.")
  if (!is.numeric(freq) || freq <= 0) stop("'FREQ' must be a positive numeric value.")
  
  # --- Internal Helper Functions ---
  CER_func <- function(r, gamma) {
    mu <- mean(r)
    var_pop <- mean((r - mu)^2)
    freq * (mu - 0.5 * gamma * var_pop)
  }
  
  cagr_func <- function(x) (prod(1 + x))^(freq / length(x)) - 1
  
  excess_return_func <- function(x) mean(x - rf) * freq
  
  volatility_func <- function(x) {
    excess <- x - rf
    sqrt(mean((excess - mean(excess))^2)) * sqrt(freq)
  }
  
  sharpe_ratio_func <- function(x) excess_return_func(x) / volatility_func(x)
  
  sortino_ratio_func <- function(x) {
    excess <- x - rf
    downside_risk <- sqrt(mean(pmin(excess, 0)^2)) * sqrt(freq)
    if (downside_risk == 0) return(NA_real_)
    excess_return_func(x) / downside_risk
  }
  
  max_dd_func <- function(x) {
    wealth <- cumprod(1 + x)
    abs(min(wealth / cummax(wealth) - 1))
  }
  
  # --- Computation ---
  num_strats <- ncol(R)
  results <- lapply(seq_len(num_strats), function(i) {
    r_vec <- R[, i]
    data.frame(
      Strategy = strat_names[i],
      CER = CER_func(r_vec, risk_aversion),
      CAGR = cagr_func(r_vec),
      Premium = excess_return_func(r_vec),
      Volatility = volatility_func(r_vec),
      Sharpe = sharpe_ratio_func(r_vec),
      Sortino = sortino_ratio_func(r_vec),
      MaxDD = max_dd_func(r_vec),
      Wealth = prod(1 + r_vec),
      stringsAsFactors = FALSE
    )
  })
  
  raw <- do.call(rbind, results)
  
  # --- Formatting ---
  pct_cols <- c("CER", "CAGR", "Premium", "Volatility", "MaxDD")
  raw[pct_cols] <- lapply(raw[pct_cols], function(x) round(x * 100, 2))
  
  num_cols <- c("Sharpe", "Sortino", "Wealth")
  raw[num_cols] <- lapply(raw[num_cols], function(x) round(x, 2))
  
  return(raw)
}