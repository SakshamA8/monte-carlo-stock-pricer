library(tidyverse)
library(tidyquant)

# ---------- Functionified Monte Carlo helpers ----------

# get_price_history(ticker, from_date, to_date)
# Returns a tibble with columns date and adjusted (or close if adjusted not available).
get_price_history <- function(ticker, from_date = Sys.Date() - 365*3, to_date = Sys.Date()) {
  df <- tryCatch({
    tq_get(ticker, from = from_date, to = to_date)
  }, error = function(e) {
    stop(sprintf("Error fetching %s: %s", ticker, conditionMessage(e)))
  })
  if (!is.data.frame(df) || nrow(df) == 0) {
    return(tibble(date = as.Date(character(0)), adjusted = numeric(0)))
  }
  if ("adjusted" %in% names(df)) {
    out <- df %>% 
      select(date, adjusted) %>% 
      arrange(date)
  } else if ("close" %in% names(df)) {
    out <- df %>% 
      select(date, close) %>% 
      rename(adjusted = close) %>% 
      arrange(date)
  } else {
    # unexpected schema
    stop("Price source did not return 'adjusted' or 'close' column.")
  }
  out
}

# compute_log_returns(price_vector)
# Returns vector of log returns (length = length(price_vector) - 1).
compute_log_returns <- function(price_vec) {
  if (is.null(price_vec) || length(price_vec) < 2) return(numeric(0))
  # drop NA prices
  pv <- as.numeric(price_vec)
  ok <- !is.na(pv)
  if (sum(ok) < 2) return(numeric(0))
  pv <- pv[ok]
  diff(log(pv))
}

# estimate_gbm_params(log_returns, trading_days_per_year = 252, method = "arithmetic")
# Returns list(mu = daily drift parameter, sigma = daily volatility).
# method: "arithmetic" (convert from arithmetic mean), "geometric" (use log returns directly),
#         "zero" (assume zero drift/random walk)
estimate_gbm_params <- function(log_returns, trading_days_per_year = 252, 
                                method = "arithmetic") {
  if (length(log_returns) < 2 || all(is.na(log_returns))) {
    return(list(mu = NA_real_, 
                sigma = NA_real_, 
                method = method,
                trading_days = trading_days_per_year))
  }
  
  sigma_hat <- sd(log_returns, na.rm = TRUE)
  
  if (method == "geometric") {
    # Use historical log returns directly (biased low due to volatility drag)
    mu_hat <- mean(log_returns, na.rm = TRUE)
    
  } else if (method == "arithmetic") {
    # Convert arithmetic mean to drift parameter
    # Arithmetic mean ≈ exp(mu + 0.5*sigma^2) - 1 for small dt
    # For daily: mu = log(1 + arith_mean) - 0.5*sigma^2
    arith_mean <- mean(log_returns, na.rm = TRUE)
    mu_hat <- arith_mean + 0.5 * sigma_hat^2
    
  } else if (method == "zero") {
    # Random walk assumption (common for short-term simulations)
    mu_hat <- 0
    
  } else {
    stop("method must be 'arithmetic', 'geometric', or 'zero'")
  }
  
  return(list(mu = mu_hat, 
              sigma = sigma_hat,
              method = method,
              trading_days = trading_days_per_year))
}

# simulate_gbm_paths(S0, mu, sigma, years, trading_days, n_sims, seed = NULL)
# Vectorized GBM simulation. Returns a numeric matrix (rows = days+1, cols = n_sims).
simulate_gbm_paths <- function(S0,
                               mu,
                               sigma,
                               years = 1,
                               trading_days = 252,
                               n_sims = 1000,
                               seed = NULL) {
  
  if (!is.numeric(S0) || length(S0) != 1 || is.na(S0) || S0 <= 0) stop("S0 must be a positive scalar.")
  if (!is.numeric(mu) || !is.numeric(sigma)) stop("mu and sigma must be numeric.")
  if (is.na(mu) || is.na(sigma)) stop("mu or sigma is NA. Provide valid parameter estimates.")
  if (!is.numeric(years) || years <= 0) stop("years must be > 0.")
  if (!is.numeric(trading_days) || trading_days <= 0) stop("trading_days must be > 0.")
  if (!is.numeric(n_sims) || n_sims < 1) stop("n_sims must be >= 1.")
  if (!is.null(seed)) set.seed(seed)
  
  days <- ceiling(years * trading_days)
  days <- max(1, days)
  dt <- 1 / trading_days
  
  Z <- matrix(rnorm(days * n_sims), nrow = days, ncol = n_sims)
  
  drift_term <- (mu - 0.5 * sigma^2) * dt
  diffusion_term <- sigma * sqrt(dt) * Z
  increments <- drift_term + diffusion_term
  
  log_paths <- apply(increments, 2, cumsum)
  log_paths <- sweep(log_paths, 2, log(S0), "+")
  
  price_paths <- exp(log_paths)
  price_mat <- rbind(rep(S0, n_sims), price_paths)
  
  # RETURN numeric matrix ONLY
  return(price_mat)
}


# simulate_single_path(S0, mu, sigma, years, trading_days)
# Returns a numeric vector of length days+1 of a single simulated path.
simulate_single_path <- function(S0, mu, sigma, years = 1, 
                                 trading_days = 252, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  days <- ceiling(years * trading_days)
  dt <- 1 / trading_days
  Z <- rnorm(days)
  increments <- (mu - 0.5 * sigma^2) * dt + sigma * sqrt(dt) * Z
  log_path <- cumsum(increments) + log(S0)
  c(S0, exp(log_path))
}

# summarize_simulation(price_mat)
# Expects a numeric matrix (rows = days+1, cols = n_sims). Returns summary tibble for ending prices.
summarize_simulation <- function(price_mat) {
  if (!is.matrix(price_mat)) stop("price_mat must be a matrix")
  
  last_prices <- price_mat[nrow(price_mat), ]
  
  tibble(
    mean = mean(last_prices, na.rm = TRUE),
    median = median(last_prices),
    sd = sd(last_prices),
    q10 = quantile(last_prices, 0.10),
    q25 = quantile(last_prices, 0.25),
    q75 = quantile(last_prices, 0.75),
    q90 = quantile(last_prices, 0.90)
  )
}

# ---------- Example usage (uncomment to run) ----------
# hist <- get_price_history("NVDA", from_date = as.Date("2022-01-01"))
# prices <- hist$adjusted
# lr <- compute_log_returns(prices)
# params <- estimate_gbm_params(lr, trading_days_per_year = 252)
# sim <- simulate_gbm_paths(S0 = tail(prices, 1), mu = params$mu, sigma = params$sigma,
#                           years = 10, trading_days = 252, n_sims = 2000)
# summarize_simulation(sim)