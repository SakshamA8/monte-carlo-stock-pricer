library(tidyverse)
library(tidyquant)
library(shiny)
library(DT)
source("functions.R")


# ---------- UI: Monte Carlo Stock Simulator ----------
ui <- fluidPage(
  titlePanel("Monte Carlo Stock Price Simulator"),
  
  sidebarLayout(
    sidebarPanel(
      # --- Data & Ticker ---
      textInput("ticker", "Ticker (symbol)", value = "MSFT"),
      helpText("Enter a valid ticker (e.g., NVDA, MSFT, SPY)."),
      
      # --- Historical window ---
      sliderInput(
        "hist_years", "Historical window (years)",
        min = 1, max = 15, value = 5, step = 1
      ),
      
      # --- Forecast horizon ---
      sliderInput(
        "forecast_years", "Forecast horizon (years)",
        min = 0.5, max = 25, value = 10, step = 0.5
      ),
      
      
      # --- Simulation controls ---
      numericInput("n_sims", "Number of simulations", value = 2000, min = 100, max = 50000, step = 100),
      numericInput("show_paths", "Number of paths to draw (fan chart)", value = 75, min = 1, max = 1000, step = 1),
      numericInput("trading_days", "Trading days per year", value = 252, min = 1, max = 365),
      
      # --- Seed / the run button ---
      numericInput("seed", "Random seed (0 = none)", value = 0, min = 0),
      actionButton("run", "Run simulation", class = "btn-primary"),
      
      hr(),
      helpText("Tip: click 'Run simulation' after changing inputs. Large n_sims can be slow.")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Fan chart",
                 br(),
                 plotOutput("fan_plot", height = "520px"),
                 verbatimTextOutput("fan_caption")
        ),
        tabPanel("Ending distribution",
                 br(),
                 plotOutput("hist_plot", height = "420px"),
                 fluidRow(
                   column(6, verbatimTextOutput("dist_stats")),
                   column(6, tableOutput("quantile_table"))
                 )
        ),
        tabPanel("Confidence Intervals",
                 br(),
                 fluidRow(
                   column(4,
                          sliderInput("ci_alpha", "Confidence Level (%)",
                                      min = 50, max = 99, value = 95, step = 1),
                          sliderInput("ci_year", "Forecast Year",
                                      min = 1, max = 25, value = 5, step = 1)
                   ),
                   column(8,
                          plotOutput("ci_plot", height = "400px")
                   )
                 ),
                 br(),
                 verbatimTextOutput("ci_text"),
                 br(),
                 h4("Confidence Intervals by Year"),
                 tableOutput("ci_table")
        ),
        tabPanel("Summary",
                 br(),
                 verbatimTextOutput("summary_text"),
                 br(),
                 verbatimTextOutput("params_text")
        ),
        tabPanel("Sample Matrix",
                 br(),
                 dataTableOutput("sample_table")
        ),
        tabPanel(
          "MLE of log-returns (with multivariate NR)",
          br(),
          plotOutput("logreturndens"),
          verbatimTextOutput("logreturnMLEcode"),
          withMathJax(),
          uiOutput("logreturnMLEmath", height = "520px")
        )
        
      )
    )
  )
)

server <- function(input, output, session) {
  
  # --------------------------
  # Reactive: fetch historical data
  # --------------------------
  hist_data <- eventReactive(input$run, {
    req(input$ticker)
    from_date <- Sys.Date() - years(input$hist_years)
    
    tryCatch({
      df <- tq_get(input$ticker, from = from_date, to = Sys.Date())
      if ("adjusted" %in% names(df)) {
        df <- df %>% select(date, adjusted)
      } else if ("close" %in% names(df)) {
        df <- df %>% select(date, close) %>% rename(adjusted = close)
      }
      df
    }, error = function(e) {
      showNotification(paste("Error fetching ticker:", e$message), type = "error")
      return(NULL)
    })
  })
  
  # --------------------------
  # Reactive: compute mu, sigma
  # --------------------------
  params <- reactive({
    df <- hist_data()
    req(df)
    
    prices <- df$adjusted
    log_returns <- diff(log(prices))
    
    # Use arithmetic method to correct for volatility drag
    param_list <- estimate_gbm_params(log_returns, 
                                      trading_days_per_year = input$trading_days,
                                      method = "arithmetic")
    
    list(S0 = tail(prices, 1),
         mu = param_list$mu,
         sigma = param_list$sigma,
         n_days = ceiling(input$forecast_years * input$trading_days))
  })
  
  # --------------------------
  # Reactive: Monte Carlo simulation
  # --------------------------
  mc_sim <- eventReactive(input$run, {
    p <- params()
    req(p)
    
    seed <- if(input$seed > 0) input$seed else NULL
    
    # call function from functions.R
    price_mat <- simulate_gbm_paths(
      S0 = p$S0,
      mu = p$mu,
      sigma = p$sigma,
      years = input$forecast_years,
      trading_days = input$trading_days,
      n_sims = input$n_sims,
      seed = seed
    )
    
    price_mat
  })
  
  # --------------------------
  # Fan chart
  # --------------------------
  output$fan_plot <- renderPlot({
    mat <- mc_sim()
    req(mat)
    
    paths_to_plot <- min(input$show_paths, ncol(mat))
    mat_subset <- mat[, 1:paths_to_plot, drop = FALSE]
    
    mat_df <- as.data.frame(mat_subset)
    mat_df$day <- 0:(nrow(mat_df)-1)
    mat_long <- mat_df %>%
      pivot_longer(cols = -day, names_to = "sim", values_to = "price") %>%
      mutate(sim = as.numeric(gsub("V","", sim)))
    
    
    ggplot(mat_long, aes(x = day, y = price, group = sim)) +
      geom_line(alpha = 0.3, color = "steelblue") +
      labs(title = paste("Monte Carlo Fan Chart:", input$ticker),
           x = "Day", y = "Price ($)") +
      theme_minimal() +
      theme(plot.title = element_text(face = "bold"))
  })
  
  output$fan_caption <- renderText({
    p <- params()
    req(p)
    paste0("S0 = $", round(p$S0, 2),
           " | μ (annual) = ", round(p$mu * 252, 3),
           " | σ (annual) = ", round(p$sigma * sqrt(252), 3))
  })
  
  # --------------------------
  # Ending distribution histogram
  # --------------------------
  output$hist_plot <- renderPlot({
    mat <- mc_sim()
    req(mat)
    
    ending_prices <- as.numeric(mat[nrow(mat), ])
    ggplot(data.frame(price = ending_prices), aes(x = price)) +
      geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7, color = "white") +
      labs(title = paste("Ending Price Distribution:", input$ticker),
           x = "Price ($)", y = "Frequency") +
      theme_minimal() +
      theme(plot.title = element_text(face = "bold"))
  })
  
  output$dist_stats <- renderPrint({
    mat <- mc_sim()
    req(mat)
    ending <- mat[nrow(mat), ]
    cat("Summary Statistics:\n")
    cat("-------------------\n")
    print(summary(ending))
  })
  
  output$quantile_table <- renderTable({
    mat <- mc_sim()
    req(mat)
    ending <- mat[nrow(mat), ]
    quantiles <- quantile(ending, probs = seq(0, 1, 0.1))
    data.frame(Quantile = names(quantiles), Price = round(quantiles, 2))
  })
  
  # --------------------------
  # Confidence Intervals
  # --------------------------
  
  # Update ci_year slider max when simulation runs
  observe({
    req(input$run)
    updateSliderInput(session, "ci_year", 
                      max = input$forecast_years,
                      value = min(input$ci_year, input$forecast_years))
  })
  
  output$ci_plot <- renderPlot({
    mat <- mc_sim()
    req(mat, input$ci_alpha, input$ci_year)
    
    # Get the row index for the selected year
    days_per_year <- input$trading_days
    target_day <- round(input$ci_year * days_per_year)
    target_day <- min(target_day, nrow(mat) - 1)
    
    # Get prices at target day
    prices_at_day <- mat[target_day + 1, ]
    
    # Calculate confidence interval
    alpha <- (100 - input$ci_alpha) / 100
    lower <- quantile(prices_at_day, alpha/2)
    upper <- quantile(prices_at_day, 1 - alpha/2)
    median_price <- median(prices_at_day)
    
    # Create histogram with CI
    ggplot(data.frame(price = prices_at_day), aes(x = price)) +
      geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7, color = "white") +
      geom_vline(xintercept = lower, color = "red", linewidth = 1, linetype = "dashed") +
      geom_vline(xintercept = upper, color = "red", linewidth = 1, linetype = "dashed") +
      geom_vline(xintercept = median_price, color = "darkgreen", linewidth = 1) +
      annotate("text", x = lower, y = Inf, 
               label = paste0("Lower: $", round(lower, 2)), 
               vjust = 2, hjust = -0.1, color = "red", size = 4) +
      annotate("text", x = upper, y = Inf, 
               label = paste0("Upper: $", round(upper, 2)), 
               vjust = 4, hjust = 1.1, color = "red", size = 4) +
      annotate("text", x = median_price, y = Inf, 
               label = paste0("Median: $", round(median_price, 2)), 
               vjust = 6, hjust = 0.5, color = "darkgreen", size = 4) +
      labs(title = paste0(input$ci_alpha, "% Confidence Interval at Year ", input$ci_year),
           x = "Price ($)", y = "Frequency") +
      theme_minimal() +
      theme(plot.title = element_text(face = "bold"))
  })

  
  output$logreturnMLEmath <- renderUI({
    hist_data()
    withMathJax(
      HTML(
        "
        $$X \\sim \\text{Gamma}(r,\\lambda) $$
$$ f_X(x) = e^{-\\lambda x} \\frac{(\\lambda x)^{r-1}}{(r-1)!}\\lambda $$
$$ L = \\prod_{i=1}^n \\left[ e^{-\\lambda x_i} \\frac{(\\lambda x_i)^{r-1}}{(r-1)!}\\lambda \\right] $$
$$ \\log L = \\log\\left(\\prod_{i=1}^n \\left[ e^{-\\lambda x_i} \\frac{(\\lambda x_i)^{r-1}}{(r-1)!}\\lambda \\right]\\right) $$
$$ \\log(ABC) = \\log A + \\log B + \\log C$$
$$ \\log L = \\sum_{i = 1}^n \\log \\left[ e^{-\\lambda x_i} \\frac{(\\lambda x_i)^{r-1}}{(r-1)!}\\lambda \\right] = \\sum_{i = 1}^n \\left[ -\\lambda x_i + (r-1)\\log(\\lambda x_i) + \\log \\lambda - \\log((r-1)!) \\right]$$
Score function:

$$ \\nabla \\log L = \\begin{bmatrix} \\frac{\\partial}{\\partial r} \\log L \\\\ \\frac{\\partial}{\\partial \\lambda} \\log L \\end{bmatrix}$$
$$ J(\\nabla \\log L) = \\begin{bmatrix} \\frac{\\partial}{\\partial r} (\\frac{\\partial}{\\partial r} \\log L) & \\frac{\\partial}{\\partial \\lambda} (\\frac{\\partial}{\\partial r} \\log L) \\\\ \\frac{\\partial}{\\partial r}(\\frac{\\partial}{\\partial \\lambda} \\log L) & \\frac{\\partial}{\\partial \\lambda}(\\frac{\\partial}{\\partial \\lambda} \\log L) \\end{bmatrix} $$

$$ \\frac{\\partial}{\\partial \\lambda} \\log L = \\sum_{i = 1}^n \\left[ -x_i + \\frac{r-1}{\\lambda x_i} x_i + \\frac{1}{\\lambda} \\right] = \\sum_{i = 1}^n \\left[ -x_i + \\frac{r}{\\lambda} \\right] = -\\sum_{i = 1}^n x_i + \\frac{nr}{\\lambda}$$

$$ \\frac{\\partial}{\\partial r} \\log L = \\sum_{i = 1}^n \\left[ \\log(\\lambda x_i) - \\frac{\\partial}{\\partial r}\\log((r-1)!) \\right] = \\sum_{i = 1}^n \\left[ \\log(\\lambda x_i) - \\psi(r) \\right] = n\\log \\lambda + \\sum_{i = 1}^n \\log(x_i) - n\\psi(r)$$

$$ \\frac{\\partial^2}{\\partial \\lambda^2} \\log L = \\frac{-nr}{\\lambda^2}$$

$$ \\frac{\\partial^2 }{\\partial r ^2} \\log L = -n \\psi_1(r)$$

$$ \\frac{\\partial^2}{\\partial r \\partial \\lambda} \\log L  = \\frac{n}{\\lambda}$$
        "
      )
    )
  })
  shift <- 0
  output$logreturnMLEcode <- renderText({
    df <- hist_data()   
    req(df)
    prices <- df$adjusted
    log_returns <- diff(log(prices))
    lretsq = log_returns^2
    lretsq_orig = lretsq[lretsq > 1e-12]
    
    
    n <- length(lretsq)
    lretsq = lretsq_orig + shift
    
    newton = function(g, Jinverse, x, tol) {
      for (i in 1:500) {
        x = x - Jinverse(x) %*% g(x)
        
        if (sum(abs(g(x))) < tol) {
          return(x)
        }
      }
      return(x)
    }
    
    g = function(x) {
      stopifnot(length(x) == 2)
      r = x[1]
      l = x[2]
      
      gradr = n * log(l) + sum(log(lretsq)) - n * digamma(r)
      gradl = -sum(lretsq) + n * r / l
      
      x = c(gradr, gradl)
      
      return(x)
    }
    
    Jinverse = function(x) {
      stopifnot(length(x) == 2)
      r = x[1]
      l = x[2]
      
      j11 = -n * trigamma(r)
      j22 = -n * r / l^2
      
      j12 = n / l
      
      J = matrix(data = c(j11, j12, j12, j22), nrow = 2, ncol = 2)
      return(solve(J))
    }
    
    sol <- newton(g, Jinverse, x = c(0.05,0.05), tol = 1e-10)
    
    paste0("df <- hist_data()   
    req(df)
    prices <- df$adjusted
    log_returns <- diff(log(prices))
    lretsq = log_returns^2
    lretsq_orig = lretsq[lretsq > 1e-12]
    
    
    n <- length(lretsq)
    lretsq = lretsq_orig + shift
    
    newton = function(g, Jinverse, x, tol) {
      for (i in 1:500) {
        x = x - Jinverse(x) %*% g(x)
        
        if (sum(abs(g(x))) < tol) {
          return(x)
        }
      }
      return(x)
    }
    
    g = function(x) {
      stopifnot(length(x) == 2)
      r = x[1]
      l = x[2]
      
      gradr = n * log(l) + sum(log(lretsq)) - n * digamma(r)
      gradl = -sum(lretsq) + n * r / l
      
      x = c(gradr, gradl)
      
      return(x)
    }
    
    Jinverse = function(x) {
      stopifnot(length(x) == 2)
      r = x[1]
      l = x[2]
      
      j11 = -n * trigamma(r)
      j22 = -n * r / l^2
      
      j12 = n / l
      
      J = matrix(data = c(j11, j12, j12, j22), nrow = 2, ncol = 2)
      return(solve(J))
    }
    
    sol <- newton(g, Jinverse, x = c(0.05,0.05), tol = 1e-10)
           ", "\n", sol[1], "\n",sol[2])
  })
  output$logreturndens <- renderPlot({
    df <- hist_data()   
    req(df)
    prices <- df$adjusted
    log_returns <- diff(log(prices))
    lretsq = log_returns^2
    lretsq_orig = lretsq[lretsq > 1e-12]
    
    
    n <- length(lretsq)
    lretsq = lretsq_orig + shift
    
    newton = function(g, Jinverse, x, tol) {
      for (i in 1:500) {
        x = x - Jinverse(x) %*% g(x)
        
        if (sum(abs(g(x))) < tol) {
          return(x)
        }
      }
      return(x)
    }
    
    g = function(x) {
      stopifnot(length(x) == 2)
      r = x[1]
      l = x[2]
      
      gradr = n * log(l) + sum(log(lretsq)) - n * digamma(r)
      gradl = -sum(lretsq) + n * r / l
      
      x = c(gradr, gradl)
      
      return(x)
    }
    
    Jinverse = function(x) {
      stopifnot(length(x) == 2)
      r = x[1]
      l = x[2]
      
      j11 = -n * trigamma(r)
      j22 = -n * r / l^2
      
      j12 = n / l
      
      J = matrix(data = c(j11, j12, j12, j22), nrow = 2, ncol = 2)
      return(solve(J))
    }
    
    sol <- newton(g, Jinverse, x = c(0.05,0.05), tol = 1e-10)
    
    
    ggplot(tibble(lretsq), aes(x = lretsq)) +
      geom_density() +
      geom_function(fun = \(x) dgamma(x, shape = sol[1], rate = sol[2]), color = "red") +
      theme_classic() +
      labs(
        title = paste("Fitting a Gamma distribution to squared log returns for", input$ticker),
        x = "log returns squared",
        y = "density"
      ) +
      annotate(
        "text", 
        x = 0.0037, y = 3000, 
        size = 5,
        label = paste0("list(r == ", round(sol[1], digits = 4), ", ", "lambda == ", round(sol[2], digits = 4), ")"),
        parse = TRUE,
        color = "red"
      ) +
      theme(plot.title = element_text(face = "bold")) +
      xlim(0,0.005)
  })
  

  
  output$ci_text <- renderPrint({
    mat <- mc_sim()
    req(mat, input$ci_alpha, input$ci_year)
    
    days_per_year <- input$trading_days
    target_day <- round(input$ci_year * days_per_year)
    target_day <- min(target_day, nrow(mat) - 1)
    
    prices_at_day <- mat[target_day + 1, ]
    
    alpha <- (100 - input$ci_alpha) / 100
    lower <- quantile(prices_at_day, alpha/2)
    upper <- quantile(prices_at_day, 1 - alpha/2)
    median_price <- median(prices_at_day)
    mean_price <- mean(prices_at_day)
    
    cat(paste0(input$ci_alpha, "% Confidence Interval\n"))
    cat("=====================================\n")
    cat(paste0("Forecast horizon: ", input$ci_year, " year(s)\n"))
    cat(paste0("Trading days: ", target_day, "\n\n"))
    cat(paste0("We are ", input$ci_alpha, "% confident that the stock price will be\n"))
    cat(paste0("between $", round(lower, 2), " and $", round(upper, 2), 
               " in ", input$ci_year, " year(s).\n\n"))
    cat("Additional Statistics:\n")
    cat(paste0("  Median: $", round(median_price, 2), "\n"))
    cat(paste0("  Mean: $", round(mean_price, 2), "\n"))
    cat(paste0("  Range width: $", round(upper - lower, 2), "\n"))
  })
  
  output$ci_table <- renderTable({
    mat <- mc_sim()
    req(mat)
    
    days_per_year <- input$trading_days
    max_years <- min(input$forecast_years, 10)  # Show up to 10 years
    years <- seq(1, max_years, by = 1)
    
    alpha <- (100 - input$ci_alpha) / 100
    
    ci_data <- map_dfr(years, function(yr) {
      target_day <- round(yr * days_per_year)
      target_day <- min(target_day, nrow(mat) - 1)
      
      prices <- mat[target_day + 1, ]
      
      tibble(
        Year = yr,
        Lower = round(quantile(prices, alpha/2), 2),
        Median = round(median(prices), 2),
        Mean = round(mean(prices), 2),
        Upper = round(quantile(prices, 1 - alpha/2), 2)
      )
    })
    
    ci_data
  }, striped = TRUE, hover = TRUE)
  
  # --------------------------
  # Summary
  # --------------------------
  output$summary_text <- renderPrint({
    mat <- mc_sim()
    req(mat)
    ending <- mat[nrow(mat), ]
    
    cat("Simulation Summary\n")
    cat("==================\n")
    cat("Number of simulations:", ncol(mat), "\n")
    cat("Forecast horizon (days):", nrow(mat) - 1, "\n")
    cat("Forecast horizon (years):", round((nrow(mat) - 1) / input$trading_days, 2), "\n\n")
    cat("Ending Price Statistics:\n")
    cat(paste0("  Expected (mean): $", round(mean(ending), 2), "\n"))
    cat(paste0("  Median: $", round(median(ending), 2), "\n"))
    cat(paste0("  Std deviation: $", round(sd(ending), 2), "\n"))
    cat(paste0("  Min: $", round(min(ending), 2), "\n"))
    cat(paste0("  Max: $", round(max(ending), 2), "\n"))
  })
  
  output$params_text <- renderPrint({
    p <- params()
    req(p)
    cat("Simulation Parameters\n")
    cat("=====================\n")
    cat("Initial price (S0): $", round(p$S0, 2), "\n", sep = "")
    cat("Daily drift (μ): ", round(p$mu, 6), "\n", sep = "")
    cat("Daily volatility (σ): ", round(p$sigma, 6), "\n", sep = "")
    cat("Annualized drift: ", round(p$mu * 252, 3), "\n", sep = "")
    cat("Annualized volatility: ", round(p$sigma * sqrt(252), 3), "\n", sep = "")
    cat("\nNote: Using arithmetic mean method (corrects for volatility drag)")
  })
  
  # --------------------------
  # Sample matrix
  # --------------------------
  output$sample_table <- renderDataTable({
    mat <- mc_sim()
    req(mat)
    
    mat_slice <- mat[1:min(20, nrow(mat)), 1:min(10, ncol(mat)), drop = FALSE]
    colnames(mat_slice) <- paste0("Sim_", 1:ncol(mat_slice))
    df_slice <- as.data.frame(mat_slice)
    df_slice <- round(df_slice, 2)
    df_slice <- cbind(Day = 0:(nrow(df_slice) - 1), df_slice)
    
    datatable(df_slice, 
                  options = list(
                    pageLength = 20, 
                    scrollX = TRUE,
                    dom = 't',  # Only show table (no search, no pagination controls)
                    ordering = FALSE
                  ),
                  rownames = FALSE)
  })
  
}


shinyApp(ui = ui, server = server)