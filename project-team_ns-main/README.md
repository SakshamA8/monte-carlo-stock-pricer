# Monte Carlo Stock Pricer

## Purpose

Monte Carlo methods rely on repeated random sampling to approximate quantities that are analytically difficult to compute, such as integral values, risk distributions, and price dynamics. In finance, one of the most common applications is forecasting asset prices by simulating thousands of potential future paths under a stochastic model.

In this project, we implement a Monte Carlo engine based on Geometric Brownian Motion (GBM), using drift and volatility parameters estimated from historical log-returns. We generate large ensembles of simulated price trajectories, analyze their distributional behavior, and visualize results through an interactive Shiny dashboard featuring fan charts, distribution plots, and path-level exploration. We additionally fit Gamma distribution to squared-log returns and numerically calculate MLE parameters using multivariate Newton-Raphson. The goal is to understand uncertainty in future prices and evaluate how assumptions about drift and volatility shape those outcomes.
## Instructions

1. Download and install R from CRAN and RStudio
2. clone this GitHub repository using git clone https://github.com/sta323-fa25/project-team_ns.git
3. Open the .Rproj file and run app.R.
4. Enter the desired valid ticker, and set your look-back and forecast window.
5. After the desired parameters have been set, click "Run Simulation."
6. Click through the panels to see various information about the stock's predicted outcome.

## References

Kenton, W. (2025, November 29). Monte Carlo Simulation: What it is, how it works, history, 4 key steps. Investopedia. https://www.investopedia.com/terms/m/montecarlosimulation.asp#toc-the-4-steps-in-a-monte-carlo-simulation

Topcu Guloksuz, C.(2021).Geometric Brownian motion  approach tomodelling  stock  prices. FocusonResearchinContemporaryEconomics(FORCE),2(1),53-63.
