# ---
# jupyter:
#   jupytext:
#     formats: ipynb,R:light
#     text_representation:
#       extension: .R
#       format_name: light
#       format_version: '1.5'
#       jupytext_version: 1.18.1
#   kernelspec:
#     display_name: R
#     language: R
#     name: ir
# ---

# # Analysis of Hyperparameter Results

# + vscode={"languageId": "r"}
# Load required libraries
library(tidyverse)

# Load the final results CSV
final_results <- read.csv("./workflows/output_hyperparam/final_results.csv")

# Inspect the structure of the data
str(final_results)

# Display the first few rows of the data
head(final_results)
# -

# ## Plot 1: RMSE

# + vscode={"languageId": "r"}
# Ensure the data is in the correct format
library(dplyr)

# Calculate the MSE and aggregate the data
mse_data <- final_results %>%
    mutate(MSE = (estimate - ground)^2) %>%
    group_by(mval, bw, f_scale) %>%
    summarise(MSE = mean(MSE, na.rm = TRUE))

mse_data <- mse_data %>%
    distinct(bw, f_scale, mval, MSE) %>%
    filter(row_number() %% 2 == 1)  # Select only odd rows (e.g., 1st, 3rd, 5th, etc.)

# Create a heatmap of the estimates
library(ggplot2)
ggplot(mse_data, aes(x = bw, y = sqrt(MSE), color = factor(f_scale))) +
  geom_line() +  # Add gridlines for better visualization
  labs(
       x = expression("Bandwidth " * kappa),
       y = "RMSE",
       color = expression("Loss scale " * alpha)) +
  facet_wrap(~ mval, labeller = labeller(mval = function(x) paste("missing rate =", x))) +  # Custom facet labels
  theme_bw() +
  theme(panel.grid = element_blank())  # Remove gridlines from the background

ggsave("./plots/mse.pdf", width = 9, height = 3)
ggsave("./plots/mse.jpeg", width = 9, height = 3, dpi=600)

