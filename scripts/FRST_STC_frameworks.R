#### Soil Test Calibration Frameworks 
# Fertilizer Recommendations Support Team (FRST)
# Author: John Filippi 
# University of Arkansas Division of Agriculture


## 00. Libraries ------

# Install and load required packages

packages <- c(
  "dplyr","tidyr","purrr","stringr","forcats",
  "ggplot2","patchwork","metR","quantreg",
  "soiltestcorr","rpart","rpart.plot",
  "tidymodels","metrica","writexl","readxl",
  "nloptr","minpack.lm", "here")

install.packages(setdiff(packages, rownames(installed.packages())))

# Load required packages
library(tidyr)
library(purrr)
library(stringr)
library(forcats)
library(ggplot2)
library(patchwork)
library(metR)
library(quantreg)
library(soiltestcorr)
library(rpart)
library(rpart.plot)
library(tidymodels)
library(tidyverse)
library(metrica)
library(writexl)
library(readxl)
library(nloptr)
library(minpack.lm)
library(here)

## 1. Data ------

# Load the dataset
STC <- read_excel(here("data", "exampledataset.xlsx"),  sheet = "singlestep")
view(STC)


## 2. Two-step soil test calibration framework -----

# Variables: 
  # Trial's mean soil test value (STV) 
  # Optimal fertilizer-nutrient rate (QP_X95)

# Approaches:
  # Nonlinear Declining Sigmoidal Quantile Regression
  # Soil Test Class-Interval (STCI)
  # Classification and Regression Tree (CART)

## 2.1 Determine the optimal fertilizer-nutrient rate using quadratic-plateau function ----
# Optimal fertilizer-nutrient rate estimated at 95% of the predicted maximum crop yield

# Header for the columns expected in the dataset (OFNR sheet): Siteyear | Rate | STV | Yield
  #Siteyear = trials ID
  # Rate = fertilizer-nutrient application rates (kg/K ha)
  # Yield = absolute crop yield (kg/ha)
  # STV = trial's mean soil test value (STV; mg/kg)


# function to fit one site-year
fit_qp <- function(dat){
  
  x <- dat$Rate
  y <- dat$Yield
  stv <- dat$STV[1]
  
  # fixed intercept = mean control yield
  Y0 <- mean(y[x == 0], na.rm = TRUE)
  
  # if no response
  if(max(y) == Y0){
    return(data.frame(
      STV = stv,
      Intercept = Y0,
      JoinPoint = 0,
      Plateau = Y0,
      Linear = 0,
      Quadratic = 0,
      QP_X95 = 0))} # Optimal fertilizer-nutrient rate at 95% predicted yield
  
  # objective function
  obj_fun <- function(par){
    
    xb <- par[1]
    yp <- par[2]
    
    b <- 2 * (yp - Y0) / xb
    c <- -(yp - Y0) / xb^2
    
    pred <- ifelse(
      x <= xb,
      Y0 + b*x + c*x^2,
      yp)
    
    sum((y - pred)^2)}
  
  # fit
  fit <- tryCatch(
    optim(
      par = c(x[which.max(y)], max(y)),
      fn = obj_fun,
      method = "L-BFGS-B",
      lower = c(0.001, Y0),
      upper = c(
        1.2 * max(x),
        Y0 + 1.2 * (max(y) - Y0))),
    error = function(e){
      cat("Failed Siteyear:", unique(dat$Siteyear), "\n")
      return(NULL)})
  
  if(is.null(fit)){
    return(data.frame(
      STV = stv,
      Intercept = NA,
      JoinPoint = NA,
      Plateau = NA,
      Linear = NA,
      Quadratic = NA,
      QP_X95 = NA))}
  
  xb <- fit$par[1]
  yp <- fit$par[2]
  
  b <- 2 * (yp - Y0) / xb
  c <- -(yp - Y0) / xb^2
  
  # solve for 95% of maximum predicted crop yield
  Y95 <- 0.95 * yp
  
  disc <- b^2 - 4*c*(Y0 - Y95)
  disc <- max(disc, 0)
  
  QP_X95 <- (-b + sqrt(disc)) / (2*c)
  QP_X95 <- max(QP_X95, 0)
  
  data.frame(
    STV = stv,
    Intercept = Y0,
    JoinPoint = xb,
    Plateau = yp,
    Linear = b,
    Quadratic = c,
    QP_X95 = QP_X95)} # Optimal fertilizer-nutrient rate

# run all site-years
results <- STC %>%
  group_by(Siteyear) %>%
  group_modify(~ fit_qp(.x), .keep = TRUE)

# Download results
write.csv(results,  here("outputs", "OFNRexampledatasetresults.csv"),
  row.names = FALSE)



## 2.2 Soil Test Class-Interval (STCI) calibration framework ------

# Define the soil test class intervals into your the dataset (e.g., 1-10; 11-20; 21-30)
# (i) lowest STV–1/3 CSTV: lowest STV of the dataset up to one-third of the range below the CSTV
# (ii) 1/3 CSTV–2/3 CSTV: one-third to two-thirds of the range below the CSTV
# (iii) 2/3 CSTV–CSTV: two-thirds of the range below the CSTV up to the CSTV
# (iv) CSTV: CSTV to the plateau value
# (v) plateau: greater than plateau value

# Header for the columns expected in the dataset (twostep sheet): ClassIntervals | QP_X95 
  # ClassIntervals: the soil test class intervals
  # QP_X95 = optimal fertilizer-nutrient rate estimated at 95% of the predicted maximum crop yield

# 1. Compute stats (mean and median fertilizer-nutrient rate within each class interval)
stats <- STC %>%
  group_by(ClassIntervals) %>%
  summarise(
    mean_RATE = mean(QP_X95, na.rm = TRUE),
    median_RATE = median(QP_X95, na.rm = TRUE), 
    count = n(),
    .groups = 'drop')

# 2. Label class-intervals and assign colors
bin_labels <- c(
  "Lowest STV to 1/3 CSTV", 
  "1/3 CSTV to 2/3 CSTV",
  "2/3 CSTV to CSTV",
  "CSTV to plateau", 
  "Greater than plateau")

# 3. Define colors for the class-intervals
bin_colors <- c("#A6CEE3", "#D55E00","#F0E442", "#33A02C", "#E7298A")

# 4. Order class intervals ranges based on the first number of the interval
# e.g., 1-10; 11-20; 21-30
STC <- STC %>%
  mutate(
    ClassIntervals = factor(
      ClassIntervals,
      levels = STC %>%
        distinct(ClassIntervals) %>%
        mutate(lower = as.numeric(str_extract(ClassIntervals, "^[0-9]+"))) %>%
        arrange(lower) %>%
        pull(ClassIntervals)))

# 5. Create the box and whisker plot
p1 <- ggplot(STC, aes(x = factor(ClassIntervals), y = QP_X95, fill = ClassIntervals)) +
  geom_boxplot(color = "black", alpha = 0.7, width = 0.6, outlier.shape = NA) +
  stat_summary(fun = mean, geom = "point", shape = 4, size = 2, stroke = 1.1, color = "black") +
  geom_jitter(width = 0.2, size = 1.5, alpha = 0.6) +
  scale_y_continuous(breaks = seq(0, max(STC$QP_X95) + 10, by = 5)) +
  scale_fill_manual(values = bin_colors, labels = bin_labels, name = "Soil Test Class-Interval") +
  labs(tag = "A", x = expression("K Soil Test Value Range [Mehlich-3] (mg kg"^-1*")"),
       y = expression("Fertilizer-K Rate (kg K ha"^-1*")"), title = "") +
  theme_minimal() +
  theme(plot.tag = element_text(face = "bold", size = 14),
        legend.position = "right",
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x  = element_text(size = 11, angle = 45, hjust = 1),
        axis.text.y  = element_text(size = 11),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank())
p1

# 6. Save plot
ggsave(filename = here("outputs", "STCI_M3K.tiff"),
  plot = p1, dpi = 400, width = 5,  height = 5,  units = "in",
  compression = "lzw",  bg = "white")



## 2.3 Nonlinear Declining Sigmoidal Quantile Regression calibration framework ----

# Header for the columns expected in the dataset: STV | QP_X95 
  # STV: soil test value 
  # QP_X95 = optimal fertilizer-nutrient rate estimated at 95% of the predicted maximum crop yield

# 2.3.1 Find the best starting A and B values for each quantile using a multi-start grid-search 

# 1. Fixed (constrained) parameters. To avoid biologically unrealistic extrapolation 
# of maximum fertilizer rates, the upper asymptote of the declining sigmoidal 
# model was constrained to be less than or equal to twice the maximum observed rate

RateMin_fix   <- 0
RateMax_upper <- 2 * max(STC$QP_X95, na.rm = TRUE)
RateMax <- max(STC$QP_X95, na.rm = TRUE)
taus <- c(0.5, 0.9)

# 2. Define grid for A and B
A_seq <- seq(min(STC$STV), max(STC$STV), length.out = 20)
B_seq <- seq(0.01, 2.5, length.out = 50)

grid <- expand.grid(A = A_seq, B = B_seq)
theta_start <- qlogis(RateMax / RateMax_upper)
rho <- function(u, tau) u * (tau - (u < 0))

# 3. Function to fit model and compute loss
fit_grid <- function(A_start, B_start, tau) 
{fit <- tryCatch(
  nlrq(QP_X95 ~ (RateMax_upper * plogis(theta)) -
         ((RateMax_upper * plogis(theta) - RateMin_fix) /
            (1 + exp(-B * (STV - A)))),
       data = STC,
       tau  = tau,
       start = list(theta = theta_start,
                    A = A_start,
                    B = B_start)),
  error = function(e) return(NULL))

if (is.null(fit)) return(NULL)

pred <- predict(fit, newdata = STC)
resid <- STC$QP_X95 - pred
coverage <- mean(STC$QP_X95 <= pred)

data.frame(
  A = A_start,
  B = B_start,
  tau = tau,
  QuantileLoss = mean(rho(resid, tau)),
  RMSE = sqrt(mean(resid^2)),
  Coverage = coverage,
  CoverageError = abs(coverage - tau))}

# 4. Run grid search
results <- map_dfr(taus, function(tau) {
  map_dfr(1:nrow(grid), function(i) {
    fit_grid(grid$A[i], grid$B[i], tau)})})

# 5. Select best starting values per quantile
best_starts <- results %>%
  group_by(tau) %>%
  filter(CoverageError <= 0.1) %>%   # tolerance (adjust if needed)
  slice_min(QuantileLoss, n = 1)

best_starts # The best A and B start values will be used below


# 2.3.2 Fit declining sigmoidal model to the data

# 1. Fixed (constrained) parameters
RateMin_fix   <- 0
RateMax_upper <- 2 * max(STC$QP_X95, na.rm = TRUE)
RateMax <- max(STC$QP_X95, na.rm = TRUE)

theta_start <- qlogis(RateMax/ RateMax_upper)

# 2. Manually define starting A and B values for each quantile based on the 
# Multi-start grid-search
start_vals_list <- list(
  "0.5" = list(theta = theta_start, A = 110, B = 0.01),
  "0.9" = list(theta = theta_start, A = 150, B = 0.0608))

taus <- c(0.5, 0.9)

fits <- lapply(taus, function(tau) {
  
  start_vals <- start_vals_list[[as.character(tau)]]
  
  nlrq(QP_X95 ~ (RateMax_upper * plogis(theta)) -
         ((RateMax_upper * plogis(theta) - RateMin_fix) /
            (1 + exp(-B * (STV - A)))),
       data = STC,
       tau  = tau,
       start = start_vals)})

names(fits) <- paste0("tau_", taus)

# 3. Predictions for both quantiles
stv_seq <- seq(0, max(STC$STV, na.rm = TRUE), length.out = 300)

pred_lines <- lapply(seq_along(fits), function(i) {
  
  cf <- coef(fits[[i]])
  RateMax_est <- RateMax_upper * plogis(cf["theta"])
  
  data.frame(STV   = stv_seq, Rate  = RateMax_est -
               ((RateMax_est - RateMin_fix) /
                  (1 + exp(-cf["B"] * (stv_seq - cf["A"])))),
             tau = taus[i])})

pred_lines <- do.call(rbind, pred_lines)


# 4. Plot both quantile curves
p2 <- ggplot(STC, aes(x = STV, y = QP_X95)) +
  geom_point(color = "gray20", size = 2.5, alpha = 0.8) +
  geom_line(data = pred_lines,
            aes(x = STV,  y = Rate, linetype = factor(tau),
                color    = factor(tau)), linewidth = 0.8) +
  labs(tag = "A",
       x = expression("K Soil Test Value [Mehlich-3] (mg kg"^-1*")"),
       y = expression("Fertilizer-K Rate (kg K ha"^-1*")")) +
  scale_x_continuous(limits = c(0, NA), n.breaks = 10) +
  scale_y_continuous(limits = c(0, 30), n.breaks = 11) +
  scale_linetype_manual(
    name   = "Quantile (τ)",
    values = c("0.5" = "solid","0.9" = "solid"),
    labels = c("0.5", "0.9")) +
  scale_color_manual(
    name   = "Quantile (τ)",
    values = c("0.5" = "red", "0.9" = "black"),
    labels = c("0.5", "0.9"))+
  theme_minimal()+
  theme(plot.tag = element_text(face = "bold", size = 14),
        legend.position = "right",
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x  = element_text(size = 11),
        axis.text.y  = element_text(size = 11))
p2

# 5. Save plot
ggsave(filename = here("outputs", "QR_M3K.tiff"),
       plot = p2, dpi = 400, width = 5,  height = 5,  units = "in",
       compression = "lzw",  bg = "white")

# 6. Metrics for each quantile that constructed the final curve in the graphic
rho <- function(u, tau) u * (tau - (u < 0))

metrics <- lapply(seq_along(fits), function(i) {
  
  fit <- fits[[i]]
  tau <- taus[i]
  
  pred <- predict(fit, newdata = STC)
  resid <- STC$QP_X95 - pred
  
  fit_null <- rq(QP_X95 ~ 1, tau = tau, data = STC)
  null_pred <- rep(coef(fit_null), nrow(STC))
  
  data.frame(
    tau = tau,
    QuantileLoss = mean(rho(resid, tau)),
    PseudoR2 = 1 -
      sum(rho(resid, tau)) /
      sum(rho(STC$QP_X95 - null_pred, tau)),
    RMSE = sqrt(mean(resid^2)),
    RRMSE = sqrt(mean(resid^2)) /
      mean(STC$QP_X95, na.rm = TRUE) * 100,
    Coverage = mean(STC$QP_X95 <= pred),
    Bias = mean(pred - STC$QP_X95))})

metrics <- do.call(rbind, metrics)

param_summary <- lapply(seq_along(fits), function(i) {
  
  cf <- coef(fits[[i]])
  RateMax_est <- RateMax_upper * plogis(cf["theta"])
  
  data.frame(
    tau = taus[i],
    RateMax = RateMax_est,
    A = cf["A"],
    B = cf["B"])})

param_summary <- do.call(rbind, param_summary)

# Obtain results for the fitted model
results_summary <- merge(param_summary, metrics, by = "tau")
  
# 7. Model performance using cross-validation
# Manually define the same starting A and B values for each quantile used for
# the model fit earlier

start_vals_list <- list(
  "0.5" = list(A = 110, B = 0.01),
  "0.9" = list(A = 150, B = 0.0608))

set.seed(123)
folds <- vfold_cv(STC, v = 10)

cv_results <- lapply(folds$splits, function(split) {
  
  train <- analysis(split)
  test  <- assessment(split)
  
  RateMax_train <- max(train$QP_X95, na.rm = TRUE)
  theta_start   <- qlogis(RateMax_train / RateMax_upper)
  
  lapply(taus, function(tau) {
    
    start_vals <- start_vals_list[[as.character(tau)]]
    start_vals$theta <- theta_start
    
    fit <- tryCatch(nlrq(
      QP_X95 ~ (RateMax_upper * plogis(theta)) -
        ((RateMax_upper * plogis(theta) - RateMin_fix) /
           (1 + exp(-B * (STV - A)))),
      data = train,
      tau  = tau,
      start = start_vals),
      error = function(e) return(NULL))
    
    pred <- predict(fit, newdata = test)
    resid <- test$QP_X95 - pred
    
    fit_null <- rq(QP_X95 ~ 1, tau = tau, data = train)
    null_pred <- rep(coef(fit_null), nrow(test))
    
    data.frame(
      tau = tau,
      QuantileLoss = mean(rho(resid, tau)),
      PseudoR2 = 1 -
        sum(rho(resid, tau)) /
        sum(rho(test$QP_X95 - null_pred, tau)),
      RMSE = sqrt(mean(resid^2)),
      Coverage = mean(test$QP_X95 <= pred),
      Bias = mean(pred - test$QP_X95))}) %>% bind_rows()}) %>% bind_rows()

# 8. Cross-validation summary
cv_summary <- cv_results %>%
  group_by(tau) %>%
  summarise(
    QuantileLoss = mean(QuantileLoss, na.rm = TRUE),
    PseudoR2     = mean(PseudoR2, na.rm = TRUE),
    RMSE         = mean(RMSE, na.rm = TRUE),
    Coverage     = mean(Coverage, na.rm = TRUE),
    Bias         = mean(Bias, na.rm = TRUE),
    .groups = "drop")

# 9. Download the results
write.csv(cv_summary,  here("outputs", "QR_crossvalidation_results_.csv"),
          row.names = FALSE)



## 2.4 Classification and Regression Tree (CART) calibration framework ----

# Header for the columns expected in the dataset: STV | QP_X95 
  # STV: soil test value 
  # QP_X95 = optimal fertilizer-nutrient rate estimated at 95% of the predicted maximum crop yield

# 1. Regression Tree Model Specification
# Define the recipe for pre-processing
recipe_tree <- recipe(QP_X95 ~ STV, data = STC)

# Define the Regression Tree model specification
spec_tree <- decision_tree(
  cost_complexity = tune(),  # The cost complexity parameter for pruning
  tree_depth = tune(),       # Maximum depth of the tree
  min_n = tune()             # Minimum number of data points in a node before a split
) %>%
  set_engine("rpart") %>%
  set_mode("regression")

# 2. Workflow
# Create a workflow with the Regression Tree model
workflow_tree <- workflow() %>%
  add_recipe(recipe_tree) %>%
  add_model(spec_tree)

# 3. Tune with Cross-Validation
# Set up cross-validation folds
set.seed(123)
cv_folds_tree <- vfold_cv(STC, v = 10)

# Define a grid for tuning
grid_tree <- grid_regular(
  cost_complexity(),
  tree_depth(),
  min_n(),
  levels = 5)

# Perform tuning
tune_results_tree <- tune_grid(
  workflow_tree,
  resamples = cv_folds_tree,
  grid = grid_tree)

# 4. Collect the RMSE metrics from the tuning results
tuning_metrics_tree <- tune_results_tree %>%
  collect_metrics() %>%
  filter(.metric == "rmse")  # Focus on RMSE

# Plot the RMSE across different hyperparameters
ggplot(tuning_metrics_tree %>% mutate(cc = factor(cost_complexity)), 
       aes(x = tree_depth, y = mean, color = factor(min_n))) +
  geom_line() +
  geom_point() +
  facet_wrap(~cc) +
  labs(
    title = "RMSE Across Different Regression Tree Hyperparameters",
    x = "Tree Depth",
    y = "Mean RMSE",
    color = "Min. Node Size") +
  theme_minimal()

# 5. Select Best Model
best_tree <- select_best(tune_results_tree, metric = "rmse")

final_workflow_tree <- finalize_workflow(
  workflow_tree,
  best_tree)

# Fit Final Model
final_fit_tree <- final_workflow_tree %>%
  fit(data = STC)

model_tree <- final_fit_tree %>% extract_fit_parsnip() %>% .$fit

# 6. Predicted vs. Actual Plot
# Get Predicted vs Observed plot
po_tree <- STC %>%
  bind_cols(predict(final_fit_tree, new_data = STC))

metrics_list <- c("R2", "RMSE", "RRMSE", "CCC", "KGE")

# Create a scatter plot with metrica::scatter_plot()
metrica::scatter_plot(po_tree, obs = QP_X95, pred = .pred, 
                      print_metrics = TRUE, 
                      metrics_list = metrics_list,
                      position_metrics = c(x=50, y= 110),
                      position_eq = c(x=80,y=60),
                      print_eq = TRUE)+
  ggplot2::coord_fixed(xlim = c(50,110), ylim = c(50,110))+
  scale_x_continuous(breaks = seq(50,110,10))+
  scale_y_continuous(breaks = seq(50,110,10))

# 8. Assign node to each observation
STC$node <- model_tree$where

# 9. Extract node-level summaries for all nodes, with terminal info
node_summary <- STC %>%
  group_by(node) %>%
  summarise(
    n_obs       = n(),
    STV_min     = round(min(STV, na.rm = TRUE), 0),
    STV_max     = round(max(STV, na.rm = TRUE), 0),
    rate_mean   = round(mean(QP_X95, na.rm = TRUE), 0),
    rate_median = round(median(QP_X95, na.rm = TRUE), 0),
    .groups = "drop") %>%
  mutate(
    is_terminal = node %in% as.numeric(row.names(model_tree$frame)[model_tree$frame$var == "<leaf>"])) %>%
  arrange(node)

# 10. Download the STV thresholds and mean and median fertilizer-nutrient rates
write.csv(node_summary,  here("outputs", "CART_node_results_.csv"),
          row.names = FALSE)

# 11. Extract Cross-Validated RMSE and R2
cv_metrics_tree <- collect_metrics(tune_results_tree) %>%
  filter(.config == best_tree$.config)

# Custom function to label nodes
node_labels <- function(x, labs, digits, varlen) {
  node_ids <- as.numeric(row.names(x$frame))
  labels_new <- labs
  
  for (i in seq_along(labels_new)) {
    node_id <- node_ids[i]
    
    # Get info from node_summary
    info <- node_summary %>% filter(node == node_id)
    
    if (nrow(info) > 0) {  # only add if node exists in node_summary
      labels_new[i] <- paste0(
        labels_new[i],                # predicted RY
        "\nSTV: ", info$STV_min, "-", info$STV_max,
        "\nMean rate: ", info$rate_mean,
        "\nMedian rate: ", info$rate_median)}}
  labels_new}


# 10. Save plot
tiff(filename = here("outputs", "CART_M3K.tiff"),
  width = 6, height = 6,units = "in", res = 400,compression = "lzw")

rpart.plot(model_tree,type = 2,extra = 1,fallen.leaves = FALSE,
  cex = 0.9,box.palette = "auto", roundint = TRUE)

dev.off()

## 3. Single step calibration framework -----

# Variables: 
  # Trial's mean soil test value (STV) 
  # Fertilizer-nutrient application rates (Rate)
  # Relative crop yield (RY)

# Approach:
  # Elastic Net Regression (ENET)

## 3.1 Elastic Net Regression (ENET) calibration framework ----

# Header for the columns expected in the dataset (singlestep sheet): Rate | RY | STV
  # Rate = fertilizer-nutrient application rates (kg/K ha)
  # RY = relative crop yield (%)
  # STV = trial's mean soil test value (STV; mg/kg)

# 1. Create modeling dataset 
data_enet <- STC %>%
  transmute(
    RY,
    stv      = STV,
    stv2     = STV^2,
    rate    = Rate,
    rate2   = Rate^2,
    rate3   = Rate^3,
    rate_s  = sqrt(Rate),
    stv_rate    = STV * Rate) %>%
  drop_na()

# 2. Defining the recipe (key fix: normalization)
recipe_enet <- recipe(RY ~ ., data = data_enet) %>%
  step_normalize(all_predictors())

# 3. Model specification (elastic net)
enet_spec <- linear_reg(
  penalty = tune(),
  mixture = tune()) %>%
  set_engine("glmnet")

# 4. Workflow
enet_wf <- workflow() %>%
  add_recipe(recipe_enet) %>%
  add_model(enet_spec)

# 5. Cross-validation and tuning grid
set.seed(123)

folds <- vfold_cv(data_enet, v = 10)

enet_grid <- grid_regular(
  penalty(range = c(-4, 1)),  
  mixture(range = c(0, 1)),
  levels = 20)

# 6. Tune the model
enet_tuned <- tune_grid(
  enet_wf,
  resamples = folds,
  grid = enet_grid,
  metrics = metric_set(rmse, rsq))

# 7. Select best model and finalize
best_params <- select_best(enet_tuned, metric = "rmse")

final_wf_enet <- finalize_workflow(
  enet_wf,
  best_params)

final_fit_enet <- fit(final_wf_enet, data_enet)

# 8. Extract coefficients (optional, for reporting)
coefs_enet <- tidy(final_fit_enet) %>%
  filter(term != "(Intercept)") %>%
  mutate(estimate = ifelse(is.na(estimate), 0, estimate))

coefs_enet

# 9. Predictions on observed data
data_enet <- data_enet %>%
  bind_cols(predict(final_fit_enet, new_data = data_enet))

# 10. Prediction grid for response surface
grid_enet <- expand.grid(
  STV  = seq(0, max(STC$STV, na.rm = TRUE), length.out = 350),
  Rate = seq(0, max(STC$Rate, na.rm = TRUE), length.out = 200)) %>%
  transmute(
    stv      = STV,
    stv2     = STV^2,
    rate    = Rate,
    rate2   = Rate^2,
    rate3   = Rate^3,
    rate_s  = sqrt(Rate),
    stv_rate    = STV * Rate)

grid_predictions_enet <- grid_enet %>%
  bind_cols(predict(final_fit_enet, new_data = grid_enet)) %>%
  mutate(.pred = pmin(.pred, 100))

# 11. Response surface plot
p4 <- ggplot(grid_predictions_enet,
             aes(x = stv, y = rate, z = .pred)) +
  scale_fill_viridis_c(limits = c(65, 100)) +
  geom_tile(aes(fill = .pred)) +
  geom_contour(color = "black", breaks = seq(65, 100, by = 5), size = 0.2) + 
  geom_text_contour(aes(label = ..level..), breaks = seq(65, 100, by = 5), 
                    color = "black", size = 3, skip = 0) +
  labs(tag = "A",
       x = expression("K Soil Test Value [Mehlic-3] (mg kg"^-1*")"),
       y = expression("Fertilizer-K Rate (kg K ha"^-1*")"),
       fill = "Relative Yield (%)") +
  scale_x_continuous(limits = c(0, NA), n.breaks = 10) +
  scale_y_continuous(limits = c(0, NA), n.breaks = 12) +
  theme_minimal()+
  theme(plot.tag = element_text(face = "bold", size = 14),
        legend.position = "right",
        axis.title.x = element_text(size = 12),
        axis.title.y = element_text(size = 12),
        axis.text.x  = element_text(size = 11),
        axis.text.y  = element_text(size = 11))
p4

# Save plot
ggsave(filename = here("outputs", "ENET_M3K.tiff"),
       plot = p4, dpi = 400, width = 5,  height = 5,  units = "in",
       compression = "lzw",  bg = "white")

# 12. Extract Cross-Validated Metrics
# Best cross-validated performance
cv_metrics <- collect_metrics(enet_tuned) %>%
  filter(.config == best_params$.config)
cv_metrics

# 13. Extract the model
# Extract Final λ and α
best_params

# Extract Coefficients
coef_std <- tidy(final_fit_enet)
coef_std

# Get normalization parameters
prep_rec <- final_fit_enet %>%
  extract_recipe()
norm_info <- tidy(prep_rec, number = 1)
norm_info

# Back-transform coefficients
coefs <- coef_std %>%
  filter(term != "(Intercept)")

means <- norm_info %>% filter(statistic == "mean")
sds   <- norm_info %>% filter(statistic == "sd")

back_coefs <- coefs %>%
  left_join(sds, by = c("term" = "terms")) %>%
  mutate(beta_original = estimate / value)

# Adjust intercept
# Extract fitted recipe (correct)
prep_rec <- final_fit_enet %>%
  extract_recipe()

norm_info <- tidy(prep_rec, number = 1)

# Separate means and sds
means <- norm_info %>% 
  filter(statistic == "mean") %>% 
  select(terms, mean = value)

sds <- norm_info %>% 
  filter(statistic == "sd") %>% 
  select(terms, sd = value)

# Standardized coefficients
coef_std <- tidy(final_fit_enet)

# Remove intercept
coefs <- coef_std %>%
  filter(term != "(Intercept)")

# Join properly
back_coefs <- coefs %>%
  left_join(sds, by = c("term" = "terms")) %>%
  left_join(means, by = c("term" = "terms")) %>%
  mutate(beta_original = estimate / sd)

# Correct intercept
intercept_std <- coef_std %>%
  filter(term == "(Intercept)") %>%
  pull(estimate)

adj_intercept <- intercept_std -
  sum(back_coefs$beta_original * back_coefs$mean)

back_coefs$beta_original
adj_intercept

# 13.1 Download the results
write.csv(back_coefs,  here("outputs", "ENET_coefficients.csv"),
          row.names = FALSE)


# 14. Print the exact equation
terms <- back_coefs$term
betas <- round(back_coefs$beta_original, 5)

equation <- paste0(
  "RY_hat = ",
  round(adj_intercept, 5),
  paste0(
    ifelse(betas >= 0, " + ", " - "),
    abs(betas),
    " * ", terms,
    collapse = ""))

cat(equation)





## 4. Soil Test Correlation -----
# Determine the critical soil test value (CSTV) at 95% of maximum predicted
# relative yield using a quadratic-plateau equation

# Header for the columns expected in the dataset (CSTV sheet): STV | RY
  # STV = trial's mean soil test value (STV; mg/kg)
  # RY = relative yield from the control treatment (%)


quadratic_plateau <- soiltestcorr::quadratic_plateau(data = STC, ry = RY, stv = STV, tidy = TRUE)
quadratic_plateau
quadratic_plateau_plot <- soiltestcorr::quadratic_plateau(data = STC, ry = RY, stv = STV, target = 93.67, plot = TRUE)
quadratic_plateau_plot
