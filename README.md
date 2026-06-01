Soil Test Calibration Frameworks for Fertilizer Nutrient Rate Recommendations

Overview

This repository contains R scripts used to evaluate four soil test calibration frameworks for estimating fertilizer phosphorus (P) and potassium (K) rate recommendations from soil test calibration datasets. The workflow was developed for the Fertilizer Recommendation Support Tool (FRST) project.

The frameworks evaluated include:

Nonlinear Declining Sigmoidal Quantile Regression
Soil Test Class-Interval (STCI)
Classification and Regression Tree (CART)
Elastic Net Regression (ENET)

Author

John Filippi
University of Arkansas Division of Agriculture


1. The input "exampledataset" contains the following columns within the sheets (OFNR, CSTV, twostep, singlestep):

Column	Description

Siteyear	Unique trial identifier

TreatmentNumber	Number of each treatment within each site-year

STV	Soil test value (mg/kg)

Rate	Fertilizer nutrient application rate (kg/ha)

Yield	Crop yield (kg/ha)

RY	Relative yield (%)

QP_X95	Fertilizer nutrient rate estimated at 95% predicted maximum yield (kg/ha)

ClassIntervals	Soil test class intervals



2. Two-Step Calibration Frameworks

2.1 Determine the Optimal Fertilizer-Nutrient Rate using a Quadratic-Plateau Model

For each site-year:
Fit a quadratic-plateau response curve
Estimate the fertilizer nutrient rate required to achieve 95% of maximum predicted yield (QP_X95)

Output:
Optimal fertilizer nutrient rates
Plateau values
Join points
Regression coefficients

2.2 Soil Test Class-Interval (STCI)

Steps:
Group observations into soil test class intervals
Summarize fertilizer nutrient rates within each interval
Generate box-and-whisker plots

Outputs:
Median and mean fertilizer nutrient rates
Distribution plots by soil test class interval

2.3 Nonlinear Declining Sigmoidal Quantile Regression

Purpose:
Estimate continuous fertilizer nutrient recommendation curves across STVs

Quantiles evaluated:
τ = 0.5 (median recommendation)
τ = 0.9 (upper-bound recommendation)

Key features:
Multi-start grid search for starting parameters
Cross-validation
Continuous recommendation curves

Outputs:
Quantile regression curves
Cross-validation statistics
Predicted fertilizer nutrient rates

2.4 Classification and Regression Tree (CART)

Purpose:
Identify discrete STV thresholds associated with fertilizer nutrient rates

Key features:
Hyperparameter tuning
Cross-validation
Node-level summaries

Outputs:
CART decision tree
STV thresholds
Median and mean fertilizer nutrient rates by node


3. Single-Step Calibration Framework

3.1 Elastic Net Regression (ENET)

Purpose:
Predict relative yield using STV and fertilizer nutrient application rates

Features:
Polynomial and interaction terms
Cross-validation
Hyperparameter tuning

Outputs:
Response surface
Model coefficients
Predicted relative yield contours
