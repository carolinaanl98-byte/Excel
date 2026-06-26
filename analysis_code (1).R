# Reproducible analysis code for the honeybee density-yield manuscript
# Expected input files:
#   1) 93.csv / 93.xlsx / 93.xls
#   2) TC.csv / TC.xlsx / TC.xls
#
# Expected variable names:
#   Global dataset:  Den = honeybee colony/hive density, Yield = honey yield per hive
#   Turkiye dataset: Year, Den = honeybee colony/hive density, Yield = honey yield per hive

packages <- c("car", "lmtest", "sandwich", "readxl")
missing_packages <- packages[!packages %in% rownames(installed.packages())]
if (length(missing_packages) > 0) {
  install.packages(missing_packages, dependencies = TRUE)
}

library(car)
library(lmtest)
library(sandwich)
library(readxl)

read_dataset <- function(base_name) {
  candidates <- c(
    paste0(base_name, ".csv"),
    paste0(base_name, ".xlsx"),
    paste0(base_name, ".xls")
  )
  existing <- candidates[file.exists(candidates)]
  if (length(existing) == 0) {
    stop("No data file found for: ", base_name)
  }
  file <- existing[1]
  if (grepl("\\.csv$", file, ignore.case = TRUE)) {
    read.csv(file)
  } else {
    as.data.frame(read_excel(file))
  }
}

# -------------------------------------------------------------------------
# 1. Global cross-sectional analysis
# -------------------------------------------------------------------------

global <- read_dataset("93")

global_clean <- na.omit(global[, c("Yield", "Den")])

# Shapiro-Wilk normality tests
shapiro.test(global_clean$Yield)
shapiro.test(global_clean$Den)

# Spearman correlation on raw density and yield values
spearman_test <- cor.test(
  global_clean$Yield,
  global_clean$Den,
  method = "spearman",
  exact = FALSE
)

spearman_test

# Bootstrap 95% confidence interval for Spearman's rho
set.seed(123)
B <- 10000

boot_rho <- replicate(B, {
  i <- sample(seq_len(nrow(global_clean)), replace = TRUE)
  cor(global_clean$Yield[i], global_clean$Den[i], method = "spearman")
})

spearman_ci <- quantile(boot_rho, c(0.025, 0.975), na.rm = TRUE)

cat("Global N =", nrow(global_clean), "\n")
cat("Spearman rho =", round(unname(spearman_test$estimate), 3), "\n")
cat("p-value =", format.pval(spearman_test$p.value, digits = 3), "\n")
cat(
  "95% bootstrap CI = [",
  round(spearman_ci[1], 3),
  ", ",
  round(spearman_ci[2], 3),
  "]\n",
  sep = ""
)

# Optional log-transformed robustness check
global_clean$logYield <- log(global_clean$Yield)
global_clean$logDen <- log(global_clean$Den)

cor.test(global_clean$logYield, global_clean$logDen, method = "pearson")
cor.test(global_clean$logYield, global_clean$logDen, method = "spearman", exact = FALSE)

# -------------------------------------------------------------------------
# 2. Turkiye 1961-2024 time-series regression analysis
# -------------------------------------------------------------------------

tr <- read_dataset("TC")
tr <- na.omit(tr[, c("Year", "Yield", "Den")])

# Main linear model: Yield ~ Density + Year
model_main <- lm(Yield ~ Den + Year, data = tr)
summary(model_main)
confint(model_main, level = 0.95)

# Collinearity diagnostics
vif(model_main)

# Residual diagnostics
shapiro.test(residuals(model_main))
bptest(model_main)
dwtest(model_main)

# Influence diagnostics
cooks_main <- cooks.distance(model_main)
max(cooks_main)

threshold_cook_1 <- 1
sum(cooks_main > threshold_cook_1)

threshold_cook_4n <- 4 / nrow(tr)
sum(cooks_main > threshold_cook_4n)

# Sensitivity model after excluding observations above 4/n threshold
model_main_no_cook4n <- lm(Yield ~ Den + Year, data = tr[cooks_main <= threshold_cook_4n, ])
summary(model_main_no_cook4n)
confint(model_main_no_cook4n, level = 0.95)

# Mahalanobis distance for predictors in the main model
x_main <- tr[, c("Den", "Year")]
mahal_main <- mahalanobis(x_main, colMeans(x_main), cov(x_main))
mahal_p <- pchisq(mahal_main, df = ncol(x_main), lower.tail = FALSE)
sum(mahal_p < 0.001)

# Newey-West/HAC robust standard errors
coeftest(model_main, vcov = NeweyWest(model_main, lag = NULL, prewhite = FALSE))

# -------------------------------------------------------------------------
# 3. Quadratic density model
# -------------------------------------------------------------------------

tr$Den2 <- tr$Den^2

model_quad <- lm(Yield ~ Den + Year + Den2, data = tr)
summary(model_quad)
confint(model_quad, level = 0.95)
vif(model_quad)
AIC(model_quad)
BIC(model_quad)

# -------------------------------------------------------------------------
# 4. Centered density x year interaction model
# -------------------------------------------------------------------------

tr$Den_centered <- scale(tr$Den, center = TRUE, scale = FALSE)
tr$Year_centered <- scale(tr$Year, center = TRUE, scale = FALSE)

model_interaction <- lm(Yield ~ Den_centered * Year_centered, data = tr)
summary(model_interaction)
confint(model_interaction, level = 0.95)
vif(model_interaction)
AIC(model_interaction)
BIC(model_interaction)

cooks_interaction <- cooks.distance(model_interaction)
max(cooks_interaction)
sum(cooks_interaction > 1)

x_interaction <- model.matrix(model_interaction)[, -1]
mahal_interaction <- mahalanobis(
  x_interaction,
  colMeans(x_interaction),
  cov(x_interaction)
)
mahal_interaction_p <- pchisq(
  mahal_interaction,
  df = ncol(x_interaction),
  lower.tail = FALSE
)
sum(mahal_interaction_p < 0.001)

# -------------------------------------------------------------------------
# 5. Optional visualizations
# -------------------------------------------------------------------------

plot(
  global_clean$Den,
  global_clean$Yield,
  xlab = "Honeybee colony/hive density",
  ylab = "Honey yield per hive",
  main = "Global density-yield relationship"
)
abline(lm(Yield ~ Den, data = global_clean), col = "red", lwd = 2)

plot(
  tr$Den,
  tr$Yield,
  xlab = "Honeybee colony/hive density",
  ylab = "Honey yield per hive",
  main = "Turkiye: unadjusted density-yield relationship"
)
abline(lm(Yield ~ Den, data = tr), col = "red", lwd = 2)
