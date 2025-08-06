# -------------------------------
# 0. Load required packages
# -------------------------------
library(nestedcv)
library(xgboost)
library(glmnet)
library(dplyr)
library(SHAPforxgboost)
set.seed(123)

# -------------------------------
# 1. Load and preprocess data
# -------------------------------
assay <- readRDS('protein_assay.rds') %>% mutate(pro = paste0('P', coding))
load('Data_analysis_R2.RData')  # contains `data`

# Standardize protein features
for (pro in names(data %>% select(matches("^P\\d+$")))) {
  data[[pro]] <- scale(data[[pro]])
}

# Convert binary variables to numeric 0/1
bin_vars <- c('Sleeplessness', 'Fed_up', 'tiredness', 'nerves', 'life_stress', 'BMI_cat', 'Gender')
for (v in bin_vars) data[[v]] <- as.numeric(as.numeric(data[[v]]))

# -------------------------------
# 2. LASSO filter function
# -------------------------------
my_lasso_filter <- function(y, x, covariates = NULL, alpha = 1) {
  # y must be numeric 0/1
  y_num <- as.numeric(as.character(y))
  
  # glmnet requires matrix input
  X_mat <- as.matrix(x)
  
  # LASSO logistic regression
  cvfit <- cv.glmnet(X_mat, y_num, family = "binomial", alpha = alpha, nfolds = 5)
  
  # Extract non-zero coefficients at lambda.min
  coef_mat <- coef(cvfit, s = "lambda.min")
  selected <- rownames(coef_mat)[which(coef_mat[,1] != 0)]
  selected <- selected[selected != "(Intercept)"]
  
  return(selected)
}

# -------------------------------
# 3. Nested CV + SHAP (single outcome)
# -------------------------------
outcome <- 'chronic_pain_status'
df <- data %>% filter(!is.na(.data[[outcome]]))
df$y <- as.factor(df[[outcome]])
levels(df$y) <- make.names(levels(df$y))

# Full protein model with nested CV
res_full <- nestcv.train(
  y = df$y,
  x = df %>% select(matches("^P\\d+$")),
  method = "xgbTree",
  filterFUN = my_lasso_filter,
  balance = "smote",
  n_outer_folds = 5,
  n_inner_folds = 10,
  cv.cores = 20
)

# Compute SHAP values
vars <- res_full$final_vars
X_mat <- as.matrix(df[, vars, drop = FALSE])
final_model <- res_full$final_fit$finalModel
shap_full <- shap.values(xgb_model = final_model, X_train = X_mat)
mean_shap_scores <- shap_full$mean_shap_score

# Rank features by mean absolute SHAP
shap_rank <- data.frame(
  variable = names(mean_shap_scores),
  mean_abs_shap = abs(mean_shap_scores)
) %>% arrange(desc(mean_abs_shap))

# Save top 15 features
top15 <- shap_rank$variable[1:15]
write.csv(shap_rank, paste0("results/SHAP_importance_", outcome, ".csv"), row.names = FALSE)
cat("Top 15 proteins saved for", outcome, "\n")
