library(dplyr)
library(ROCit)
library(foreach)
library(parallel)
library(doParallel)

#----------------------
# 1️⃣ Chronic pain analysis
#----------------------
setwd("Prediction_model_R2")
protein_selected <- readRDS('name_protein.rds')
load('Data_analysis_R2.RData')

# Filter data with valid protein measurements
data_protein <- data %>% filter(!is.na(missing_per_protein))

# Define chronic pain outcomes
outcomes <- c('chronic_pain_status',
              'Head_and_Face_Pain','Neck_Shoulder_and_Back_Pain',
              'Abdominal_Pain','Hip_and_Knee_Pain',
              'Generalized_Pain','Neck_Shoulder_and_Back_Hip_and_Knee_Pain')

# Setup parallel backend
cl <- makePSOCKcluster(5)
registerDoParallel(cl)

# Create all protein-outcome combinations
tasks <- expand.grid(
  pro = protein_selected,
  outcome = outcomes,
  stringsAsFactors = FALSE
)

# Run logistic regression for each protein-outcome pair in parallel
Protein_association_chronic <- foreach(i = 1:nrow(tasks), .combine = 'rbind', .packages = c("stats","dplyr")) %dopar% {
  pro <- tasks$pro[i]
  outcome <- tasks$outcome[i]
  
  # Build model formula
  formula_string <- paste(outcome, " ~ Age + Gender + Sleeplessness + Fed_up + tiredness + nerves + life_stress + BMI_cat + ", pro)
  
  # Fit logistic regression with error handling
  model <- tryCatch({
    glm(as.formula(formula_string), data = data_protein, family = binomial())
  }, error = function(e) return(NULL))
  
  # Extract coefficient and statistics
  if (!is.null(model) && pro %in% names(coef(model))) {
    est <- coef(summary(model))[pro, "Estimate"]
    stande <- coef(summary(model))[pro, "Std. Error"]
    p_val <- coef(summary(model))[pro, "Pr(>|z|)"]
  } else {
    est <- NA; stande <- NA; p_val <- NA
  }
  
  # Return result as a data frame
  data.frame(
    exposure = pro,
    outcome = outcome,
    estimate = est,
    se = stande,
    p_value = p_val,
    stringsAsFactors = FALSE
  )
}

# Save results
write.csv(Protein_association_chronic,
          file = 'Results_wide_association/Protein_association-chronic.csv',
          row.names = FALSE)


#----------------------
# 2️⃣ Acute pain analysis
#----------------------
load('Data_analysis_acute_R2.RData')

# Filter data with valid protein measurements
data_protein <- data %>% filter(!is.na(missing_per_protein))

# Define acute pain outcomes
outcomes <- c('acute_pain_status',
              'Head_and_Face_Pain','Neck_Shoulder_and_Back_Pain',
              'Abdominal_Pain','Hip_and_Knee_Pain',
              'Generalized_Pain','Neck_Shoulder_and_Back_Hip_and_Knee_Pain')

# Create all protein-outcome combinations
tasks <- expand.grid(
  pro = protein_selected,
  outcome = outcomes,
  stringsAsFactors = FALSE
)

# Run logistic regression for each protein-outcome pair in parallel
Protein_association_acute <- foreach(i = 1:nrow(tasks), .combine = 'rbind', .packages = c("stats","dplyr")) %dopar% {
  pro <- tasks$pro[i]
  outcome <- tasks$outcome[i]
  
  # Build model formula
  formula_string <- paste(outcome, " ~ Age + Gender + Sleeplessness + Fed_up + tiredness + nerves + life_stress + BMI_cat + ", pro)
  
  # Fit logistic regression with error handling
  model <- tryCatch({
    glm(as.formula(formula_string), data = data_protein, family = binomial())
  }, error = function(e) return(NULL))
  
  # Extract coefficient and statistics
  if (!is.null(model) && pro %in% names(coef(model))) {
    est <- coef(summary(model))[pro, "Estimate"]
    stande <- coef(summary(model))[pro, "Std. Error"]
    p_val <- coef(summary(model))[pro, "Pr(>|z|)"]
  } else {
    est <- NA; stande <- NA; p_val <- NA
  }
  
  # Return result as a data frame
  data.frame(
    exposure = pro,
    outcome = outcome,
    estimate = est,
    se = stande,
    p_value = p_val,
    stringsAsFactors = FALSE
  )
}

# Save results
write.csv(Protein_association_acute,
          file = 'Results_wide_association/Protein_association-acute.csv',
          row.names = FALSE)

# Stop parallel cluster
stopImplicitCluster()
