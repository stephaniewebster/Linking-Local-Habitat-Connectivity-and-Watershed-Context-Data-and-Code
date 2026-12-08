### Logistic Regression Code - All possible then AICc to Pick Candidate models


setwd()

#Load Packages
library(readxl)
library(glmmTMB)
library(bbmle) ## for AICtab
library(ggplot2)
library(dplyr)
library(pROC)
library(car)
library(caret)
library(lme4)
library(interactions)
library(tidyverse)
library(jtools)
library(performance)
library(DHARMa)
library(see)
library(ggeffects)
library(emmeans)
library(MuMIn)


########################### Load & Prep Data ######################################
raw_data <- read_excel("Logistic Regression Variables V2.xlsx")  #needed for later
data <- read_excel("Logistic Regression Variables V2.xlsx")

#### MUST designate Pool_Type and Fish_Presence as factors FIRST
data$Fish_Presence <- factor(data$Fish_Presence, levels = c(0,1))
data$Pool_Type <- as.factor(data$Pool_Type)
data$Coarse_Sed <- factor(data$Coarse_Sed)
data$Vegetation <- factor(data$Vegetation)
data$`Muck/Detritus` <- factor(data$`Muck/Detritus`)



#Covert chr variables to factors
data <- data %>%
  mutate(across(where(is.character), as.factor))
str(data)

#### Separate important variables original values for later plotting
vol_mean <- mean(raw_data$Volume)
vol_sd   <- sd(raw_data$Volume)

dist_mean <- mean(raw_data$Dist_From_Con_km)
dist_sd   <- sd(raw_data$Dist_From_Con_km)

slope_mean <- mean(raw_data$Slope)
slope_sd   <- sd(raw_data$Slope)

discharge_mean <- mean(raw_data$Discharge)
discharge_sd   <- sd(raw_data$Discharge)

#Scale numeric variables (excluding coordinates)
data <- data %>%
  mutate(across(
    where(is.numeric) & !any_of(c("Lat", "Long")),
    ~ as.numeric(scale(.))
  ))

# CHECK THAT EVERYTHING IS IN THE FORMAT IT NEEDS!!!!!!
str(data)
summary(data$Fish_Presence)
unique(data$Fish_Presence)
table(data$Stream_Name, data$Fish_Presence)

########################### Single-predictor Generalized Linear Mixed-effects Models ###########################
## Null model
null_model <- glmer(
  Fish_Presence ~ 1 + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Volume
vol_model <- glmer(
  Fish_Presence ~ Volume + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Coarse Sediment
coarse_model <- glmer(
  Fish_Presence ~ Coarse_Sed + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Vegetation
veg_model <- glmer(
  Fish_Presence ~ Vegetation + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Muck/Detritus
muck_model <- glmer(
  Fish_Presence ~ `Muck/Detritus` + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Temperature
temp_model <- glmer(
  Fish_Presence ~ Ave_Temp + (1 | Stream_Name),
  data = data,
  family = binomial
)


#pH
pH_model <- glmer(
  Fish_Presence ~ Ave_pH + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Conductivity
EC_model <- glmer(
  Fish_Presence ~ Ave_EC + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Turbidity
turb_model <- glmer(
  Fish_Presence ~ Ave_Turb + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Discharge
discharge_model <- glmer(
  Fish_Presence ~ Discharge + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Slope
slope_model <- glmer(
  Fish_Presence ~ Slope + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Cumulative Score
score_model <- glmer(
  Fish_Presence ~ Cumulative_Score + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Distance from the Confluence
dist_model <- glmer(
  Fish_Presence ~ Dist_From_Con_km + (1 | Stream_Name),
  data = data,
  family = binomial
)


#Pool Type
pool_model <- glmer(
  Fish_Presence ~ Pool_Type + (1 | Stream_Name),
  data = data,
  family = binomial
)


########################### Compare AICc Values of Single-predictot GLMMs ###########################
### make list from models
models <- list(
  null_model,
  vol_model,
  coarse_model,
  veg_model,
  muck_model,
  temp_model,
  pH_model,
  EC_model,
  turb_model,
  discharge_model,
  slope_model,
  score_model,
  dist_model,
  pool_model
)

## Calc AICc
AIC_results_V2 <- do.call(
  AICctab,
  c(models,
    list(
      base = TRUE,
      weights = TRUE,
      sort = TRUE
    ))
)

write.csv(as.data.frame(AIC_results_V2),
          "AICc_results_V2.csv")


########################### Grid Search to Identify Possible Additive and Interactive Models ###########################
# Designate Candidate main effects
main_effects <- c(
  "Slope",
  "Discharge",
  "Volume",
  "Dist_From_Con_km"
)


# Designate candidate 2-way interactions for analysis
candidate_interactions <- c(
  "Volume:Discharge",
  "Volume:Dist_From_Con_km",
  "Volume:Slope"
)


# Generate all subsets of main effects
main_models <- unlist(
  lapply(
    0:length(main_effects),
    function(k) {
      combn(main_effects, k, simplify = FALSE)
    }
  ),
  recursive = FALSE
)

# Generate all subsets of interactions
interaction_models <- unlist(
  lapply(
    0:length(candidate_interactions),
    function(k) {
      combn(candidate_interactions, k, simplify = FALSE)
    }
  ),
  recursive = FALSE
)

# Keep only hierarchical models:
# if an interaction is included, both of its main effects must be included
candidate_models <- list()

for (mains in main_models) {
  
  for (ints in interaction_models) {
    
    valid <- TRUE
    
    if (length(ints) > 0) {
      
      for (int in ints) {
        
        vars <- strsplit(int, ":")[[1]]
        
        if (!all(vars %in% mains)) {
          valid <- FALSE
        }
      }
    }
    
    if (valid) {
      candidate_models[[length(candidate_models) + 1]] <-
        list(
          main = mains,
          interactions = ints
        )
    }
  }
}



# Fit interaction models
models_int <- lapply(candidate_models, function(x) {
  
  terms <- c(
    x$main,
    x$interactions
  )
  
  if (length(terms) == 0) {
    
    formula <- Fish_Presence ~
      (1 | Stream_Name)
    
  } else {
    
    formula <- as.formula(
      paste(
        "Fish_Presence ~",
        paste(terms, collapse = " + "),
        "+ (1 | Stream_Name)"
      )
    )
  }
  
  glmer(
    formula,
    data = data,
    family = binomial
  )
})



# Resulting AICc table
int_results <- data.frame(
  
  Model = sapply(candidate_models, function(x) {
    
    terms <- c(
      x$main,
      x$interactions
    )
    
    if (length(terms) == 0) {
      "Null model"
    } else {
      paste(terms, collapse = " + ")
    }
  }),
  
  AICc = sapply(
    models_int,
    MuMIn::AICc
  )
)

int_results$Delta_AICc <-
  int_results$AICc - min(int_results$AICc)

int_results$Weight <-
  exp(-0.5 * int_results$Delta_AICc) /
  sum(exp(-0.5 * int_results$Delta_AICc))

int_results <- int_results[
  order(int_results$AICc),
]

int_results


write.table(
  int_results,
  row.names = FALSE,
  sep = "\t"
)


########################### ## ANOVA check of top models (add_model and inter_model) ###########################
# Top interactive model
int_model <- glmer(
  Fish_Presence ~ Volume * Dist_From_Con_km + (1 | Stream_Name),
  data = data,
  family = binomial
)

# Top additive model
add_model <- glmer(
  Fish_Presence ~ Volume + Dist_From_Con_km + (1 | Stream_Name),
  data = data,
  family = binomial
)





anova(add_model, int_model, test = "Chisq")



# Extract random-effect variance from each model
random_effects <- data.frame(
  Model = c("Additive", "Interactive"),
  Stream_Variance = c(
    as.numeric(VarCorr(add_model)$Stream_Name[1]),
    as.numeric(VarCorr(int_model)$Stream_Name[1])
  ),
  Stream_SD = c(
    attr(VarCorr(add_model)$Stream_Name, "stddev")[1],
    attr(VarCorr(int_model)$Stream_Name, "stddev")[1]
  )
)

random_effects

unique(
  sapply(models_int, function(m) {
    as.numeric(VarCorr(m)$Stream_Name[1])
  })
)


########################### Check Model Parameters ###########################
# Model performance
performance::check_convergence(add_model)            #output of TRUE is good
performance::check_convergence(int_model)        


performance::check_singularity(add_model)
performance::check_singularity(int_model)        #output of FALSE is good (no overfit of random effects)

# Check multicollinearity
check_collinearity(add_model)
check_collinearity(int_model)  #VIF = 6 is okay for an interaction model supposedly

# Check linearity of logit (residual plots)
#simulate residuals using DHARMa package
res_add <- simulateResiduals(add_model)
res_int <- simulateResiduals(int_model)


#diagnostic plots
plot(res_add)
plot(res_int)


#test for structure
testUniformity(res_add)     #Uniformity check -- non sig p value = good (no residuals distribution issues)
testDispersion(res_add)     #Dispersion check -- non sig p value = good (no over- or underdispersion of residuals)
testOutliers(res_add)       #Outliers check   -- no outliers (p=1) = good
testZeroInflation(res_add)  #Zero inflation check -- non sig p value = good (no evidence of zero inflation (i.e., more zeroes than the model expects))

testUniformity(res_int)
testDispersion(res_int)
testOutliers(res_int)
testZeroInflation(res_int)


#check specifically for linearity of logit
plotResiduals(res_add, form = data$Dist_From_Con_km)
plotResiduals(res_add, form = data$Volume)

plotResiduals(res_int, form = data$Dist_From_Con_km)
plotResiduals(res_int, form = data$Volume)



#binned residual plots
plotResiduals(res_add, rank = TRUE)
plotResiduals(res_int, rank = TRUE)


binned_residuals(add_model)       
binned_residuals(int_model)

########################### MArginal Area Under the Curve (Fixed-effects only) ###########################
#fixed effect predicted probabilities
p_add_fix <- predict(add_model, type = "response", re.form = NA)
p_int_fix <- predict(int_model, type = "response", re.form = NA)


#Fixed effect ROC curves
roc_add_fix <- roc(data$Fish_Presence, p_add_fix)
roc_int_fix <- roc(data$Fish_Presence, p_int_fix)

#Fixed effect AUC curves
auc(roc_add_fix)
auc(roc_int_fix)

#Plot
ggroc(list(
  Additive = roc_add_fix,
  Interaction = roc_int_fix
)) +
  scale_color_manual(values = c("blue", "red")) +
  theme_minimal()

### Cross validation
# Identify folds (i.e., streams)
streams <- unique(data$Stream_Name)

#Create storage for results
auc_add <- numeric(length(streams))
auc_int <- numeric(length(streams))

#Loop over streams (leave one stream out type cross validation)
for (i in seq_along(streams)) {
  
  test_stream <- streams[i]
  
  train_data <- data %>% filter(Stream_Name != test_stream)
  test_data  <- data %>% filter(Stream_Name == test_stream)
  
  # fit models
  m_add <- glm(
    Fish_Presence ~ Dist_From_Con_km + Volume,
    family = binomial,
    data = train_data
  )
  
  m_int <- glm(
    Fish_Presence ~ Dist_From_Con_km * Volume,
    family = binomial,
    data = train_data
  )
  
  # predict on held-out stream
  p_add <- predict(m_add, newdata = test_data, type = "response")
  p_int <- predict(m_int, newdata = test_data, type = "response")
  
  # compute AUC for this fold
  auc_add[i] <- auc(test_data$Fish_Presence, p_add)
  auc_int[i] <- auc(test_data$Fish_Presence, p_int)
}

#SUmmarize CV
mean(auc_add)  #gives CV AUC
mean(auc_int)

sd(auc_add)    #gives CV standard deviation
sd(auc_int)

#Difference per fold
auc_diff <- auc_int - auc_add
mean(auc_diff)

table(test_data$Fish_Presence)


########################### Confusion Matrix ###########################
#Youden's J threshold
cut_add <- as.numeric(coords(roc_add_fix, "best", best.method = "youden")[1])     #gives optimal cutoff for each model
cut_int <- as.numeric(coords(roc_int_fix, "best", best.method = "youden")[1])

#Convert prabilities to prediction class for R
pred_add_fix <- ifelse(p_add_fix > cut_add, 1, 0)
pred_int_fix <- ifelse(p_int_fix > cut_int, 1, 0)

#Generate Confusion Matrix
confusionMatrix(
  factor(pred_add_fix),
  factor(data$Fish_Presence),
  positive = "1"
)

confusionMatrix(
  factor(pred_int_fix),
  factor(data$Fish_Presence),
  positive = "1"
)

View(p_add_fix)


########################### Plots ###########################
## ggeffects version
#Generate predictions
pred_dist <- ggpredict(add_model,
                       terms = "Dist_From_Con_km [all]")
pred_vol <- ggpredict(add_model,
                      terms = "Volume [all]")

#Covert to data frame
pred_dist <- as.data.frame(pred_dist)
pred_vol <- as.data.frame(pred_vol)

#Back transform to original units
pred_dist$Dist_km_raw <- pred_dist$x * dist_sd + dist_mean
pred_vol$Vol_raw <- pred_vol$x * vol_sd + vol_mean

#Plot
ggplot(pred_dist,
       aes(x = Dist_km_raw,
           y = predicted)) +
  geom_line(color = "blue", linewidth = 1.2) +
  geom_ribbon(aes(ymin = conf.low,
                  ymax = conf.high),
              alpha = 0.05,
              fill = "blue") +
  labs(x = "Distance from confluence (km)",
       y = "Predicted probability of fish presence") +
  theme_minimal()

ggplot(pred_vol,
       aes(x = Vol_raw,
           y = predicted)) +
  geom_line(color = "darkgreen", linewidth = 1.2) +
  geom_ribbon(aes(ymin = conf.low,
                  ymax = conf.high),
              alpha = 0.05,
              fill = "darkgreen") +
  labs(x = "Volume (m^3)",
       y = "Predicted probability of fish presence") +
  theme_minimal()



##### Superimpose data points
raw_data$Fish_Presence_num <-
  as.numeric(as.character(raw_data$Fish_Presence))

ggplot() +
  
  # Confidence ribbon
  geom_ribbon(data = pred_dist,
              aes(x = Dist_km_raw,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = 0.1,
              fill = "blue") +
  
  # Prediction line
  geom_line(data = pred_dist,
            aes(x = Dist_km_raw,
                y = predicted),
            color = "blue",
            linewidth = 1.2) +
  
  #Raw observations
  geom_point(data = raw_data,
             aes(x = Dist_From_Con_km,
                 y = Fish_Presence_num),
             width = 0,
             height = 0.03,
             alpha = 0.6) +
  
  labs(x = "Distance from confluence (km)",
       y = "Fish presence probability") +
  
  theme_minimal()


ggplot() +
  
  # Confidence ribbon
  geom_ribbon(data = pred_vol,
              aes(x = Vol_raw,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = 0.1,
              fill = "darkgreen") +
  
  # Prediction line
  geom_line(data = pred_vol,
            aes(x = Vol_raw,
                y = predicted),
            color = "darkgreen",
            linewidth = 1.2) +
  
  #Raw observations
  geom_point(data = raw_data,
             aes(x = Volume,
                 y = Fish_Presence_num),
             width = 0,
             height = 0.03,
             alpha = 0.6) +
  
  labs(x = "Volume (m^3)",
       y = "Fish presence probability") +
  
  theme_minimal()


