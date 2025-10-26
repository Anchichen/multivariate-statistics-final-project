source("https://edin.ac/3DzLb4g")
get_my_data("B267038")

# load package
library(lme4)
library(dplyr)
library(ggplot2)
library(tidyverse)
library(performance)
library(pbkrtest)
library(HLMdiag)
library(effects)
library(broom.mixed)

# Ensure reproducibility
set.seed(8675309)

## Part A ##

# Inspect data
head(cbtmodes)

# Confirm structure and types
str(cbtmodes)

# ensure variables types
cbtmodes <- cbtmodes |>
  mutate(
    visit   = as.numeric(visit),
    clinic  = factor(clinic),
    patient = factor(patient),
    tmode = factor(
      tmode,
      levels = c(1, 2, 3),
      labels = c("in_person", "online_chat", "telephone")
    )
  )

summary(cbtmodes)

# Check missingness by therapy mode and by visit
table(is.na(cbtmodes$RSES), cbtmodes$tmode,
      dnn = c("RSES missing", "Therapy mode"))
table(is.na(cbtmodes$RSES), cbtmodes$visit,
      dnn = c("RSES missing", "Visit number"))

## Double check no weird typos or numbers
# Check that ‘visit’ and ‘months’ only take the expected values
table(cbtmodes$visit)
table(cbtmodes$months)

# Look for any out‐of‐range values on RSES and activity
range(cbtmodes$RSES, na.rm = TRUE)
range(cbtmodes$activity)

## Data description 
# How many unique patients? 513
n_distinct(cbtmodes$patient)

# How many clinics? 15
n_distinct(cbtmodes$clinic)

# How many patients for each clinic?
cbtmodes |>
  group_by(clinic) |>
  summarise(n_patients = n_distinct(patient))

# How many observations per patient? 20 patients only have 5 visits.
cbtmodes |>
  filter(!is.na(RSES)) |>
  count(patient, name = "n_obs") |> 
  count(n_obs, name = "n_patients")

## Distribution of therapy mode

# 1. Counts and proportions of patients by mode
mode_dist_pat <- cbtmodes |>
  distinct(patient, tmode) |>
  count(tmode, name = "n_patients") |>
  mutate(prop_pat = n_patients / sum(n_patients))

mode_dist_pat

# Bar‐plot of patient distribution by mode - the same 
ggplot(mode_dist_pat, aes(x = tmode, y = n_patients, fill=tmode)) +
  geom_col(width = 0.6) +
  labs(
    x = "Therapy mode",
    y = "Number of patients",
    title = "Distribution of patients across therapy modes"
  ) +
  scale_y_continuous(
    breaks = seq(0, max(mode_dist_pat$n_patients), by = 20),
    expand = expansion(mult = c(0, 0.05))
  ) + 
  theme_classic()+
  theme(legend.position = "none")

# 2. Counts and proportions of observations by mode
mode_dist_obs <- cbtmodes |>
  filter(!is.na(RSES)) |>
  count(tmode, name = "n_obs") |>
  mutate(prop_obs = n_obs / sum(n_obs))

mode_dist_obs


# 3. Baseline RSES by mode
cbtmodes |>
  filter(visit == 0) |>
  group_by(tmode) |>
  summarise(
    n    = n(),
    mean = mean(RSES),
    sd   = sd(RSES)
  )

## Plot the data

# 0. Boxplots of baseline (visit 0) RSES by mode (Figure 1)
ggplot(filter(cbtmodes, visit == 0),
       aes(x = tmode, y = RSES, fill = tmode)) +
  geom_boxplot(alpha = 0.8) + 
  stat_summary(fun = mean, geom = "point",
               shape = 23, size = 3, color = "black",
               fill = "white") +
  labs(
    title = "Baseline RSES by Therapy Mode",
    x     = "Therapy Mode",
    y     = "RSES", 
    fill = "Therapy mode", 
    caption = "Boxes = IQR with median at 13 (upper hinge); whiskers = 1.5 × IQR; diamonds = means."
  ) +
  theme_classic()+
  theme(legend.position = "none", plot.caption = element_text(hjust = 0.5, size = 9.3)) 

# 1. Pointrange of mean ± SE at each scheduled visit, by mode (Fiure 2)
ggplot(cbtmodes, aes(x = factor(visit), y = RSES, color = tmode)) +
  stat_summary(fun.data = mean_se, geom = "pointrange", size=0.5, 
               position = position_dodge(width = 0.32)) +
  labs(
    x = "Visit",
    y = "RSES (Mean ± SE)",
    color = "Therapy mode",
    title = "Mean Self-esteem over Visits by Mode"
  ) +
  theme_light() +
  theme(
    plot.caption = element_text(hjust = 0, size = 12)  # hjust=0 for left align, size for readability
  )

# 2. Mean line ± SE ribbon of RSES over months by mode (for reference)
ggplot(cbtmodes, aes(x = months, y = RSES, color = tmode, fill = tmode)) +
  stat_summary(fun.data = mean_se, geom = "ribbon", alpha = 0.3, color = NA) +
  stat_summary(fun = mean, geom = "line", size = 1) +
  labs(
    x = "Months since baseline",
    y = "RSES (Mean ± SE)",
    color = "Therapy mode",
    fill  = "Therapy mode",
    title = "Self-esteem trajectories by therapy mode"
  ) +
  theme_light()

# 3. Individual patient trajectories (random subset), facetted by mode (Appendix)
set.seed(8675309)
cbtmodes |>
  filter(patient %in% sample(unique(patient), 50)) |>
  ggplot(aes(x = months, y = RSES, group = patient, color = tmode)) +
  geom_line(alpha = 0.6) +
  facet_wrap(~ tmode) +
  labs(
    x = "Months since baseline",
    y = "RSES",
    title = "Individual Patient RSES Trajectories (n=50)",
    color = "Mode"
  ) +
  theme_light()+ 
  theme(legend.position = "none") 

# 4. Overall trend with linear smoothers per mode (for reference)
ggplot(cbtmodes, aes(x = months, y = RSES, color = tmode)) +
  geom_smooth(method = "lm", se = FALSE) +
  labs(
    x = "Months since baseline",
    y = "RSES",
    title = "Linear trends of self-esteem by mode",
    color = "Therapy mode"
  ) +
  theme_light()


# 5. See the effect over time for each clinic (Appendix)
ggplot(cbtmodes, aes(x = visit, y = RSES, col = tmode)) +
  stat_summary(
    fun.data = mean_se,     # explicitly supply the summary function
    geom     = "pointrange",
    size     = 0.18
  ) +
  facet_wrap(~ clinic) +
  labs(
    x     = "Visit",
    y     = "RSES",
    title = "Effect over Visits for Each Clinic",
    color = "Therapy mode"
  ) +
  theme_light()+ 
  theme(
    strip.text       = element_text(hjust = 0),
    strip.placement  = "inside",
    # place legend at bottom‑right of plotting area
    legend.position      = c(1, -0.002),
    legend.justification = c(1, 0),
    legend.key.size      = unit(0.9, "lines")
  ) 

### Fit the model
# Full model
cbt_model_max <- lmer(
  RSES ~ age + activity + months * tmode + 
    (1 + months * tmode | clinic) + (1 + months | patient:clinic),
  data = cbtmodes,
  REML = FALSE,
  na.action = na.exclude
)

# Model0
cbt_model0 <- lmer(
  RSES ~ age + activity + months * tmode + 
    (1 + months + tmode | clinic) + (1 + months | patient:clinic),
  data = cbtmodes,
  REML = FALSE,
  na.action = na.exclude
)

# Check Random Effects
VarCorr(cbt_model0)

# Print out the correlation matrix for clinic (Appendix)
print(round(attr(VarCorr(cbt_model0)$clinic, "correlation"), 3))

# Convergent Model
cbt_model_full <- lmer(
  RSES ~ age + activity + months * tmode + 
    (1 + months | clinic) + (1 + months | patient:clinic),
  data = cbtmodes,
  REML = FALSE,
  na.action = na.exclude
)

## Compare models with and without interaction
# Fit the reduced model (no time×mode interaction)
cbt_model_noint <- lmer(
  RSES ~ age + activity + months + tmode +
    (1 + months | clinic) +
    (1 + months | patient:clinic),
  data      = cbtmodes,
  REML      = FALSE,
  na.action = na.exclude
)

# Compare with the full model
anova(cbt_model_noint, cbt_model_full)

## Refit the model with REML
cbt_model <- lmerTest::lmer(
  RSES ~ age + activity + months * tmode + 
    (1 + months | clinic) + (1 + months | patient:clinic),
  data = cbtmodes,
  na.action = na.exclude
)

summary(cbt_model)

### Check Assumptions
## Level‑1 observation residuals: checking linearity, homoscedasticity, and normality
# 1. Basic residuals vs. fitted (linearity & homoscedasticity)
plot(cbt_model)
# 2. Scale–location plot (check for increasing spread)
plot(
  cbt_model,
  form = sqrt(abs(resid(.))) ~ fitted(.),
  type = c("p", "smooth"),
  main = "Scale–Location Plot"
)
# 3. QQ-plot of marginal residuals (normality)
qqnorm(resid(cbt_model), main = "QQ-plot of Residuals");qqline(resid(cbt_model), col = "grey")

## QQ‐plots of Level-2 patient and Level-3 clinic
# 2×2 layout for the four QQ‐plots
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))

# Patient-level intercept
qqnorm(ranef(cbt_model)$`patient:clinic`[, 1], main = "1 | patient"); qqline(ranef(cbt_model)$`patient:clinic`[, 1])
# Patient-level slope
qqnorm(ranef(cbt_model)$`patient:clinic`[, 2], main = "months | patient"); qqline(ranef(cbt_model)$`patient:clinic`[, 2])

# Clinic-level intercept
qqnorm(ranef(cbt_model)$clinic[, 1], main = "1 | clinic"); qqline(ranef(cbt_model)$clinic[, 1])
# Clinic-level slope
qqnorm(ranef(cbt_model)$clinic[, 2], main = "months | clinic"); qqline(ranef(cbt_model)$clinic[, 2])

# reset plotting
par(mfrow = c(1, 1))

## Histograms of Level-2 patient and Level-3 clinic
# 2×2 layout for the four histograms
par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))

# Patient‑level intercepts
hist(ranef(cbt_model)$`patient:clinic`[, 1], main = "1 | patient", xlab = "Intercept BLUP")
# Patient‑level slopes
hist(ranef(cbt_model)$`patient:clinic`[, 2], main = "months | patient", xlab = "Slope BLUP")

# Clinic‑level intercepts
hist(ranef(cbt_model)$clinic[, 1], main = "1 | clinic", xlab = "Intercept BLUP")
# Clinic‑level slopes
hist(ranef(cbt_model)$clinic[, 2], main = "months | clinic", xlab = "Slope BLUP")

# Reset to single‐plot layout
par(mfrow = c(1, 1))


# Multicollinearity check - low correlation
check_collinearity(cbt_model)

# Check influential patient 
inf_patient <- hlm_influence(cbt_model, level = "patient:clinic", data  = cbtmodes)
dotplot_diag(inf_patient$cooksd, index  = seq_along(inf_patient$cooksd), cutoff = "internal") + 
  theme_light()+
  guides(size = "none")

# Check influential clinic
inf_clinic <- hlm_influence(cbt_model, level = "clinic", data  = cbtmodes)
dotplot_diag(inf_clinic$cooksd, index = inf_clinic$clinic, cutoff = "internal") + 
  theme_light()+
  guides(size = "none")


### Interpretation of the model 
# Slopes by mode
library(emmeans)
# 1. Get the trend (slope) of RSES vs months, by mode
slopes_cbt <- emtrends(cbt_model, ~ tmode, var = "months")
summary(slopes_cbt)
# 2. Pairwise tests of slope differences
pairs(slopes_cbt)


### Plot the model
# dotplot to see how each group deviates from the average
dotplot.ranef.mer(ranef(cbt_model))$clinic

# Predicted line with raw data pointrange
library(ggplot2)
efplot <- effect(
  term    = "months * tmode", 
  mod     = cbt_model,
  xlevels = list(months = seq(0, 18, by = 1))
) |>
  as.data.frame()

ggplot() +
  stat_summary(data = cbtmodes, aes(x = months, y = RSES, color = tmode),
    fun.data = mean_se,
    geom = "pointrange", size = 0.7, alpha = 0.6, show.legend = FALSE) +
  # model‐predicted mean line
  geom_line(data = efplot, aes(x = months, y = fit, color = tmode), size = 1.2) +
  scale_x_continuous(
    breaks = seq(0, 18, by = 3),
    labels = seq(0, 18, by = 3)
  ) +
  labs(
    x     = "Months since baseline",
    y     = "RSES",
    color = "Therapy mode",
    title = "Observed RSES and Model-Predicted Trajectories by Mode", 
    caption = "Point-range: observed RSES (mean ± SE); Line: model-predicted RSES trajectories"
  ) +
  theme_light() +
  theme(legend.position = "bottom", plot.caption = element_text(hjust = 0.5, size = 9.5))




## Part B ##
library(lavaan)
library(semPlot)
library(psych)

#Inspect data
head(locus)
str(locus)

# Check Missing data 
# Count of NAs per item
locus |>
  select(starts_with("loc"), starts_with("cope"),
         starts_with("anx"), starts_with("dep")) |>
  summarise(across(everything(), ~ sum(is.na(.))))

# Visualize overall missingness pattern - Heatmap 
naniar::vis_miss(locus |>
                   select(starts_with("loc"), starts_with("cope"),
                          starts_with("anx"), starts_with("dep"))) +
  ggtitle("Item Missingness Heatmap")

# Identify cases missing both predictor (loc/cope) and outcome (anx/dep) blocks
locus %>%
  mutate(
    miss_pred = rowSums(is.na(select(., starts_with("loc"), starts_with("cope")))) > 0,
    miss_out  = rowSums(is.na(select(., starts_with("anx"), starts_with("dep")))) > 0
  ) %>%
  filter(miss_pred & miss_out) %>%
  summarise(n_both = n()) %>%
  print()

# Remove ppt 364 and 559 with no data
locus <- locus |>
  filter(!(ID %in% c(364, 559)))

# Count of NAs per item again
locus |>
  select(starts_with("loc"), starts_with("cope"),
         starts_with("anx"), starts_with("dep")) |>
  summarise(across(everything(), ~ sum(is.na(.))))

# Descriptive statistics (mean, SD, skew, kurtosis)
describe(locus)
multi.hist(locus, global = FALSE)

# Correlation plot
cor(locus |>
      select(starts_with("loc"), starts_with("cope"),
             starts_with("anx"), starts_with("dep")),
    use = "pairwise.complete.obs") |>
  ggcorrplot::ggcorrplot()

# Fit simple models to estimate first
# Prove locus can significantly predict both anx and dep
m_anx <- 'Loc =~ loc1 + loc2 + loc3 + loc4 + loc5 + loc6
          Anx =~ anx1 + anx2 + anx3 + anx4
          Anx ~ Loc'
m_anx_sem <- sem(m_anx, data = locus, std.lv=TRUE, se='bootstrap')
summary(m_anx_sem, ci=TRUE)

m_dep <- 'Loc =~ loc1 + loc2 + loc3 + loc4 + loc5 + loc6
          Dep =~ dep1 + dep2 + dep3 + dep4
          Dep ~ Loc'
m_dep_sem <- sem(m_dep, data = locus, std.lv=TRUE, se='bootstrap')
summary(m_dep_sem, ci=TRUE)

### Test measurement models (CFA) separately
# 1. Locus of Control CFA
locus_model0 <- 'Loc =~ loc1 + loc2 + loc3 + loc4 + loc5 + loc6'
locus_cfa0 <- cfa(locus_model0, data=locus, std.lv = TRUE,
                 estimator="MLR", missing="FIML")

fitmeasures(locus_cfa0)[c("rmsea","srmr","tli","cfi")]
parameterEstimates(locus_cfa0, standardized=TRUE)

# Modification of locus_cfa
# loc3 ~~ loc4 has sepc.all 0.690 (>0.25)
modindices(locus_cfa0, sort.=TRUE) |> head()

# Refit locus_cfa allowing loc3 ~~ loc4 residuals to correlate
locus_model <- 'Loc =~ loc1 + loc2 + loc3 + loc4 + loc5 + loc6
                loc3 ~~ loc4'

locus_cfa <- cfa(locus_model, data=locus, std.lv = TRUE,
                         estimator="MLR", missing="FIML")
fitmeasures(locus_cfa)[c("rmsea","srmr","tli","cfi")]
parameterEstimates(locus_cfa, standardized=TRUE)
summary(locus_cfa, fit.measures=TRUE, standardized=TRUE)

# 2. Coping Strategies CFA
cope_model0 <- 'Cope =~ cope1 + cope2 + cope3 + cope4'
cope_cfa0 <- cfa(cope_model0, data=locus, std.lv = TRUE,
                estimator="MLR", missing="FIML")

fitmeasures(cope_cfa0)[c("rmsea","srmr","tli","cfi")]
parameterEstimates(cope_cfa0, standardized=TRUE)

# Modification of cope_cfa
# cope1 ~~ cope2 has sepc.all 0.338 (>0.25)
modindices(cope_cfa0, sort.=TRUE) |> head()

# Refit cope_cfa allowing cope1 ~~ cope2 residuals to correlate
cope_model <- 'Cope =~ cope1 + cope2 + cope3 + cope4
                       cope1 ~~ cope2'
cope_cfa <- cfa(cope_model, data=locus, std.lv = TRUE,
                        estimator="MLR", missing="FIML")

fitmeasures(cope_cfa)[c("rmsea","srmr","tli","cfi")]
parameterEstimates(cope_cfa, standardized=TRUE)
summary(cope_cfa, fit.measures=TRUE, standardized=TRUE)

# 3. Anxiety CFA
anx_model0 <- 'Anx =~ anx1 + anx2 + anx3 + anx4'
anx_cfa0 <- cfa(anx_model0, data=locus, std.lv = TRUE,
                estimator="MLR", missing="FIML")

fitmeasures(anx_cfa0)[c("rmsea","srmr","tli","cfi")]
parameterEstimates(anx_cfa0, standardized=TRUE)

# Modification of anx_cfa
# Refit anx_cfa allowing anx3 ~~ anx4 residuals to correlate
modindices(anx_cfa0, sort.=TRUE) |> head()

# Refit anx_cfa allowing anx3 ~~ anx4 residuals to correlate
anx_model <- 'Anx =~ anx1 + anx2 + anx3 + anx4
              anx3 ~~ anx4'
anx_cfa <- cfa(anx_model, data = locus, std.lv = TRUE,
               estimator = "MLR", missing   = "FIML")
fitmeasures(anx_cfa)[c("rmsea","srmr","cfi","tli")]
parameterEstimates(anx_cfa, standardized=TRUE)
summary(anx_cfa, fit.measures=TRUE, standardized=TRUE)

# 4. Depression CFA
dep_model <- 'Dep =~ dep1 + dep2 + dep3 + dep4'
dep_cfa <- cfa(dep_model, data=locus, std.lv = TRUE,
                estimator="MLR", missing="FIML")

fitmeasures(dep_cfa)[c("rmsea","srmr","tli","cfi")]
parameterEstimates(dep_cfa, standardized=TRUE)
summary(dep_cfa, fit.measures=TRUE, standardized=TRUE)

# 5. Combined Internalising Problems CFA
int_model0 <- '
  Anx =~ anx1 + anx2 + anx3 + anx4
  Dep =~ dep1 + dep2 + dep3 + dep4
  Anx ~~ Dep
'
int_cfa0 <- cfa(int_model0, data=locus, std.lv = TRUE,
                estimator="MLR", missing="FIML")

fitmeasures(int_cfa0)[c("rmsea","srmr","tli","cfi")]
parameterEstimates(int_cfa0, standardized=TRUE)

# Modification of int_cfa
# Refit int_cfa allowing dep1 ~~ dep2 residuals to correlate
modindices(int_cfa0, sort.=TRUE) |> head()

int_model <- '
  Anx =~ anx1 + anx2 + anx3 + anx4
  Dep =~ dep1 + dep2 + dep3 + dep4
  Anx ~~ Dep
  dep1 ~~ dep2
  anx3 ~~ anx4
'
int_cfa <- cfa(int_model, data = locus, std.lv = TRUE,
               estimator = "MLR", missing = "FIML")
fitmeasures(int_cfa)[c("rmsea","srmr","tli","cfi")]
parameterEstimates(int_cfa, standardized=TRUE)
summary(int_cfa, fit.measures=TRUE, standardized=TRUE)

### Full SEM Mediation Model
SEM_model <- '
  # Measurement
  Loc  =~ loc1 + loc2 + loc3 + loc4 + loc5 + loc6
  Cope =~ cope1 + cope2 + cope3 + cope4
  Anx  =~ anx1  + anx2  + anx3  + anx4
  Dep  =~ dep1  + dep2  + dep3  + dep4
  
  # Residual covariances added for improved fit
  loc3 ~~ loc4
  cope1 ~~ cope2
  anx3  ~~ anx4
  dep1 ~~ dep2
  
  # Inter-factor correlation
  Anx  ~~ Dep

  # Structural
  Anx  ~ c1*Loc + b1*Cope
  Dep  ~ c2*Loc + b2*Cope
  Cope ~ a*Loc

  # Indirect & total effects
  ind_Anx   := a * b1
  ind_Dep   := a * b2
  total_Anx := c1 + ind_Anx
  total_Dep := c2 + ind_Dep
'
SEM_fit <- sem(SEM_model, data = locus, estimator = "ML", missing = "FIML",
               se = "bootstrap", std.lv = TRUE)

fitmeasures(SEM_fit)[c("rmsea","srmr","tli","cfi")]
parameterestimates(SEM_fit)
summary(SEM_fit, fit.measures=T, standardized=T, ci=TRUE)

# Visualise SEM path diagram
semPlot::semPaths(SEM_fit,
                  whatLabels = "est",
                  layout = "tree",
                  rotation = 2,
                  style = "ram",
                  edge.label.cex = 1.1,
                  sizeMan = 6,
                  sizeLat = 8,
                  residuals = FALSE,
                  intercepts = FALSE)

# SEM graph with residuals
semPlot::semPaths(SEM_fit,
                  whatLabels = "est",
                  layout = "tree2",
                  rotation = 2,
                  style = "ram",
                  edge.label.cex = 1.1,
                  sizeMan = 6,
                  sizeLat = 8,
                  intercepts = FALSE)
