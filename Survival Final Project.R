#########################################################
#Nicole Lusk, Vani Patel, Jessica Piccari
#Survival Final Project
#11/30/2026
#######################################################
library(here)
library(tidyverse)
library(survival)
library(dplyr)
library(tableone)    
library(ggplot2)
library(mfp)
library(gtsummary)


data <- here("Kidney_Cancer_TCGA.csv") #put this dataset in the same folder as the project and then will work for all 
kc <- read.csv(data)

####### DATA SET ########

#kc <- read.csv("~/Downloads/Kidney_Cancer_TCGA.csv")
head(kc)

#recoding 3 blank stages into NA
kc$stage[kc$stage==""] <- NA
kc$stage <- factor(kc$stage, levels=c("I","II","III","IV"))

#distribution of age to figure if age should be treated as continous or categorical
summary(kc$age_years)
sd(kc$age_years)
quantile(kc$age_years, c(.05,.25,.5,.75,.95))
hist(kc$age_years, main="Age at diagnosis", xlab="Age (years)") #age at diagnosis follows roughly normal distribution with no major outliers, unimodal with peak around 60-65 years


####### Descriptives ########

summary(kc$age_years) #mean, median, quartiles of age
summary(kc$time_days/365.25) #mean, median, quartiles of followup time in years
table(kc$sex) #count of male and females
table(kc$stage, useNA="ifany") #number of patients by cancer stage 
table(kc$event) #count of censoring (0) and deaths (1)
table(kc$stage, kc$event)  #count of censoring (0) and deaths (1)  by cancer stage  
table(kc$sex, kc$event) #count of censoring (0) and deaths (1) by sex

####### Assumptions and Model Fit ########
#Cox Ph model 
# Linearity Assumption of the Log-Hazard in the covariate
#h(t)exp(beta*x)
#fractional polynomial or martingale residuals

#Proportional Hazards Assumption


base.model <- coxph(formula = Surv(time_days/365.25, event) ~ age_years + sex + stage, data = kc)
summary(base.model)
#everything significant except for sex, I think we should leave in the model bc its always of clinical importance

model.red <- coxph(formula = Surv(time_days/365.25, event) ~ age_years + stage, data = kc)
summary(model.red)

#fractional polynomial 
mfp.model <- mfp(Surv(time_days/365.25, event) ~ sex + stage + fp(age_years, df = 4, select=.5),  
                 family = 'cox',data = kc)

mfp.model

#single linear model and final model have the save deviance, the linear age term is best and we will continue with the original model 

sex.stage.interact <- coxph(formula = Surv(time_days/365.25, event) ~ age_years + sex + stage + sex*stage, data = kc)
summary(sex.stage.interact)
#interaction not significant

age.stage.interact <- coxph(formula = Surv(time_days/365.25, event) ~ age_years + sex + stage + age_years*stage, data = kc)
summary(age.stage.interact)
#interaction not significant 
#stick with base.model


base.model %>%
  tbl_regression(exponentiate = TRUE) %>%
  bold_p(t = 0.05) %>%
  bold_labels()

#graph of COX PH model 
new <- data.frame(
  stage = levels(kc$stage),                # I, II, III, IV (check the order/labels)
  sex = "Female",                          # hold sex fixed at one level
  age_years = mean(kc$age_years)           # hold age at its mean
)

sf <- survfit(base.model, newdata = new)

dev.off()
plot(sf, col = c("red", "blue", "darkgreen", "purple"), lwd = 2,
     conf.int = FALSE,
     xlab = "Recurrence Time (years)",
     ylab = "Survival Probability")
title(main = "Survival Estimates from Cox Model by Stage")
legend("bottomleft", legend = levels(kc$stage),
       col = c("red", "blue", "darkgreen", "purple"), lwd = 2,
       title = "Stage")


####### Final Model ########
#JESS TO DO : TEST PH ASSUMPTION 
# SENSITIVITY ANALYSIS

# Test Proportional Hazards of all predictors
## this is done using scaled schoenfeld residuals
zph.fit <- cox.zph(base.model, transform = "km", terms=TRUE, singledf=FALSE, global=TRUE)
zph.fit
par(mfrow=c(2,2))
plot(zph.fit)

## note proportional hazards holds for age and sex (p=0.27 and 0.85 respectively), but not for stage (p < 0.0001) -> consider stratification by stage


# Need to filter kc to remove 3 rows with missing stage values to make residual plotting easier 
kc.cc <- kc %>%
  drop_na(stage)

# redo complete case model
base.model <- coxph(formula = Surv(time_days, event) ~ age_years + sex + stage, data = kc.cc)
summary(base.model)

# Check Functional Form of Continuous Predictors (Age)
## this is done using martingale residuals
base.model.noage <- coxph(formula = Surv(time_days, event) ~ sex + stage, data = kc.cc)
mar.age <- resid(base.model.noage, type = "martingale")

plot(kc.cc$age_years, mar.age, xlab = "Age(years)", ylab = "Martingale Residual")
lines(lowess(kc.cc$age_years, mar.age, iter=0), lty=2)

## this looks close to horizontal, so we'll keep the functional form as linear (this visually confirms what we had from the fractional polynomial model above, where no FPs were significant)


# Identify Influential Subjects
score.r <- resid(base.model, type = "dfbetas")
par(mfrow = c(2,3))
plot(kc.cc$age_years, score.r[,1], xlab="Age", ylab="Influence for Age")
boxplot(score.r[,2] ~ kc.cc$sex, xlab="Sex", ylab="Influence for Sex")
plot(kc.cc$stage, score.r[,3], xlab="Stage(II)", ylab="Influence for Stage II coefficient")
plot(kc.cc$stage, score.r[,4], xlab="Stage(III)", ylab="Influence for Stage III coefficient")
plot(kc.cc$stage, score.r[,5], xlab="Stage(IV)", ylab="Influence for Stage IV coefficient")

# note no particularly influential observations, nothing to warrant further investigation


# Overall Model Fit Assessment
## done using cox-snell residuals
coxsnell.r <- kc.cc$event - resid(base.model, type = "martingale")
fitres <- survfit(Surv(coxsnell.r, kc.cc$event) ~ 1)
plot(fitres$time, -log(fitres$surv), type="s", xlab="Cox-Snell Residuals", ylab="Estimated Cumulative Hazard Function")
abline(0, 1, col = "red", lty = 2)

# the plot seems to follow the reference line relatively closely, until the end/some residual outliers


# Stratify Model by Stage
base.model.strata <- coxph(formula = Surv(time_days, event) ~ age_years + sex + strata(stage), data = kc.cc)
summary(base.model.strata)
## this works but there is no coefficient for stage -> and this is of primary importance so we don't wanna just account for it as a stratification thing

# So next step is to add a time-varying term for stage and time

#these cox.zph justify why we need stage as a time-varying covariate
zph.fit.t <- cox.zph(base.model, transform = "identity")
zph.fit.t

zph.fit.log <- cox.zph(base.model, transform = function(x){log(x)})
zph.fit.log

#fit the time-varying stage model -> used coxph() function documentation to find tt() shortcut for stage, we will use identity transformation first
# first need dummy vars for stage
kc.cc <- kc.cc %>%
  mutate(stageII = as.numeric(stage == "II"), 
        stageIII = as.numeric(stage == "III"),
        stageIV = as.numeric(stage == "IV"))
# fit model, and change time to be in years to make coefficients more interpretable
base.model.tv <- coxph(formula = Surv(time_days, event) ~ age_years + sex + stageII + stageIII + stageIV + tt(stageII) + tt(stageIII) + tt(stageIV), data = kc.cc, tt = function(x, t, ...) x * (t/365.25))
summary(base.model.tv)

# repeat this, but with time log transformation, not linear/identity
base.model.tv.log <- coxph(formula = Surv(time_days, event) ~ age_years + sex + stageII + stageIII + stageIV + tt(stageII) + tt(stageIII) + tt(stageIV), data = kc.cc, tt = function(x, t, ...) x * log(t/365.25))
summary(base.model.tv.log)

# compare a model metric (AIC) to see how identity and log compare
AIC(base.model.tv, base.model.tv.log)
## identity is better, stick with that


