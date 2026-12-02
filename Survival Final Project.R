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


base.model <- coxph(formula = Surv(time_days, event) ~ age_years + sex + stage, data = kc)
summary(base.model)
#everything significant except for sex, I think we should leave in the model bc its always of clinical importance

#fractional polynomial 
mfp.model <- mfp(Surv(time_days, event) ~ sex + stage + fp(age_years, df = 4, select=.5),  
                 family = 'cox',data = kc)

mfp.model

#single linear model and final model have the save deviance, the linear age term is best and we will continue with the original model 

sex.stage.interact <- coxph(formula = Surv(time_days, event) ~ age_years + sex + stage + sex*stage, data = kc)
summary(sex.stage.interact)
#interaction not significant

age.stage.interact <- coxph(formula = Surv(time_days, event) ~ age_years + sex + stage + age_years*stage, data = kc)
summary(age.stage.interact)
#interaction not significant 
#stick with base.model


#graph of COX PH model 
new <- data.frame(
  stage = levels(kc$stage),                # I, II, III, IV (check the order/labels)
  sex = "Female",                          # hold sex fixed at one level
  age_years = mean(kc$age_years)           # hold age at its mean
)

sf <- survfit(base.model, newdata = new)

plot(sf, col = c("red", "blue", "darkgreen", "purple"), lwd = 2,
     conf.int = FALSE,
     xlab = "Recurrence Time (days)",
     ylab = "Survival Probability")
title(main = "Survival Estimates from Cox Model by Stage")
legend("topright", legend = levels(kc$stage),
       col = c("red", "blue", "darkgreen", "purple"), lwd = 2,
       title = "Stage")


####### Final Model ########
#JESS TO DO : TEST PH ASSUMPTION 
# SENSITIVITY ANALYSIS
