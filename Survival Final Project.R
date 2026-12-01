#########################################################
#Nicole Lusk, Vani Patel, Jessica Piccari
#Survival Final Project
#11/30/2026
#######################################################

####### DATA SET ########

library(tidyverse)
library(survival)
library(dplyr)
library(tableone)    
library(ggplot2)

kc <- read.csv("~/Downloads/Kidney_Cancer_TCGA.csv")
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





####### Final Model ########


