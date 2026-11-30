rm(list=ls())

library(haven)
library(survey)
library(dplyr)
getwd()
data_orig=read_sas("Data/ticopublic.sas7bdat")

summary(data_orig)
data=data_orig%>%select(t2dthd90,dthd90,active,treatment,DRUG_COMBO,npid,pid)
head(data)
data=data%>%mutate(trial=case_when(grepl("A",treatment)==T~"A",
                                         grepl("B",treatment)==T~"B",
                                         grepl("C",treatment)==T~"C",
                                         grepl("D",treatment)==T~"D",
                                         grepl("E",treatment)==T~"E",
                                         grepl("F",treatment)==T~"F"),
                         trt=active)%>%
  filter(trial!="F")
data$trial=as.factor(data$trial)
data%>%group_by(DRUG_COMBO)%>%summarize(n=n())
unique(data$DRUG_COMBO)

data_orig%>%group_by(dc)%>%summarize(n=n())

data=data%>%mutate(DRUG_COMBO=case_when(DRUG_COMBO=="DEF"~"DE",
                                        DRUG_COMBO=="EF"~"E",
                                        DRUG_COMBO=="DF"~"D",
                                        DRUG_COMBO=="BC"|DRUG_COMBO=="DE"|DRUG_COMBO=="D"|DRUG_COMBO=="A"|
                                          DRUG_COMBO=="E"|DRUG_COMBO=="BCD"|DRUG_COMBO=="B"|DRUG_COMBO=="C"
                                        ~DRUG_COMBO))
unique(data$DRUG_COMBO)
data%>%group_by(DRUG_COMBO)%>%summarize(n=n())
data=data%>%mutate(period=case_when(DRUG_COMBO=="A"~1,
                                        DRUG_COMBO=="B"~2,
                                        DRUG_COMBO=="BC"~3,
                                        DRUG_COMBO=="C"~4,
                                        DRUG_COMBO=="BCD"~5,
                                        DRUG_COMBO=="D"~6,
                                        DRUG_COMBO=="DE"~7,
                                        DRUG_COMBO=="E"~8))


data=data%>%mutate(n_trials=case_when(DRUG_COMBO=="A"|DRUG_COMBO=="B"|DRUG_COMBO=="C"|
                                      DRUG_COMBO=="D"|DRUG_COMBO=="E"~1,
                                    DRUG_COMBO=="BC"|DRUG_COMBO=="DE"~2,
                                    DRUG_COMBO=="BCD"~3))%>%
  mutate(trt=active)
data$placebo=ifelse(data$active==1,0,1)

head(data)
t2dth90=data%>%select(t2dthd90,dthd90, placebo,trt,trial,n_trials,period)
head(t2dth90)
str(t2dth90)

library(survival)
#un-weighted
model_unweighted=coxph(Surv(t2dthd90, dthd90)~trt+strata(trial),data=t2dth90)
summary(model_unweighted)

#weighted
t2dth90=t2dth90%>%mutate(weighting=case_when(placebo==1~n_trials,placebo==0~1))
dt2dth90<-svydesign(id=~1, weights=~weighting, data=t2dth90)
model_weighted=svycoxph(Surv(t2dthd90,dthd90)~trt+strata(trial),design=dt2dth90)
summary(model_weighted)

#unique combination of eligible trials
model_uniquecombi=coxph(Surv(t2dthd90, dthd90)~trt+strata(period),data=t2dth90)
summary(model_uniquecombi)

#### Estimated LHR and CI for (1) each treatment (2) pooled using the three approaches ####
head(data)
library(stringr)
data_A=data%>%filter(trial=="A"&trt==1|trt==0 &str_detect(DRUG_COMBO,"A"))
data_B=data%>%filter(trial=="B"&trt==1|trt==0 &str_detect(DRUG_COMBO,"B"))
data_C=data%>%filter(trial=="C"&trt==1|trt==0 &str_detect(DRUG_COMBO,"C"))
data_D=data%>%filter(trial=="D"&trt==1|trt==0 &str_detect(DRUG_COMBO,"D"))
data_E=data%>%filter(trial=="E"&trt==1|trt==0 &str_detect(DRUG_COMBO,"E"))

dthc_A=sum(data_A$dthd90==1)   
dthc_B=sum(data_B$dthd90==1)
dthc_C=sum(data_C$dthd90==1)
dthc_D=sum(data_D$dthd90==1)
dthc_E=sum(data_E$dthd90==1)
dthc_p=sum(data$dthd90==1)

# Death event counts by treatment/control status for each dataset
dthc_A_trt=sum(data_A$dthd90==1 & data_A$trt==1)
dthc_A_ctrl=sum(data_A$dthd90==1 & data_A$trt==0)
dthc_B_trt=sum(data_B$dthd90==1 & data_B$trt==1)
dthc_B_ctrl=sum(data_B$dthd90==1 & data_B$trt==0)
dthc_C_trt=sum(data_C$dthd90==1 & data_C$trt==1)
dthc_C_ctrl=sum(data_C$dthd90==1 & data_C$trt==0)
dthc_D_trt=sum(data_D$dthd90==1 & data_D$trt==1)
dthc_D_ctrl=sum(data_D$dthd90==1 & data_D$trt==0)
dthc_E_trt=sum(data_E$dthd90==1 & data_E$trt==1)
dthc_E_ctrl=sum(data_E$dthd90==1 & data_E$trt==0)
dthc_pooled_trt=sum(data$dthd90==1 & data$trt==1)
dthc_pooled_ctrl=sum(data$dthd90==1 & data$trt==0)

# Print summary table
cat("\nDeath Event Counts by Treatment Status:\n")
cat("========================================\n")
cat(sprintf("Dataset A: Treatment = %d, Control = %d, Total = %d\n", dthc_A_trt, dthc_A_ctrl, dthc_A))
cat(sprintf("Dataset B: Treatment = %d, Control = %d, Total = %d\n", dthc_B_trt, dthc_B_ctrl, dthc_B))
cat(sprintf("Dataset C: Treatment = %d, Control = %d, Total = %d\n", dthc_C_trt, dthc_C_ctrl, dthc_C))
cat(sprintf("Dataset D: Treatment = %d, Control = %d, Total = %d\n", dthc_D_trt, dthc_D_ctrl, dthc_D))
cat(sprintf("Dataset E: Treatment = %d, Control = %d, Total = %d\n", dthc_E_trt, dthc_E_ctrl, dthc_E))
cat(sprintf("Pooled:    Treatment = %d, Control = %d, Total = %d\n", dthc_pooled_trt, dthc_pooled_ctrl, dthc_p))
cat("========================================\n")

# Total sample sizes by treatment/control status for each dataset
n_A_trt=sum(data_A$trt==1)
n_A_ctrl=sum(data_A$trt==0)
n_B_trt=sum(data_B$trt==1)
n_B_ctrl=sum(data_B$trt==0)
n_C_trt=sum(data_C$trt==1)
n_C_ctrl=sum(data_C$trt==0)
n_D_trt=sum(data_D$trt==1)
n_D_ctrl=sum(data_D$trt==0)
n_E_trt=sum(data_E$trt==1)
n_E_ctrl=sum(data_E$trt==0)
n_pooled_trt=sum(data$trt==1)
n_pooled_ctrl=sum(data$trt==0)

model_A=coxph(Surv(t2dthd90, dthd90)~trt,data=data_A)
summary(model_A)
model_B=coxph(Surv(t2dthd90, dthd90)~trt,data=data_B)
summary(model_B)
model_C=coxph(Surv(t2dthd90, dthd90)~trt,data=data_C)
summary(model_C)
model_D=coxph(Surv(t2dthd90, dthd90)~trt,data=data_D)
summary(model_D)
model_E=coxph(Surv(t2dthd90, dthd90)~trt,data=data_E)
summary(model_E)

models=list(model_A,model_B,model_C,model_D,model_E)
getcoefs=function(models){
  results <- lapply(models, function(model) {
  coefs <- summary(model)$coefficients
  conf  <- summary(model)$conf.int
  
  tibble(
    n        = model$n,
    estimate = coefs["trt", "exp(coef)"],
    se=coefs["trt","se(coef)"],
    lower_95 = conf["trt","lower .95"],
    upper_95 = conf["trt","upper .95"],
    p_value  = coefs["trt", "Pr(>|z|)"]
  )
})
  return (results)
}
# Combine results into a single data frame
individual_results <- bind_rows(getcoefs(models), .id = "model_id")

individual_results$label=c("Bamlanivimab",
                         "Sotrovimab",
                         "Amubarvimab-romlusevimab",
                         "Tixagevimab-cilgavimab",
                         "Ensovibep")
individual_results$type="individual trial"

# Add treatment and placebo columns with format "events (total)"
individual_results$treatment_str=c(
  sprintf("%d (%d)", dthc_A_trt, n_A_trt),
  sprintf("%d (%d)", dthc_B_trt, n_B_trt),
  sprintf("%d (%d)", dthc_C_trt, n_C_trt),
  sprintf("%d (%d)", dthc_D_trt, n_D_trt),
  sprintf("%d (%d)", dthc_E_trt, n_E_trt)
)
individual_results$placebo_str=c(
  sprintf("%d (%d)", dthc_A_ctrl, n_A_ctrl),
  sprintf("%d (%d)", dthc_B_ctrl, n_B_ctrl),
  sprintf("%d (%d)", dthc_C_ctrl, n_C_ctrl),
  sprintf("%d (%d)", dthc_D_ctrl, n_D_ctrl),
  sprintf("%d (%d)", dthc_E_ctrl, n_E_ctrl)
)

pooled_models=list(model_unweighted,model_uniquecombi,model_weighted)
pooled_results <- bind_rows(getcoefs(pooled_models), .id = "model_id")
pooled_results$label=c("Unweighted",
                         "Stratification by time period",
                         "Weighted")
pooled_results$label=c("Unweighted",
                       "Stratification by time period",
                       "Weighted")
pooled_results$type="Pooled across trials"

# Add treatment and placebo columns for pooled results
pooled_results$treatment_str=sprintf("%d (%d)", dthc_pooled_trt, n_pooled_trt)
pooled_results$placebo_str=sprintf("%d (%d)", dthc_pooled_ctrl, n_pooled_ctrl)

tico_results=rbind(individual_results,pooled_results)%>%mutate(yi=estimate,sei=se)
tico_results[,c(3:7)]=round(tico_results[,c(3:7)],2)
tico_results <- tico_results %>%
  mutate(
    HR        = estimate,
    HR_lower  = lower_95,
    HR_upper  = upper_95,
    HR_str    = sprintf("%.2f (%.2f–%.2f)", HR, HR_lower, HR_upper),
    p_str     = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value))
  )

write.csv(tico_results,"tico_results.csv",row.names=F)
