rm(list=ls())

#### MSI: set seed and number of simulations per slurm task ####
seed=as.numeric(Sys.getenv("seed"))
task_id=as.numeric(Sys.getenv("task_id"))

set.seed(seed)
nsims=2

#### Local####
#set.seed(123)
#nsims=6

#### load libraries and set seed ####
library(dplyr)
library(simsurv)
library(survey)


#### helper function ####
# Design 1: A(1-3), B(3-6), C(4-7), D(5-8), E(6-9), F(9-11)
design1=data.frame(period=1:11,
                     trial_combo=I(list(c("A"),
                                        c("A"),
                                        c("A","B"),
                                        c("B","C"),
                                        c("B","C","D"),
                                        c("B","C","D","E"),
                                        c("C","D","E"),
                                        c("D","E"),
                                        c("E","F"),
                                        c("F"),
                                        c("F")))
                     )

# Design 2: A(1-11), B(3-11), C(5-11), D(7-11), E(9-11)
design2=data.frame(period=1:11,
                     trial_combo=I(list(c("A"),
                                        c("A"),
                                        c("A","B"),
                                        c("A","B"),
                                        c("A","B","C"),
                                        c("A","B","C"),
                                        c("A","B","C","D"),
                                        c("A","B","C","D"),
                                        c("A","B","C","D","E"),
                                        c("A","B","C","D","E"),
                                        c("A","B","C","D","E")))
)

# Design 3: A(1-3), B(3-5), C(5-7), D(7-9), E(9-11)
design3=data.frame(period=1:11,
                     trial_combo=I(list(c("A"),
                                        c("A"),
                                        c("A","B"),
                                        c("B"),
                                        c("B","C"),
                                        c("C"),
                                        c("C","D"),
                                        c("D"),
                                        c("D","E"),
                                        c("E"),
                                        c("E")))
)

# Design 4: mirrors Design 1, but B starts 95% through period 3, D starts 95% through
#   period 5, and C ends / F starts 95% through period 8.
# combo_95 = dominant allocation (first 95% of period); combo_5 = tail allocation (last 5%).
#   Period 3: main = A only; tail (B just opened) = A,B.
#   Period 5: main = B,C only; tail (D just opened) = B,C,D.
#   Period 8: main = C,D,E (C still open); tail (C ended, F opened) = D,E,F.
design4=data.frame(period=1:11,
                     trial_combo=I(list(c("A"),
                                        c("A"),
                                        c("A"),           # period 3: dominant = A only
                                        c("B","C"),
                                        c("B","C"),       # period 5: dominant = B,C only
                                        c("B","C","D","E"),
                                        c("C","D","E"),
                                        c("C","D","E"),   # period 8: C runs through 95%
                                        c("E","F"),
                                        c("F"),
                                        c("F"))),
                     combo_5=I(list(character(0),
                                    character(0),
                                    c("A","B"),           # period 3 tail: B just opened
                                    character(0),
                                    c("B","C","D"),       # period 5 tail: D just opened
                                    character(0),
                                    character(0),
                                    c("D","E","F"),       # period 8 tail: C ended, F opened
                                    character(0),
                                    character(0),
                                    character(0))),
                     combo_95=I(list(character(0),
                                     character(0),
                                     c("A"),              # period 3 main: B not yet open
                                     character(0),
                                     c("B","C"),          # period 5 main: D not yet open
                                     character(0),
                                     character(0),
                                     c("C","D","E"),      # period 8 main: C open, F not yet
                                     character(0),
                                     character(0),
                                     character(0)))
)

design_list=list(design1,design2,design3,design4)

assignGroup=function(s_index){
          s=s_index

          data <- data.frame(
            id = rep(NA_integer_, 3000),
            period = rep(NA_integer_, 3000),
            trial = rep(NA_character_, 3000),
            placebo = rep(NA, 3000),
            n_trials = rep(NA_real_, 3000),
            stringsAsFactors = FALSE
          )

          data$id=c(1:3000)
          data$period=sort(rep(1:11, length.out=3000))
          design=design_list[[s]]


          for (p in 1:11) {
            rows <- which(data$period == p)
            trials <- design$trial_combo[[p]]
            all_arms <- c(trials, "placebo")
            group_assignments <- rep(all_arms, length.out = length(rows))
            group_assignments <- sample(group_assignments)
            data$placebo[rows] <- ifelse(group_assignments == "placebo", 1, 0)
            data$trial[rows] <- ifelse(group_assignments == "placebo",
                                       sample(trials, sum(group_assignments == "placebo"),replace = TRUE),
                                       group_assignments)
            data$n_trials[rows] <- length(trials)
          }


          if (s== 4) {
            for (p in c(3, 5, 8)) {
              rows <- which(data$period == p)
              rows_5 <- sample(rows, 5)
              rows_95 <- setdiff(rows, rows_5)

              for (grp in list(
                list(rows = rows_5, combo = design$combo_5[[p]]),
                list(rows = rows_95, combo = design$combo_95[[p]])
              )) {
                arms <- c(grp$combo, "placebo")
                group_assign <- sample(rep(arms, length.out = length(grp$rows)))
                placebo_flag <- group_assign == "placebo"

                data$placebo[grp$rows] <- as.integer(placebo_flag)
                data$trial[grp$rows] <- ifelse(
                  placebo_flag,
                  sample(grp$combo, sum(placebo_flag), replace = TRUE),
                  group_assign
                )
                data$n_trials[grp$rows] <- length(grp$combo)
              }
            }
          }

  return(data)
}


make_trt_counts=function(s_index){
  assignGroup(s_index)%>%
    mutate(treatment=ifelse(placebo==1,"Control",paste("Treatment",trial)))%>%
    group_by(treatment)%>%summarise(n=n())
}

N_participants=make_trt_counts(1)%>%rename(design1=n)%>%
  left_join(make_trt_counts(2),by="treatment")%>%rename(design2=n)%>%
  left_join(make_trt_counts(3),by="treatment")%>%rename(design3=n)%>%
  left_join(make_trt_counts(4),by="treatment")%>%rename(design4=n)



#### run simulation ####
betas=data.frame(
  nsims=numeric(),
  design=character(),
  slope=numeric(),
  model=character(),
  beta=numeric()
)

#specify variations of the time effect on mortality rate
slope_list=list(c(0.0111, 0.0444, 0.1389, 0.3333,
                    0.5000, 0.3333, 0.1389, 0.0444, 0.0111, 0.0000),
                c(-0.0500, -0.1000, -0.1500, -0.2000, -0.2500,
                    -0.3000, -0.3500, -0.4000, -0.4500, -0.5000),
                rep(0,10))

#==========CHECK SHAPE OF TIME EFFECT
# plot(slope_list[[1]], type = "b")
# plot(slope_list[[2]], type = "b")
# axis(2, at = seq(0, 0.356, by = 0.01))
# axis(1,at=seq(1,11,by=1))

for (i in 1:nsims){
  print(paste("Simulation",i))
  sim_index=c(1:nsims)[i]
  
  #randomization
  for (s_index in 1:4){
    for (slope_index in 1:3){
      slope=slope_list[[slope_index]]
      
      #randomization
      data=assignGroup(s_index)
      
      #add indicator variables for period
      data=data%>%mutate(
        period2  = as.numeric(period == 2),
        period3  = as.numeric(period == 3),
        period4  = as.numeric(period == 4),
        period5  = as.numeric(period == 5),
        period6  = as.numeric(period == 6),
        period7  = as.numeric(period == 7),
        period8  = as.numeric(period == 8),
        period9  = as.numeric(period == 9),
        period10 = as.numeric(period == 10),
        period11 = as.numeric(period == 11)
      )
      
      #generate survival data
      t2dth90=data.frame(
        id=integer(),
        period=integer(),
        trial=integer(),
        placebo=numeric(),
        n_trials=numeric(),
        trt=numeric(),
        eventtime=numeric(),
        status=numeric()
      )
      
      total_trials=unique(data$trial)
      for (g in 1:length(total_trials)){ #there are 6 total trials for each design
        covs=data%>%filter(trial==total_trials[g])
        covs$trt=ifelse(covs$placebo==0,1,0)
        covs_clean=covs%>%select(-trial,-period,-placebo,-n_trials)%>%relocate(trt,.before=2)
        pars <- c(
          trt = -0.3,
          setNames(slope_list[[slope_index]],
                   paste0("period", 2:(length(slope_list[[slope_index]]) + 1)))
        )
        times=simsurv(dist='weibull',
                      lambdas=0.007,
                      gammas=0.9,
                      x=covs_clean,
                      betas=pars,
                      maxt=90)
        dth_ind=cbind(covs,times[,c("eventtime","status")])
        t2dth90=rbind(t2dth90,dth_ind)
      }
      
      t2dth90$period=as.factor(t2dth90$period)
      #un-weighted
      model_unweighted=coxph(Surv(eventtime, status)~trt+strata(trial),data=t2dth90)
      
      #weighted
      t2dth90=t2dth90%>%mutate(weighting=case_when(placebo==1~n_trials,placebo==0~1))
      dt2dth90<-svydesign(id=~1, weights=~weighting, data=t2dth90)
      model_weighted=svycoxph(Surv(eventtime,status)~trt+strata(trial),design=dt2dth90)
      
      #unique combination of eligible trials
      model_uniquecombi=coxph(Surv(eventtime, status)~trt+strata(period),data=t2dth90)
      
      #get betas
      beta_weighted=summary(model_weighted)$coefficients[,c("coef")][1]
      beta_unweighted=summary(model_unweighted)$coefficients[,c("coef")][1]
      beta_uniquecombi=summary(model_uniquecombi)$coefficients[,c("coef")][1]
      
      #get coverage
      coverage_weighted=ifelse(exp(-0.3)>=summary(model_weighted)$conf.int[3]&&
                                 exp(-0.3)<=summary(model_weighted)$conf.int[4],1,0)
      coverage_unweighted=ifelse(exp(-0.3)>=summary(model_unweighted)$conf.int[3]&&
                                   exp(-0.3)<=summary(model_unweighted)$conf.int[4],1,0)
      coverage_uniquecombi=ifelse(exp(-0.3)>=summary(model_uniquecombi)$conf.int[3]&&
                                    exp(-0.3)<=summary(model_uniquecombi)$conf.int[4],1,0)
      
      beta_add=t(data.frame(c(sim_index,slope_index,"unweighted",beta_unweighted,coverage_unweighted),
                            c(sim_index,slope_index,"weighted",beta_weighted,coverage_weighted),
                            c(sim_index,slope_index,"uniquecombi",beta_uniquecombi,coverage_uniquecombi)))
      row.names(beta_add)=NULL
      colnames(beta_add)=c("nsims","slope_index","model","beta0","coverage")
      beta_add=as.data.frame(beta_add)
      beta_add$design=s_index
      betas=rbind(betas,beta_add)
      
    }
    
  }
  
}


#### MSI: export betas ####
setwd("") #set for your directory
write.csv(betas,paste0(task_id,".csv"),row.names = F)
saveRDS(betas, paste0(task_id,".rds"))

#### Local: export betas ####
#setwd("")
#write.csv(betas,"betas_local.csv",row.names = F)
#saveRDS(betas, "betas_local.rds")





