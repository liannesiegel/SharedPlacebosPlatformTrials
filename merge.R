setwd("/users/0/lei/TICO_weighting/Output_v2")


data=data.frame(
  nsims=numeric(),
  scenario=character(),
  slope=numeric(),
  model=character(),
  beta=numeric(),
  coverage=numeric()
)

library(stringr)
a=0
for (i in 0:1999){
  if (file.exists(paste0(i,".rds"))) {
    print(i)
    data_ind=readRDS(file=paste0(i,".rds"))
    data=rbind(data,data_ind)
    a=a+1
  }
}

setwd("/users/0/lei/TICO_weighting/Results_v2")
saveRDS(data,"betas_MSI.rds")


