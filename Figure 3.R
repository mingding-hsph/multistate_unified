library(dplyr)
library(survival)

#install.packages("epimdr")

library(epimdr)

data(flu)

N_flu <- 763

#day: since beginning of outbreak
#cases: number of sick children

flu <- flu %>%
  rename(I_flu=cases)

#####step 1. choose the correct r 

r_max<-N_flu/(colSums(flu)[2])  ##this is the max r that the total recovery is smaller than sample size

r_values <- data.frame(seq(from = 0, to = r_max, by = 0.001))
colnames(r_values)=c("recover_r")

for (r_num in 1:(nrow(r_values)-1)) {
  
  flu$R_flu<-round(flu$I_flu*(r_values$recover_r[r_num]),0)
  
  flu$new_case<-NA
  
  flu$new_case[1]<-3
  
  for (i in 2:nrow(flu)) {
    flu$new_case[i]=flu$I_flu[i]-(flu$I_flu[i-1]-flu$R_flu[i-1])
    
    if (flu$new_case[i]<0){
      flu$new_case[i]=0}
  }
  
  flu$I_pct<-flu$I_flu/N_flu
  
  ##change from aggregated data to individual-level data
  
  agg <- data.frame(
    group = flu$day,
    count = flu$new_case
  )
  
  flu_person <- agg[rep(seq_len(nrow(agg)), agg$count), ]
  flu_person$count <- NULL
  flu_person$flu_incidence<-1
  
  flu_person <- flu_person %>%
    rename(tte=group)
  
  ##create non-cases
  
  noncase_row<-N_flu-colSums(flu)[4]
  
  if (noncase_row>0){
    
    flu_noncase<-as.data.frame(matrix(0, nrow=noncase_row, ncol=1))
    
    colnames(flu_noncase)=c("flu_incidence")
    
    flu_noncase$tte<-14
    
    #dplyr::bind_rows(). It matches columns by name, not position.
    flu_full<-bind_rows(flu_person, flu_noncase) 
    
    
    ##change the data structure from wide to long
    
    flu_long <- survSplit(Surv(tte, flu_incidence)~.,
                          data = flu_full,
                          cut = c(1:14),   
                          episode="interval",
                          start="tstart",
                          end = "tstop")
    
    flu_long=data.frame(flu_long)
    
    table(flu_long$interval)
    
    flu_long$tteflu<-flu_long$tstop-flu_long$tstart
    
    ##create time-varying variable for I(t)
    
    flu_long <- flu_long %>% 
      mutate (
        I_pct = case_when (
          interval==1 ~ flu$I_pct[1],
          interval==2 ~ flu$I_pct[2],
          interval==3 ~ flu$I_pct[3],
          interval==4 ~ flu$I_pct[4],
          interval==5 ~ flu$I_pct[5],
          interval==6 ~ flu$I_pct[6],
          interval==7 ~ flu$I_pct[7],
          interval==8 ~ flu$I_pct[8],
          interval==9 ~ flu$I_pct[9],
          interval==10 ~ flu$I_pct[10],
          interval==11 ~ flu$I_pct[11],
          interval==12 ~ flu$I_pct[12],
          interval==13 ~ flu$I_pct[13],
          interval==14 ~ flu$I_pct[14],
        )
      )
    
    table(flu_long$I_pct)
    
    flu_long$day=flu_long$interval
    
    library(survival)
    
    cox_fit <- coxph(
      Surv(tteflu, flu_incidence) ~ offset(log(I_pct))+interval,
      data = flu_long
    )
    
    summary(cox_fit)
    
    
    model_flu_b <- glm(
      flu_incidence~
        offset(log(I_pct)),  
            data = flu_long,
      family = poisson)
    
    #estimate transition rates, S, I, R
    
    TR_SI_b=as.matrix((exp(predict(model_flu_b, newdata=flu))))
    
    predict_SOP_b=rbind(
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=1),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=2),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=3),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=4),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=5),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=6),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=7),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=8),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=9),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=10),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=11),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=12),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=13),
      multi_state_crisk_simu1(tr_matrix=TR_SI_b, tm=14)
    )
    
    ##compare estimated I and observed I
    
    pI_obsI_b=data.frame(cbind(matrix(predict_SOP_b$I), matrix(flu$I_pct)))
    colnames(pI_obsI_b)=c("pI","obsI")
    
    pI_obsI_b <- pI_obsI_b %>% 
      mutate (
        obs_pI = (pI*N_flu-obsI*N_flu)^2
      )
    
    r_values$obs_pI[r_num]=colSums(pI_obsI_b)[3]
    
  }  
}

r_values <- r_values %>%
  filter(recover_r<=0.48)   ##outliers 

##plot r and the difference
#421     0.420   7680.067

op <- options(scipen = 999)  #scientific numbers
plot(r_values$recover_r,r_values$obs_pI, type = "l",      
     xlab = "Recovery rate",
     ylab = "",
     cex.lab = 0.9)
abline(v = 0.420, lty = 2, col="red")   
text(x = 0.420, y = 15000,
     labels = "(0.42,7680)",
     pos = 4, cex = 0.9)


