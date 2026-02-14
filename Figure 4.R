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

r_flu=0.42

  flu$R_flu<-round(flu$I_flu*r_flu,0)
  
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
      Surv(tteflu, flu_incidence) ~ offset(log(I_pct)),
      data = flu_long, x = TRUE)
    )

library(riskRegression, verbose = FALSE, quietly = TRUE)

        
    predictCox(cox_fit,newdata=flu_long[1,], times=1, se = F)

   (1-0.351)/flu_long[1,]$I_pct
    
    
    model_flu_b <- glm(
      flu_incidence~
        offset(log(I_pct)),  
      
      data = flu_long,
      family = poisson)
    
    ##estimate contact rate beta
    
beta_mean=exp(summary(model_flu_b)$coeff[1])
beta_ll=exp(summary(model_flu_b)$coeff[1]-1.96*summary(model_flu_b)$coeff[2])
beta_ul=exp(summary(model_flu_b)$coeff[1]+1.96*summary(model_flu_b)$coeff[2])

beta_mean
beta_ll
beta_ul

#estimate transition rates and 95% CI. this can also be obtained using bootstrap
    
    TR_SI_b=as.matrix((exp(predict(model_flu_b, newdata=flu))))
    
    TR_SI_b_log=as.matrix(predict(model_flu_b, newdata=flu))
    
    TR_SI_b_se_log=as.matrix(predict(model_flu_b, newdata=flu,se=T)$se.fit)
    
    TR_SI_b_ll=exp(TR_SI_b_log-1.96*TR_SI_b_se_log)
    TR_SI_b_ul=exp(TR_SI_b_log+1.96*TR_SI_b_se_log)
    
    TR_SI_table=data.frame(cbind(flu$day, TR_SI_b,TR_SI_b_ll,TR_SI_b_ul))
colnames(TR_SI_table)=c("time","TR_mean","TR_ll","TR_ul")

TR_SI_table$TR_r=r_flu

##plot TR
    
fit_mean <- loess(TR_mean ~ time, data=TR_SI_table)
fit_ul <- loess(TR_ul ~ time, data=TR_SI_table)
fit_ll <- loess(TR_ll ~ time, data=TR_SI_table)

plot(TR_SI_table$time, TR_SI_table$TR_mean, type = "l",     
     xlab = "Days",
     ylab = "Transition rates",
     ylim = c(0, 0.5))
lines(TR_SI_table$time, TR_SI_table$TR_ul, lty = 2)   
lines(TR_SI_table$time, TR_SI_table$TR_ll, lty = 2)   
lines(TR_SI_table$time, TR_SI_table$TR_r, col="red")   
legend(x=10,y=0.35, legend=c("S to I, mean","S to I, 95% CI", "I to R"),
       col=c("black","black","red"), lty=c(1,2,1))
