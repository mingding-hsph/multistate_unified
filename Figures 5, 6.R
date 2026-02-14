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

###bootstrap start here to calculate 95% CI
St <- matrix(NA, nrow=14, ncol=1000)  
It <- matrix(NA, nrow=14, ncol=1000)  
Rt <- matrix(NA, nrow=14, ncol=1000)  
Repro <- matrix(NA, nrow=14, ncol=1000)  

for (loop in 1:1000) {
  
  flu_full_boot<-flu_full[sample(1:nrow(flu_full), size=nrow(flu_full), replace=TRUE),]
  
##change the data structure from wide to long

flu_long <- survSplit(Surv(tte, flu_incidence)~.,
                      data = flu_full_boot,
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

#estimate transition rates

TR_SI_b=as.matrix((exp(predict(model_flu_b, newdata=flu))))

#estimate SOP

predict_SOP_b=rbind(
  multi_state_crisk(tr_matrix=TR_SI_b, tm=1,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=2,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=3,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=4,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=5,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=6,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=7,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=8,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=9,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=10,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=11,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=12,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=13,simu=loop),
  multi_state_crisk(tr_matrix=TR_SI_b, tm=14,simu=loop)
)

predict_SOP_b=data.frame(cbind(flu$day,predict_SOP_b))
colnames(predict_SOP_b)=c("time","S","I","R")

##estimate R(t)

St[,loop]=predict_SOP_b$S
It[,loop]=predict_SOP_b$I
Rt[,loop]=predict_SOP_b$R
Repro[,loop]=beta_mean*predict_SOP_b$S/r_flu

}

##obtain 95% CI

St_CI<-matrix(NA, nrow=14, ncol=3)
It_CI<-matrix(NA, nrow=14, ncol=3)
Rt_CI<-matrix(NA, nrow=14, ncol=3)
Repro_CI<-matrix(NA, nrow=14, ncol=3)

for (ci in 1:14){
St_CI[ci,]=quantile(St[ci,], probs = c(0.025, 0.5, 0.975))
It_CI[ci,]=quantile(It[ci,], probs = c(0.025, 0.5, 0.975))
Rt_CI[ci,]=quantile(Rt[ci,], probs = c(0.025, 0.5, 0.975))
Repro_CI[ci,]=quantile(Repro[ci,], probs = c(0.025, 0.5, 0.975))
}

St_all=data.frame(cbind(flu$day,St_CI))
colnames(St_all)=c("time","ul","mean","ll")

It_all=data.frame(cbind(flu$day,It_CI))
colnames(It_all)=c("time","ul","mean","ll")

Rt_all=data.frame(cbind(flu$day,Rt_CI))
colnames(Rt_all)=c("time","ul","mean","ll")

Repro_all=data.frame(cbind(flu$day,Repro_CI))
colnames(Repro_all)=c("time","ul","mean","ll")


##plot SOP

plot(St_all$time, St_all$mean, type = "l",     
     xlab = "Days",
     ylab = "State occupation probability",
     ylim = c(0, 1))
lines(St_all$time, St_all$ul, lty=2, col = "black")   
lines(St_all$time, St_all$ll, lty=2, col = "black")   

lines(It_all$time, It_all$mean, lty=1, col = "red")   
lines(It_all$time, It_all$ll, lty=2, col = "red")   
lines(It_all$time, It_all$ul, lty=2, col = "red")   

lines(Rt_all$time, Rt_all$mean, lty=1, col = "green")   
lines(Rt_all$time, Rt_all$ll, lty=2, col = "green")   
lines(Rt_all$time, Rt_all$ul, lty=2, col = "green")   

legend(x=10,y=0.6, legend=c("S(t)","I(t)", "R(t)"),lty=c(1,1,1),
       col=c("black","red","green"))

##plot reproductive number over time

plot(Repro_all$time, Repro_all$mean, type = "l",     
     xlab = "Days",
     ylab = "R(t)",
     ylim = c(0, 4))
lines(Repro_all$time, Repro_all$ul, lty=2, col = "black")   
lines(Repro_all$time, Repro_all$ll, lty=2, col = "black")   
