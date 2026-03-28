
library(data.table);library(lubridate);library(dplyr);library(dlnm);library(splines)
library(tsModel);library(forestplot);library(reshape2);library(mvmeta);
library(metafor);library(ggthemes);library(ggsci);library(tidyr)

dat_merged<-readRDS("/Users/jiangdong/Documents/research/jade_bangladesh_temp/data/raw/death_data/timeseirse_death_bydistrict.rds")
range(dat_merged$tmax)

temp_summary <- dat_merged %>%
  group_by(district) %>%
  summarise(
    n_days = sum(!is.na(tmean)),
    start_date = min(date, na.rm = TRUE),
    end_date   = max(date, na.rm = TRUE),
    
    mean_tmean = mean(tmean, na.rm = TRUE),
    mean_tmin  = mean(tmin,  na.rm = TRUE),
    mean_tmax  = mean(tmax,  na.rm = TRUE),
    
    range_tmean = max(tmean, na.rm = TRUE) - min(tmean, na.rm = TRUE),
    range_tmin  = max(tmin,  na.rm = TRUE) - min(tmin,  na.rm = TRUE),
    range_tmax  = max(tmax,  na.rm = TRUE) - min(tmax,  na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  arrange(district)

census<-read.csv("/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/annual_death_rate.csv")
district_profile <- temp_summary %>%
  left_join(census %>% select(district, Total.Population), by = "district")
district_profile$Total.Population<-district_profile$Total.Population/100000
write.csv(district_profile,"/Users/jiangdong/Documents/research/jade_bangladesh_temp/death_data/district_profile.csv")
info_pred <- data.frame(mean_tmean=mean(district_profile$mean_tmean),
                        range_tmean=mean(district_profile$range_tmean),
                        Total.Population=mean(district_profile$Total.Population))

#analysis
nyears <- as.numeric(max(dat_merged$date) - min(dat_merged$date) + 1) / 365.25
df_total <- round(8 * nyears)
district_list <- split(dat_merged, dat_merged$district)

coef<-matrix(NA,64,4)
yall<-yall1<-yall2<-yall3<-matrix(NA,64,3)
vcov<-Sall<-Sall1<-Sall2<-Sall3<-vector("list",64)
xlag<-c(0:6)
lagday<-6

t=1
j<-0;
for(i in c(1:64)){  
  #if(i%in% c(13,22)) {next}
  j<-j+1
  sub<-district_list[[i]]; 

  #matx<-quantile(sub$tmean,0.999)
  #minx<-quantile(sub$tmean,0.001)
  #sub$tmean[sub$tmean>matx|sub$tmean<minx]<-NA
  
  logknots  <- logknots(xlag,df=3);arglag=list(fun="ns",knots=logknots)

  temp.basis  <- crossbasis(sub$tmean,lag=c(0,lagday),
                           argvar=list(fun="ns",
                                       knots=quantile(sub$tmean,c(10,50,90)/100,
                                                      na.rm=T)),arglag=arglag)
  
  
  model    <- glm(deaths ~temp.basis+ns(time,df=df_total)+as.factor(dow),family=quasipoisson(),data=sub,na.action=na.exclude)

  
  pred <- crosspred(temp.basis,model,by=0.1,cumul = TRUE)
  MMT<-pred$predvar[which.min(pred$allfit)]
  
  pred<- crossreduce(temp.basis, model, cen=MMT,lag=lagday)
  
  coef[j,] <- coef(pred)
  vcov[[j]] <- vcov(pred)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmean,0.99,na.rm=T))
  yall[j,]  <- coef(crall)
  Sall[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmean,0.95,na.rm=T))
  yall1[j,]  <- coef(crall)
  Sall1[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmean,0.05,na.rm=T))
  yall2[j,]  <- coef(crall)
  Sall2[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmean,0.01,na.rm=T))
  yall3[j,]  <- coef(crall)
  Sall3[[j]] <- vcov(crall)
}

png("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/lag_pattern_28d.png",width = 3000, height = 3000, res = 300)
par(mfrow=c(2,2),mar = c(5, 6, 5, 1) + 0.1)
#######
mvall<-mvmeta(yall~mean_tmean+range_tmean+Total.Population,Sall,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P99", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall1~mean_tmean+range_tmean+Total.Population,Sall1,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P95", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall2~mean_tmean+range_tmean+Total.Population,Sall2,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P05", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall3~mean_tmean+range_tmean+Total.Population,Sall3,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P01", side = 3, adj = 0.5, font = 2, cex = 1.8)

dev.off()
########
#mv<-mvmeta(coef,vcov,method="reml")
mv<-mvmeta(coef~mean_tmean+range_tmean+Total.Population,vcov,
           data=district_profile,method="reml")
mvpred <- predict(mv,info_pred,vcov=T,format="list")


predvar <-seq(quantile(dat_merged$tmean,0.001,na.rm=T),quantile(dat_merged$tmean,0.999,na.rm=T), by = 0.1)
argvar<-list(x=predvar,fun='ns',knots=quantile(predvar,c(10,50,90)/100,na.rm=T))

cb.tm<-crossbasis(predvar,maxlag=lagday,argvar=argvar,arglag=arglag)
bvar<-do.call("onebasis",c(list(x=predvar),attr(cb.tm,"argvar")))


all.cp<-crosspred(bvar,coef=mvpred$fit,vcov=mvpred$vcov,model.link="log",
                  at=c(predvar))


MMT<-round(as.numeric(names(which.min(all.cp$allfit))),1)
MMT

all.cp<-crosspred(bvar,coef=mvpred$fit,vcov=mvpred$vcov,model.link="log",
                  at=predvar,cen=MMT)


plot(all.cp,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,xlab="",ylab="Relative risk",
     main="MeanTemp (Lag=6)",ylim=c(0.97,1.31),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.3,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),
#mtext("(A) ", side = 3, line = 3.5, adj = -0.15,font=2,cex=1.4)
#all.cp1<-all.cp
#all.cp2<-all.cp
#all.cp3<-all.cp
#all.cp4<-all.cp


png("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/ER_MEAN.png",width = 3200, height = 2500, res = 300)
par(mfrow=c(2,2),mar = c(5, 6, 5, 1) + 0.1)
plot(all.cp1,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MeanTemp (Lag=6)",ylim=c(0.97,1.31),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.3,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp2,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MeanTemp (Lag=13)",ylim=c(0.97,1.31),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.3,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp3,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MeanTemp (Lag=20)",ylim=c(0.97,1.31),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.3,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp4,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MeanTemp (Lag=27)",ylim=c(0.97,1.31),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.3,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),
dev.off()

############################################################
#tmax
coef<-matrix(NA,64,4)
yall<-yall1<-yall2<-yall3<-matrix(NA,64,3)
vcov<-Sall<-Sall1<-Sall2<-Sall3<-vector("list",64)
xlag<-c(0:27)
lagday<-27

t=1
j<-0;
for(i in c(1:64)){  ##--20个城市
  #if(i%in% c(13,22)) {next}
  j<-j+1
  sub<-district_list[[i]]; 
  
  #matx<-quantile(sub$tmean,0.999)
  #minx<-quantile(sub$tmean,0.001)
  #sub$tmean[sub$tmean>matx|sub$tmean<minx]<-NA
  
  logknots  <- logknots(xlag,df=3);arglag=list(fun="ns",knots=logknots)
  
  temp.basis  <- crossbasis(sub$tmax,lag=c(0,lagday),
                            argvar=list(fun="ns",
                                        knots=quantile(sub$tmax,c(10,50,90)/100,
                                                       na.rm=T)),arglag=arglag)
  
  
  model    <- glm(deaths ~temp.basis+ns(time,df=df_total)+as.factor(dow),family=quasipoisson(),data=sub,na.action=na.exclude)
  
  
  pred <- crosspred(temp.basis,model,by=0.1,cumul = TRUE)
  MMT<-pred$predvar[which.min(pred$allfit)]
  
  pred<- crossreduce(temp.basis, model, cen=MMT,lag=lagday)
  
  coef[j,] <- coef(pred)
  vcov[[j]] <- vcov(pred)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmax,0.99,na.rm=T))
  yall[j,]  <- coef(crall)
  Sall[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmax,0.95,na.rm=T))
  yall1[j,]  <- coef(crall)
  Sall1[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmax,0.05,na.rm=T))
  yall2[j,]  <- coef(crall)
  Sall2[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmax,0.01,na.rm=T))
  yall3[j,]  <- coef(crall)
  Sall3[[j]] <- vcov(crall)
}

png("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/tmax/lag_pattern_27d.png",width = 3000, height = 3000, res = 300)
par(mfrow=c(2,2),mar = c(5, 6, 5, 1) + 0.1)
#######
mvall<-mvmeta(yall~mean_tmean+range_tmean+Total.Population,Sall,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P99", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall1~mean_tmean+range_tmean+Total.Population,Sall1,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P95", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall2~mean_tmean+range_tmean+Total.Population,Sall2,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P05", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall3~mean_tmean+range_tmean+Total.Population,Sall3,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P01", side = 3, adj = 0.5, font = 2, cex = 1.8)

dev.off()
########
#mv<-mvmeta(coef,vcov,method="reml")
mv<-mvmeta(coef~mean_tmean+range_tmean+Total.Population,vcov,
           data=district_profile,method="reml")
mvpred <- predict(mv,info_pred,vcov=T,format="list")


predvar <-seq(quantile(dat_merged$tmax,0.001,na.rm=T),quantile(dat_merged$tmax,0.999,na.rm=T), by = 0.1)
argvar<-list(x=predvar,fun='ns',knots=quantile(predvar,c(10,50,90)/100,na.rm=T))

cb.tm<-crossbasis(predvar,maxlag=lagday,argvar=argvar,arglag=arglag)
bvar<-do.call("onebasis",c(list(x=predvar),attr(cb.tm,"argvar")))


all.cp<-crosspred(bvar,coef=mvpred$fit,vcov=mvpred$vcov,model.link="log",
                  at=c(predvar))


MMT<-round(as.numeric(names(which.min(all.cp$allfit))),1)
MMT

all.cp<-crosspred(bvar,coef=mvpred$fit,vcov=mvpred$vcov,model.link="log",
                  at=predvar,cen=MMT)


plot(all.cp,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,xlab="",ylab="Relative risk",
     main="MeanTemp (Lag=6)",ylim=c(0.97,1.31),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.3,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),
#mtext("(A) ", side = 3, line = 3.5, adj = -0.15,font=2,cex=1.4)
#all.cp1<-all.cp
#all.cp2<-all.cp
#all.cp3<-all.cp
#all.cp4<-all.cp


png("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/tmax/ER_Max.png",width = 3200, height = 2600, res = 300)
par(mfrow=c(2,2),mar = c(5, 6, 5, 1) + 0.1)
plot(all.cp1,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MaxTemp (Lag=6)",ylim=c(0.97,1.51),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.5,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp2,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MaxTemp (Lag=13)",ylim=c(0.97,1.51),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.5,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp3,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MaxTemp (Lag=20)",ylim=c(0.97,1.51),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.5,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp4,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="Max Temp (Lag=27)",ylim=c(0.97,1.51),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.5,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),
dev.off()



############################################################
#tmin
coef<-matrix(NA,64,4)
yall<-yall1<-yall2<-yall3<-matrix(NA,64,3)
vcov<-Sall<-Sall1<-Sall2<-Sall3<-vector("list",64)
xlag<-c(0:6)
lagday<-6

t=1
j<-0;
for(i in c(1:64)){  ##--20个城市
  #if(i%in% c(13,22)) {next}
  j<-j+1
  sub<-district_list[[i]]; 
  
  #matx<-quantile(sub$tmean,0.999)
  #minx<-quantile(sub$tmean,0.001)
  #sub$tmean[sub$tmean>matx|sub$tmean<minx]<-NA
  
  logknots  <- logknots(xlag,df=3);arglag=list(fun="ns",knots=logknots)
  
  temp.basis  <- crossbasis(sub$tmin,lag=c(0,lagday),
                            argvar=list(fun="ns",
                                        knots=quantile(sub$tmin,c(10,50,90)/100,
                                                       na.rm=T)),arglag=arglag)
  
  
  model    <- glm(deaths ~temp.basis+ns(time,df=df_total)+as.factor(dow),family=quasipoisson(),data=sub,na.action=na.exclude)
  
  
  pred <- crosspred(temp.basis,model,by=0.1,cumul = TRUE)
  MMT<-pred$predvar[which.min(pred$allfit)]
  
  pred<- crossreduce(temp.basis, model, cen=MMT,lag=lagday)
  
  coef[j,] <- coef(pred)
  vcov[[j]] <- vcov(pred)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmin,0.99,na.rm=T))
  yall[j,]  <- coef(crall)
  Sall[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmin,0.95,na.rm=T))
  yall1[j,]  <- coef(crall)
  Sall1[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmin,0.05,na.rm=T))
  yall2[j,]  <- coef(crall)
  Sall2[[j]] <- vcov(crall)
  
  crall<- crossreduce(temp.basis,model,type='var',cen=MMT,value=quantile(sub$tmin,0.01,na.rm=T))
  yall3[j,]  <- coef(crall)
  Sall3[[j]] <- vcov(crall)
}

png("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/tmin/lag_pattern_6d.png",width = 3000, height = 3000, res = 300)
par(mfrow=c(2,2),mar = c(5, 6, 5, 1) + 0.1)
#######
mvall<-mvmeta(yall~mean_tmean+range_tmean+Total.Population,Sall,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P99", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall1~mean_tmean+range_tmean+Total.Population,Sall1,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P95", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall2~mean_tmean+range_tmean+Total.Population,Sall2,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
#plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(1.00,1.06),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
#axis(2,at=c(1.00,1.02,1.04,1.06),cex.axis=2.0)#
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P05", side = 3, adj = 0.5, font = 2, cex = 1.8)

###
mvall<-mvmeta(yall3~mean_tmean+range_tmean+Total.Population,Sall3,
              data=district_profile,method="reml")

mvallpred <- predict(mvall,info_pred,vcov=T,format="list")


#blag  <- do.call('onebasis',c(list(x=xlag),attr(temp.basis,'arglag')))
cplag2 <- crosspred(blag,coef=mvallpred$fit,vcov=mvallpred$vcov,
                    model.link="log",at=xlag)
plot(cplag2,xlim=c(0,lagday),lwd=3,ylim=c(0.95,1.15),yaxt="n",ylab="Relative Risk",xlab="Lag (day)",col="#AD002AE5",cex.main=2.0,cex.lab=2,cex.axis=2,ci.arg=list(col=gray(0.85)))
axis(2,at=c(0.95,1.00,1.05,1.10,1.15),cex.axis=1.5)#
mtext("P01", side = 3, adj = 0.5, font = 2, cex = 1.8)

dev.off()
########
#mv<-mvmeta(coef,vcov,method="reml")
mv<-mvmeta(coef~mean_tmean+range_tmean+Total.Population,vcov,
           data=district_profile,method="reml")
mvpred <- predict(mv,info_pred,vcov=T,format="list")


predvar <-seq(quantile(dat_merged$tmin,0.001,na.rm=T),quantile(dat_merged$tmin,0.999,na.rm=T), by = 0.1)
argvar<-list(x=predvar,fun='ns',knots=quantile(predvar,c(10,50,90)/100,na.rm=T))

cb.tm<-crossbasis(predvar,maxlag=lagday,argvar=argvar,arglag=arglag)
bvar<-do.call("onebasis",c(list(x=predvar),attr(cb.tm,"argvar")))


all.cp<-crosspred(bvar,coef=mvpred$fit,vcov=mvpred$vcov,model.link="log",
                  at=c(predvar))


MMT<-round(as.numeric(names(which.min(all.cp$allfit))),1)
MMT

all.cp<-crosspred(bvar,coef=mvpred$fit,vcov=mvpred$vcov,model.link="log",
                  at=predvar,cen=MMT)


plot(all.cp,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,xlab="",ylab="Relative risk",
     main="MeanTemp (Lag=6)",ylim=c(0.97,1.31),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.3,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),
#mtext("(A) ", side = 3, line = 3.5, adj = -0.15,font=2,cex=1.4)
#all.cp1<-all.cp
#all.cp2<-all.cp
#all.cp3<-all.cp
#all.cp4<-all.cp


png("/Users/jiangdong/Documents/research/jade_bangladesh_temp/mortality_results/tmin/ER_Min.png",width = 3200, height = 2600, res = 300)
par(mfrow=c(2,2),mar = c(5, 6, 5, 1) + 0.1)
plot(all.cp1,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MinTemp (Lag=6)",ylim=c(0.97,1.51),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.5,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp2,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MinTemp (Lag=13)",ylim=c(0.97,1.51),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.5,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp3,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MinTemp (Lag=20)",ylim=c(0.97,1.51),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.5,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),

plot(all.cp4,"overall",col="#AD002AE5",cex.axis=2.0,lwd=5,ylab="Relative risk",xlab="Temperature (\u00B0C)",
     main="MinTemp (Lag=27)",ylim=c(0.97,1.51),yaxt = "n",cex.main=1.5,cex.lab=1.5,ci.arg=list(col=gray(0.85)))#,xlim=c(0,1.7)
axis(2, at = seq(1.0,1.5,by=0.1),cex.axis=2.0) #xlim=c(0,5.4),
dev.off()