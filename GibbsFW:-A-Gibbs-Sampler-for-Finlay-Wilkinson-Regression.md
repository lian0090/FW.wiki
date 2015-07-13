Plant breeders use Finlay-Wilkinson Regression to assess the stableness different varieties across environments. The routine method used in Finlay-Wilkinson regression is regressing the observed phenotypic values on environment means. Variety effect and the rate of change of variety across the environments are solved by ordinary least squares. However, when the data is unbalanced, for example, when only some varieties are growing on some environments while other varieties are growing on the other sets of environments, the mean performance on each environment will not reflect the environment effect but will reflect the performance of the specific varieties grown on this environment. In this case, therefore, the ordinary least square method will not give accurate estimate of variety effect, the rate of change for varieties and environment effect.
We wrote this R package to simultaneously estimate the environment effect and the genetic effect by Gibbs Sampling.  

## Installation
In R type the following command:
```R
library(devtools)
install_github("lian0090/GibbsFW")
```

## Loading the package and data
```R
library(GibbsFW)
data(wheat)
```

## Example analysis of wheat data set
```R
attach(wheat.Y50)
#fit yNA with OLS method
lm1=FW(yNA,VAR=VAR, ENV=ENV,method="OLS")
#fit yNA with Gibbs method but do not include covariance matrix for g and b. By Default, only one chain is run for the Gibbs method, and the results is in Init1. 
lm2=FW(yNA,VAR=VAR, ENV=ENV,method="Gibbs",seed=1,saveAt="lm2")
#fit yNA with Gibbs method: include covariance matrix for g and b, this is implemented by A=wheat.G50
lm3=FW(yNA,VAR=VAR, ENV=ENV,method="Gibbs",A=wheat.G50,seed=1,saveAt="lm3")

#the estimated values of b, g, h can be obtained as 
lm1$b
lm1$g
lm1$h
lm2$b
lm2$g
lm2$h
lm3$b
lm3$g
lm3$h

#yhat can be obtained as
lm1$yhat
lm2$yhat
lm3$yhat

#correlation between cell means of y and yhat for training data sets and validation data sets
whNA=which(is.na(yNA))
#cell means for training data and validation data
ymean_train=aggregate(y[-whNA],by=list(VAR[-whNA],ENV[-whNA]),mean)[,3]
ymean_vali=aggregate(y[whNA],by=list(VAR[whNA],ENV[whNA]),mean)[,3]
#yhat and cor(yhat, ymean) for lm1  
yhat_train=aggregate(lm1$yhat[-whNA],by=list(VAR[-whNA],ENV[-whNA]),mean)[,3]
yhat_vali=aggregate(lm1$yhat[whNA],by=list(VAR[whNA],ENV[whNA]),mean)[,3]
cor(ymean_train,yhat_train)
[1] 0.9397626
cor(yhat_vali,ymean_vali)
[1] 0.5454864
#yhat and cor(yhat, ymean) for lm2 
yhat_train=aggregate(lm2$yhat[-whNA],by=list(VAR[-whNA],ENV[-whNA]),mean)[,3]
yhat_vali=aggregate(lm2$yhat[whNA],by=list(VAR[whNA],ENV[whNA]),mean)[,3]
cor(yhat_train,ymean_train)
[1] 0.9332163
cor(ymean_vali,yhat_vali)
[1] 0.6714431

#yhat and cor(yhat, ymean) for lm3 
yhat_train=aggregate(lm3$yhat[-whNA],by=list(VAR[-whNA],ENV[-whNA]),mean)[,3]
yhat_vali=aggregate(lm3$yhat[whNA],by=list(VAR[whNA],ENV[whNA]),mean)[,3]
cor(ymean_train,yhat_train)
[1] 0.9225863
cor(yhat_vali,ymean_vali)
[1] 0.7001197

#To plot the fitted and observed variety performance across different environments
plot(lm1)
```
![plot lm1](https://lian0090.github.io/figures/GibbsFW/lm1.png)

```R
#To plot only a few lines
plot(lm1,plotVAR=c("V1","V4","V5","V9"))
```
![plot of lm1 few line](https://lian0090.github.io/figures/GibbsFW/lm1_fewline.png)


## Example 3 run Finlay-Wilkinson Regression by Gibbs Sampler with different hyper-parameters
```R
vary=var(yNA,na.rm=T)
lm4=FW(y=yNA,VAR=VAR,ENV=ENV,df=1,dfg=1,dfb=1,dfh=1,seed=1,saveAt="example2/lm4")

lmer1=lmer(yNA~(1|VAR)+(1|ENV))
summary(lmer1)
lm5=FW(y=yNA,VAR=VAR,ENV=ENV,df=1,dfg=1,dfb=1,dfh=1,priorVar_e=0.36,priorVar_g=0.18,priorVar_h=0.74, priorVar_b=0.18,seed=1,saveAt="example2/lm5")


#yhat and cor(yhat, ymean) for lm4  
yhat_train=aggregate(lm4$yhat[-whNA],by=list(VAR[-whNA],ENV[-whNA]),mean)[,3]
yhat_vali=aggregate(lm4$yhat[whNA],by=list(VAR[whNA],ENV[whNA]),mean)[,3]
> cor(ymean_train,yhat_train)
[1]  0.932468
> cor(yhat_vali,ymean_vali)
[1] 0.6776913
#yhat and cor(yhat, ymean) for lm5 
yhat_train=aggregate(lm5$yhat[-whNA],by=list(VAR[-whNA],ENV[-whNA]),mean)[,3]
yhat_vali=aggregate(lm5$yhat[whNA],by=list(VAR[whNA],ENV[whNA]),mean)[,3]
> cor(ymean_train,yhat_train)
[1] 0.9296543
> cor(yhat_vali,ymean_vali)
[1] 0.690864
##fit more than one chain
lm6=FW(y=yNA,VAR=VAR,ENV=ENV,nchain=2,seed=c(1:2),saveAt="lm6")
lm7=FW(y=yNA,VAR=VAR,ENV=ENV,nchain=2,seed=c(1:2),saveAt="lm7",priorVar_e=0.36,priorVar_g=0.18,priorVar_h=0.74,priorVar_b=0.18)


#yhat and cor(yhat, ymean) for lm6 
yhat_train=aggregate(lm6$yhat[-whNA,],by=list(VAR[-whNA],ENV[-whNA]),mean)[,-c(1:2)]
yhat_vali=aggregate(lm6$yhat[whNA,],by=list(VAR[whNA],ENV[whNA]),mean)[,-c(1:2)]
cor(ymean_train,yhat_train)
cor(yhat_vali,ymean_vali)
load('lm6samps.rda')
plot(samps)
load('lm7samps.rda')
plot(samps)
```

![plot of Bayesian samples](https://lian0090.github.io/figures/GibbsFW/samps.png)