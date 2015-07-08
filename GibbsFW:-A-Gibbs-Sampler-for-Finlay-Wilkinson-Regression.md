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
lm2=FW(yNA,VAR=VAR, ENV=ENV,method="Gibbs")$Init1
#fit yNA with Gibbs method: include covariance matrix for g and b, this is implemented by A=wheat.G50
lm3=FW(yNA,VAR=VAR, ENV=ENV,method="Gibbs",A=wheat.G50)$Init1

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
cor(yhat_vali,ymean_vali)
[1] 0.9339126
cor(ymean_train,yhat_train)
[1] 0.6705459

#yhat and cor(yhat, ymean) for lm3 
yhat_train=aggregate(lm3$yhat[-whNA],by=list(VAR[-whNA],ENV[-whNA]),mean)[,3]
yhat_vali=aggregate(lm3$yhat[whNA],by=list(VAR[whNA],ENV[whNA]),mean)[,3]
cor(ymean_train,yhat_train)
[1] 0.9227712
cor(yhat_vali,ymean_vali)
[1] 0.714365

#To plot the fitted and observed variety performance across different environments
par(mfrow=c(2,2))
plot(lm1,main="lm1")
plot(lm2,main="lm2")
plot(lm3,main="lm3")
```
![plot lm1](https://lian0090.github.io/figures/GibbsFW/lm1.png)

```R
#To plot only a few lines
plot(lm1,plotVAR=c("V1","V4","V5","V9"))
```
![plot of lm1 few line](https://lian0090.github.io/figures/GibbsFW/lm1_fewline.png)


## Example 3 run Finlay-Wilkinson Regression by Gibbs Sampler with two or more chains.
```R
lm3=GibbsFW(FWdat$y,VAR=FWdat$Variety, ENV=FWdat$Environment,nchain=3)
#plot the samples of Gibbs sampler and check convergence:
#by default, the samples of parameters are stored in current working directory.
load("Gibbs_samps.rda")
plot(samps)
```
![plot of Bayesian samples](https://lian0090.github.io/figures/GibbsFW/samps.png)