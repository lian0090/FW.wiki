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

## Example 1 run Finlay-Wilkinson Regression by ordinary least squares
```R
#fit the training data of wheat.Y50
whNA=which(wheat.Y50$train==0)
lm1=FW(wheat.Y50$yNA,VAR=wheat.Y50$VAR, ENV=wheat.Y50$ENV,method="OLS")

#the estimated values of b, g, h can be obtained as 
lm1$b
lm1$g
lm1$h

#yhat can be obtained as
lm1$yhat

#correlation between cell means of y and yhat for training data sets 
ymean_train=aggregate(wheat.Y50$y[-whNA],by=list(wheat.Y50$VAR[-whNA],wheat.Y50$ENV[-whNA]),mean)[,3]
yhat_train=aggregate(lm1$yhat[-whNA],by=list(wheat.Y50$VAR[-whNA],wheat.Y50$ENV[-whNA]),mean)[,3]
cor(ymean_train,yhat_train)
[1] 0.9397626

#correlation between cell means of y and yhat for validation data sets 
ymean_vali=aggregate(wheat.Y50$y[whNA],by=list(wheat.Y50$VAR[whNA],wheat.Y50$ENV[whNA]),mean)[,3]
yhat_vali=aggregate(lm1$yhat[whNA],by=list(wheat.Y50$VAR[whNA],wheat.Y50$ENV[whNA]),mean)[,3]
cor(yhat_vali,ymean_vali)
[1] 0.5454864

#To plot the fitted and observed variety performance across different environments
plot(lm1)
```
![plot lm1](https://lian0090.github.io/figures/GibbsFW/lm1.png)

```R
#To plot only a few lines
plot(lm1,plotVAR=c("V1","V4","V5","V9"))
```
![plot of lm1 few line](https://lian0090.github.io/figures/GibbsFW/lm1_fewline.png)


## Example 2 run Finlay-Wilkinson Regression by Gibbs Sampler with only one chain.
By Default, only one chain is run by the GibbsFW function
```R
lm2=GibbsFW(FWdat$y,VAR=FWdat$Variety, ENV=FWdat$Environment)

#the estimated values of b, g, h can be obtained as 
lm2$Init1$b
lm2$Init1$g
lm2$Init1$h

#the fitted values can be obtained as
lm2$Init1$fitted.values

#The correlation between fitted values and the observed means of Genotype and Environment combinations can be obtained as:

lm2$Init1$corfitted

#To plot the varieties performance on difference environments
plot(lm2$Init1)


#To plot only a few lines only
plot(lm2$Init1,plotVAR=c("V1","V4","V5","V9"))

```
## Example 3 run Finlay-Wilkinson Regression by Gibbs Sampler with two or more chains.
```R
lm3=GibbsFW(FWdat$y,VAR=FWdat$Variety, ENV=FWdat$Environment,nchain=3)
#plot the samples of Gibbs sampler and check convergence:
#by default, the samples of parameters are stored in current working directory.
load("Gibbs_samps.rda")
plot(samps)
```
![plot of Bayesian samples](https://lian0090.github.io/figures/GibbsFW/samps.png)