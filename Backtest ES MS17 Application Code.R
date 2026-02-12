#####################################################################################################
# This R code is for the application in "Backtesting Expected Shortfall: Accounting for Tail Risk", #
# forthcoming in Management Science.                                                                #
# CAEPR working paper series: http://papers.ssrn.com/sol3/papers.cfm?abstract_id=2548544            #
# Authors: Zaichao Du & Juan Carlos Escanciano                                                      #
# Last modification: August-25-2015                                                                 #

# Tests implemented:                                                                                #
# (1) UVaR:   Basic Unconditional Backtest for Value-at-Risk (VaR),                                 #
# (2) UES:    Basic Unconditional Backtest for Expected Shortfall (ES),                             #
# (3) CVaR:   Basic Conditional Backtest for Value-at-Risk,                                         #
# (4) CES:    Basic Conditional Backtest for Expected Shortfall,                                    #
# (5) MUVaR:  Robust Unconditional Backtest for Value-at-Risk,                                      #
# (6) MUES:   Robust Unconditional Backtest for Expected Shortfall,                                 #
# (7) MCVaR:  Robust Conditional Backtest for Value-at-Risk,                                        #
# (8) MCES:   Robust Conditional Backtest for Expected Shortfall.                                   #

# Data: S&P500 daily log-returns 1997.1.1-2009.6.30                                                 #
# In-sample period:      1997.1.1-2007.6.30                                                         #
# Out-of-sample period:  2007.7.1-2009.6.30                                                         #

# Notes:
# 1. The basic tests have standard limit distributions when the ratio of out-of-sample size n to    #
#    in-sample size T is small, as in this case the parameter estimation effect is negligible.      #
# 2. The robust tests have standard limit distributions for any n/T, as they explicitly take account#
#    of the parameter estimation effect.                                                            #
# 3. In our application n=504 T=2639, the basic tests are very close to the robust tests.           #
#####################################################################################################

## Read Data
rm(list=ls())
setwd("F:/Sim")
sp<-read.csv("SP97-14Nov.csv")
nin <- 2639                       #in-sample size, 1997.1.1-2007.6.30
nout<- 504                        #out-of-sample size  2007.7.1-2009.6.30
ninout<-nin+nout                  #in-sample size + out-of-sample size

ddls <- 15                        #maximum number of lags considered in Box-Pierce-type backtests
qalp <- c(0.1, 0.05, 0.025, 0.01) #coverage levels
nalp <- length(qalp)-1
yt<-sp$lret                       #log-return series for S&P500
yt<-yt[2:length(yt)]              #first log-return is NA
ytin<-yt[1:nin]                   #in-sample log-returns
ytout<-yt[(nin+1):ninout]         #out-of-sample log-returns
ytall<-yt[1:ninout]               #in- and out-of-sample log-returns

## Plot the log-return series
plot(1:ninout, ytall, type="s", lwd=1, xaxt = "n", xlab="Time", ylab="Log-return", main="Daily log-returns of SP500")
abline(v=nin,col="blue",lty=2)
axis(1, at=seq(ninout-3024,ninout,by=504),labels=c("97.7.1","99.7.1","01.7.1","03.7.1","05.7.1","07.7.1","09.7.1"))

## Estimate parameters using conditional maximal likilihood 
library(fGarch)
library(MASS)
fitj <- garchFit(~arma(1,0)+garch(1, 1), data = ytin, include.mean=0, trace=0, algorithm ="lbfgsb", cond.dist ="std")
awab<-fitj@fit$coef
covm<-fitj@fit$cvar
ahat<-awab[1]
omghat<-awab[2]
alphat<-awab[3]
bethat<-awab[4]
vhat<-awab[5]
vhat<-max(round(vhat),3)           #We consider degree of freedom parameter to be integer
resout<-yt[(nin+1):ninout]-ahat*yt[nin:(ninout-1)]
fith<- double(nout)
fith[1]<-omghat+alphat*fitj@residuals[nin]^2+bethat*fitj@h.t[nin]
for(i in 2:nout) fith[i]<-omghat+alphat*resout[i-1]^2+bethat*fith[i-1]
fitsig<-sqrt(fith)

## Predicted VaR at coverage levels 0.01 0.025 0.05 0.1 and ES at levels 0.025 0.1
# Estimated E[T_vhat | T_vhat<T^(-1)_vhat(0.025)] = -2.5437735 
# Estimated E[T_vhat | T_vhat<T^(-1)_vhat(0.1)] = -1.781158
ytvar01<-ahat*yt[nin:(ninout-1)]+fitsig*qstd(0.01, nu=vhat) 
ytvar025<-ahat*yt[nin:(ninout-1)]+fitsig*qstd(0.025, nu=vhat)
ytes025<-ahat*yt[nin:(ninout-1)]-fitsig*2.5437735 
ytvar05<-ahat*yt[nin:(ninout-1)]+fitsig*qstd(0.05, nu=vhat)
ytes10<-ahat*yt[nin:(ninout-1)]-fitsig*1.781158
ytvar10<-ahat*yt[nin:(ninout-1)]+fitsig*qstd(0.10, nu=vhat)

## Plot out-of-sample log-returns and predicted VaR and ES
plot(1:504, ytout, type="s", xaxt = "n", ylim=c(-9, 5), xlab="Time", ylab = " ", main="Log-returns, -VaR and -ES of SP500")
xpts<-seq(2,504,2)
points(xpts, ytvar05[xpts], pch=3, cex=0.3, col="blue")
points(xpts, ytes10[xpts], pch=2, cex=0.3, col="red")
axis(1, at=seq(1,505,by=126),labels=c("2007.7.1","2008.1.1","2008.7.1","2009.1.1","2009.7.1")) 
legend("bottomleft", legend = c("Log-return", expression(paste(italic(-VaR[t]),"(0.05)")), expression(paste(italic(-ES[t]),"(0.1)"))), col = c("black","blue","red"), lty=c(1,NA,NA),pch=c(NA,3,2))

        
## calculate the test statistics        
epsj<-resout/fitsig    
utj<-pstd(epsj, nu=vhat)
sqdd <- (nout-1):(nout-ddls)
ja<-1                                    #coverage level 0.1 for ES, 0.05 for VaR

# Basic Unconditional and Conditional Backtests for ES
jalp<- qalp[ja]                          #coverage level 0.1 for ES
indalp<- utj<=jalp           
utalp<-rep(0, nout)
utalp[indalp]<-utj[indalp]-jalp
mutalp<-utalp+jalp^2/2
invar <- 1/var(mutalp)
UES<-sum(mutalp)*sqrt(invar)/sqrt(nout)  #Basic Unconditional Backtest for ES
pUES<-2*pnorm(-abs(UES))                 #p-value of Basic Unconditional Backtest for ES
x<- c(0, mutalp[1:nout-1])
mutldd <- Triang(toeplitz(x))[1:ddls,]     
rhojalp<-invar*mutldd%*%mutalp/sqrt(sqdd)
rhoj2alp <-rhojalp^2
CES<-cumsum(rhoj2alp)                    #Basic Conditional Backtest for ES at lag 1 to 15
pCES<- 1-pchisq(CES,(1:ddls))            #p-value of Basic Conditional Backtest for ES at lag 1 to 15

# Plot cumulative violation
Ht10<--utalp/jalp                        #cumulative violation at level 0.10
plot(1:nout, Ht10, type="s", xaxt = "n",  xlab="Time", ylab =expression(paste(italic(H[t]),"(0.1)")), main="Cumulative hits of SP500")
axis(1, at=seq(1,505,by=126),labels=c("07.7.1","08.1.1","08.7.1","09.1.1","09.7.1")) 

# Basic Unconditional and Conditional Backtests for VaR          
jalp<- qalp[ja+1]                        #coverage level 0.05 for VaR
indalp<- utj<=jalp
mutalp<-indalp-jalp
invar <- 1/var(mutalp)
UVaR<-sum(mutalp)*sqrt(invar)/sqrt(nout) #Basic Unconditional Backtest for VaR
pUVaR<-2*pnorm(-abs(UVaR))               #p-value of Basic Unconditional Backtest for VaR
x <- c(0, mutalp[1:nout-1])
mutldd <-   Triang(toeplitz(x))[1:ddls,] #dimension is lags x nout
rhojalp<-invar*mutldd%*%mutalp/sqrt(sqdd)
rhoj2alp <- rhojalp^2
CVaR<-cumsum(rhoj2alp)                   #Basic Conditional Backtest for VaR at lag 1 to 15
pCVaR<- 1-pchisq(CVaR,(1:ddls))          #p-value of Basic Conditional Backtest for ES at lag 1 to 15


# Below, we calculate the robust test statistics. They have standard limit distributions for any n/T, 
# as they explicitly take account of the parameter estimation effect. 

# Quantities needed for the robust backtests
resin<-fitj@residuals
epsin<-resin/fitj@sigma.t
nocoef<-length(fitj@fit$coef)-1          #degree of freedom parameter is interger, therefore superconsistent
res<-c(resin, resout)
allh<-c(fitj@h.t,fith)
betas<-cumprod(c(1, rep(bethat, ninout-1)))
dsig1<-dsig3<-dsig4<-rep(0,ninout)       #d(sigma^2)/d(theta)
for (t in 3:(ninout)){
     dsig1[t]<--2*alphat*sum(rev(betas[1:(t-2)])*res[2:(t-1)]*yt[1:(t-2)])
     dsig3[t]<-sum(rev(betas[1:(t-1)])*res[1:(t-1)]^2)
     dsig4[t]<-sum(rev(betas[1:(t-1)])*allh[1:(t-1)])
}
allsig<-sqrt(allh)
dmuos<-rbind(c(0,0,yt[2:(ninout-1)])/allsig,0,0,0)        #dimension is pars*ninout
dsigos<-0.5*t(cbind(dsig1,1/(1-bethat),dsig3,dsig4)/allh) #dimension is pars*ninout
dmuos<-t(dmuos)                                           #dimension is ninout*pars
dsigos<-t(dsigos)                                         #dimension is ninout*pars
ltcoef <- (vhat+1)*epsin/(vhat+epsin^2) 
lt<-(ltcoef*dmuos[1:nin,]+(ltcoef*epsin-1)*dsigos[1:nin,])%*%fitj@fit$cvar[1:nocoef,1:nocoef]*nin  #ninout*4
Wt<-t(lt)%*%lt/(nin-2)  
        
# Robust Unconditional and Conditional Backtests for ES
jalp<- qalp[ja]                                 #coverage level 0.1 for ES
indalp<- utj<=jalp           
utalp<-rep(0, nout)
utalp[indalp]<-utj[indalp]-jalp
mutalp<-utalp+jalp^2/2
invar <- 1/var(mutalp)
depsalp <-rep(0, nout)
depsj<-dstd(epsj, nu=vhat) 
depsalp[indalp] <-depsj[indalp]
depseps <- depsalp*epsj[1:nout]
dresdsigr<- -depsalp*dmuos[(nin+1):ninout,]-depseps*dsigos[(nin+1):ninout,] 
RES = colMeans(dresdsigr)   #1x4
rvcovalp = 1/invar+nout/nin*t(RES)%*%Wt%*%RES 
MUES=sum(mutalp)/sqrt(rvcovalp)/sqrt(nout)      #Robust Unconditional Backtest for ES
pMUES<-2*pnorm(-abs(MUES))                      #p-value of Robust Unonditional Backtest for ES

x<- c(0, mutalp[1:nout-1])
mutldd <- Triang(toeplitz(x))[1:ddls,]    
RjES = invar*mutldd%*%dresdsigr/nout            #dimension is lags x pars
rvcovalp = diag(ddls)+nout/nin*RjES%*%Wt%*%t(RjES)
rhojalp<-invar*mutldd%*%mutalp/sqrt(sqdd)
rhoj2alp <-rhojalp^2
mvcv = rvcovalp[1:5,1:5]
if (is.nan(rcond(mvcv))) invcov<-diag(5) else invcov<-ginv(mvcv)
MCES5=t(rhojalp[1:5])%*%invcov%*%rhojalp[1:5]   #Robust Conditional Backtest for ES at lag 5
pMCES5 = 1-pchisq(MCES5,5)                      #p-value of Robust Conditional Backtest for ES at lag 5

# Robust Unconditional and Conditional Backtests for VaR          
jalp<- qalp[ja+1]                               #coverage level 0.05 for VaR
indalp<- utj<=jalp
mutalp<-indalp-jalp
invar <- 1/var(mutalp)
quantalp<-qstd(jalp, nu=vhat)
dresdsigr<- -dmuos[(nin+1):ninout,]-quantalp*dsigos[(nin+1):ninout,]  #dimension is nout x pars
RVaR = dstd(quantalp, nu=vhat)*colMeans(dresdsigr)
rvcovhit = var(mutalp)+nout/nin*t(RVaR)%*%Wt%*%RVaR
MUVaR<-sum(mutalp)/sqrt(rvcovhit)/sqrt(nout)    #Robust Unconditional Backtest for VaR
pMUVaR<-2*pnorm(-abs(MUVaR))                    #p-value of Robust Unconditional Backtest for VaR

x <- c(0, mutalp[1:nout-1])
mutldd <-   Triang(toeplitz(x))[1:ddls,]                              #dimension is lags x nout     
RjVaR = invar*dstd(quantalp, nu=vhat)*mutldd%*%dresdsigr/nout         #dimension is lags x pars
rvcovhit = diag(ddls)+nout/nin*RjVaR%*%Wt%*%t(RjVaR)
rhojhit<-invar*mutldd%*%mutalp/sqrt(sqdd)
rhoj2hit <- rhojhit^2
mvcv = rvcovhit[1:5,1:5]
if (is.nan(rcond(mvcv))) invcov<-diag(5) else invcov<-ginv(mvcv)
MCVaR5<-t(rhojhit[1:5])%*%invcov%*%rhojhit[1:5] #Robust Conditional Backtest for VaR at lag 5
pMCVaR5<- 1-pchisq(MCVaR5,5)                    #p-value of Robust Conditional Backtest for VaR at lag 5
