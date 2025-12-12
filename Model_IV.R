source("functions.R")
df<- read.delim('BC_cardiotox_functional_variable.csv', sep=';',header=TRUE, dec=",") 
dim(df) # 270 1002

time<- seq(0, 1, 0.001)
i0<- which(df$CTRCD==0) # 243
i1<- which(df$CTRCD==1) # 27

DT<- df[, 2:1002]
sdinicio<- sd(DT[,1])
sdfin<- sd(DT[,1001])
DT0<- df[i0, 2:1002]
DT1<- df[i1, 2:1002]
g0<- colMeans(DT0)
g1<- colMeans(DT1)
t<- seq(0,1,0.005)
g0_med = approxfun(time, g0)(t)
g1_med = approxfun(time, g1)(t)

BB<- function(time,scale=1) {
n <- 25
times <- seq(0, 1, length.out=n)
dW <- rnorm(n, 0, sd=scale)/sqrt(n)
W <- cumsum(dW)
B <- W - times * W[n]   
fx<- splinefun(times, B)(time)
fx[1] = 0
return(fx)}

n0= 243
n1= 27
gr_sim<- c(rep(0,n0), rep(1,n1))
RC<- matrix(NA, ncol= length(t), nrow=n0+n1) 
 
B= 1000
AREAS<- matrix(NA, ncol=8, nrow= B)


for (b in 1:B) {
  RC[,1]<- rnorm(n0+n1, g0_med[1],sdinicio)
  RC[,length(t)]<- rnorm(n0+n1, g0_med[length(t)],sdfin)
  for (j in 1:n0) RC[j,2:(length(t)-1)]= g0_med[2:(length(t)-1)] + BB(t, scale=12)[2:(length(t)-1)]
  for (j in (n0+1):(n0+n1)) RC[j,2:(length(t)-1)]= g1_med[2:(length(t)-1)] + BB(t, scale=8)[2:(length(t)-1)]
  AREAS[b,1]<- suppressMessages({as.numeric(discrete(RC, 3, gr_sim)$AUC)})
  AREAS[b,2]<- mean(of.discrete(RC, 3, gr_sim, prop=1/3, nrep=10)$testing_auc)
  AREAS[b,3]<- as.numeric(dis_PCA(RC, gr_sim, ncomp=3, npts=100)$AUC) 
  AREAS[b,4]<- mean(of.dis_PCA(RC, gr_sim, 3, prop=1/3, nrep=10, npts=100)$testing_auc)
  AREAS[b,5]<- as.numeric(fun_PCA(RC, gr_sim, 3, npts=100, time=t)$AUC) 
  AREAS[b,6]<- mean(of.fun_PCA(RC, gr_sim, 3, prop=1/3, nrep=10, npts=100, time=t)$testing_auc) 
  pbc<- PBC(RC, gr_sim, time=t, dir="both")
  AREAS[b,7]<- pbc$auc 
  AREAS[b,8]<- mean(of.PBC_mat(pbc$mat_distance, gr_sim, time=t, prop=1/3, nrep=10, dir="both2")$testint_auc) 
 print( c(b,round(colMeans(AREAS[1:max(2,b),]),3) ))
}
  
###


write.csv(AREAS, "scIV_247_23.csv")


par(mar=c(5,5,1,1))
plot(t, RC[1,], type="l", ylim=c(-20,20), cex.axis=1.75, xlab="Cycle", ylab="Velocity (cm/s)", cex.lab=2)
i0<- which(gr_sim== 0)
i1<- which(gr_sim== 1)
for(j in 1:n0) lines(t, RC[i0[j],], col="coral1")
for(j in 1:n1) lines(t, RC[i1[j],], col="cornflowerblue")
lines(t, colMeans(RC[i0,]), col="red", lwd=10)
lines(t, colMeans(RC[i1,]), col="blue", lwd=10)


