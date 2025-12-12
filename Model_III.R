source("functions.R")
df<- read.delim('BC_cardiotox_functional_variable.csv', sep=';',header=TRUE, dec=",") 
dim(df) # 270 1002

time<- seq(0, 1, 0.001)
i0<- which(df$CTRCD==0) # 243
i1<- which(df$CTRCD==1) # 27

DT0<- df[i0, 2:1002]
DT1<- df[i1, 2:1002]

g0<- colMeans(DT0)
g1<- colMeans(DT1)
E0<- DT0
E1<- DT1
for (j in 1:length(i0)) E0[j,]= g0 - DT0[j,]
for (j in 1:length(i1)) E1[j,]= g1 - DT1[j,]

FourierBasis <- create.fourier.basis(rangeval = c(min(time),max(time)), nbasis=20)
coef0 <- t(Data2fd(argvals = time, y= t(E0), basisobj = FourierBasis)[[1]])
coef1 <- t(Data2fd(argvals = time, y= t(E1), basisobj = FourierBasis)[[1]])

med0<- colMeans(coef0)
var0<- 5*cov(coef0)
var0_2<- chol(var0)

med1<- colMeans(coef1)
var1<- 5*cov(coef1)
var1_2<- chol(var1)

####

t<- seq(0,1,0.005)
g0_med = approxfun(time, g0)(t)
g1_med = approxfun(time, g1)(t)

n0=243
n1=27
gr_sim<- c(rep(0,n0),rep(1,n1))

B= 1000
AREAS<- matrix(NA, ncol=8, nrow= B)

for (b in 1:B) {
DS0<- t(matrix(rep(g0_med, n0), nrow= length(t)))
for (j in 1:n0) {
  cf<- as.numeric(t(var0_2) %*% rnorm(21) + med0 )
  for (i in 2:11) {DS0[j,]<- DS0[j,] + cf[2*(i-1)]*sin(2*pi*2*(i-1)*t) + cf[2*i-1]*cos(2*pi*(2*i-1)*t)}
  DS0[j,] = DS0[j,] + cf[1]
  DS0[j, c(1,length(t))]<- rnorm(2,0,2)}
DS1<- t(matrix(rep(g1_med, n1), nrow= length(t)))
for (j in 1:n1) {
  cf<- as.numeric(t(var1_2) %*% rnorm(21) + med1 )
  for (i in 2:11) {DS1[j,]<- DS1[j,] + cf[2*(i-1)]*sin(2*pi*2*(i-1)*t) + cf[2*i-1]*cos(2*pi*(2*i-1)*t)}
  DS1[j,] = DS1[j,] + cf[1]
  DS1[j, c(1,length(t))]<- rnorm(2,0,2)}
DS<- rbind(DS0, DS1)

  AREAS[b,1]<- as.numeric(discrete(DS, 3, gr_sim)$AUC)
  AREAS[b,2]<- mean(of.discrete(DS, 3, gr_sim, prop=1/3, nrep=10)$testing_auc)
  AREAS[b,3]<- as.numeric(dis_PCA(DS, gr_sim, 3, npts=100)$AUC) 
  AREAS[b,4]<- mean(of.dis_PCA(DS, gr_sim, 3, prop=1/3, nrep=10, npts=100)$testing_auc)
  AREAS[b,5]<- as.numeric(fun_PCA(DS, gr_sim, 3, npts=100, time=t)$AUC) 
  AREAS[b,6]<- mean(of.fun_PCA(DS, gr_sim, 3, prop=1/3, nrep=10, npts=100, time=t)$testing_auc) 
  pbc<- PBC(DS, gr_sim, time=t, dir="both")
  AREAS[b,7]<- pbc$auc 
  AREAS[b,8]<- mean(of.PBC_mat(pbc$mat_distance, gr_sim, time=t, prop=1/3, nrep=10, dir="both2")$testint_auc) 
 print( c(b,round(colMeans(AREAS[1:max(2,b),]),3) ))
}
  
###

write.csv(AREAS, "scIII_243_27.csv")


par(mar=c(5,5,1,1))
plot(t, DS[1,], type="l", ylim=c(-20,20), cex.axis=1.75, xlab="Cycle", ylab="Velocity (cm/s)", cex.lab=2)
i0<- which(gr_sim== 0)
i1<- which(gr_sim== 1)
for(j in 1:n0) lines(t, DS[i0[j],], col="coral1")
for(j in 1:n1) lines(t, DS[i1[j],], col="cornflowerblue")
lines(t, colMeans(DS[i0,]), col="red", lwd=10)
lines(t, colMeans(DS[i1,]), col="blue", lwd=10)




