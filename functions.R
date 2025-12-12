library(logitFD)
library(fda.usc)
library(pROC)
library(nsROC)
library(psych)

AUC <- function(M, GR){return(mean(ecdf(M[GR==0])(M[GR==1])))}

redirect_messages <- function(f, file = nullfile()){
  express <- substitute(f)
  return(
    capture.output(
      suppressPackageStartupMessages(
        suppressWarnings( 
          eval(express)
        )
      ), file = file)
  )
  }

##### PROCEDURES:
# Discrete functions [1]

suppressWarnings({
discrete <- function(DT, npts, gr) {
 pos <- round(seq(1, ncol(DT), (ncol(DT) - 1)/(npts-1)))
 DT  <- as.matrix(DT)
 colnames(DT) <- NULL
 MT <- as.data.frame(cbind(DT[,pos], DT[,pos]^2))
 md <- glm(gr ~ ., family = "binomial", data = MT)
 marker <- predict(md, newdata= MT, type="response")
 prd    <- roc(gr, marker, direction="<", quiet = TRUE)
 p      <- seq(0, 1, 0.01)
 roc    <- approxfun(1 -prd$spec, prd$sens)(p)

 list(marker = marker, 
      model = md, 
      AUC = as.numeric(prd$auc), 
      p = p, 
      roc = roc, 
      nm = names(MT))}
}
)

# Training-testing
suppressWarnings({
of.discrete <- function(DT, npts, gr, prop, nrep) {
 pos <- round(seq(1,ncol(DT), (ncol(DT) - 1)/(npts-1)))
 DT  <- as.matrix(DT)
 names(DT)= NULL
 p   <- seq(0,1,0.01)
 ROC_tra <- matrix(NA, ncol= nrep+1, nrow= length(p) )
 ROC_tt  <- matrix(NA, ncol= nrep+1, nrow= length(p) )
 AUC_tra <- rep(NA, nrep)
 AUC_tt  <- rep(NA, nrep)
 ROC_tt[,1]  <- p
 ROC_tra[,1] <- p
 for (r in 1:nrep) {
  sel<- rbinom(nrow(DT), 1, prop)
  DTtra <- DT[sel==1, ]
  DTtt  <- DT[sel==0, ]
  grtra <- gr[sel==1]
  grtt  <- gr[sel==0]
  MTtt  <- as.data.frame(cbind(DTtt[,pos], DTtt[,pos]^2))
  training <- discrete(DTtra, npts, grtra) 
  names(MTtt)   <- training$nm
  ROC_tra[,r+1] <- training$roc
  AUC_tra[r] <- training$AUC
  marker_testing <- predict(training$model, newdata= MTtt, type="response")
  prd_tt <- roc(grtt, marker_testing, direction="<", quiet=TRUE)
  ROC_tt[,r+1] <- approxfun(1 -prd_tt$spec, prd_tt$sens)(p)
  AUC_tt[r] <- prd_tt$auc}
 list (training_auc= AUC_tra, testing_auc= AUC_tt, training_roc= ROC_tra, testing_roc= ROC_tt)}
})

# Discrete functions + PCA [2]

suppressMessages({
dis_PCA <- function(DT, gr, ncomp, npts=100) {
 pos <- round(seq(1,ncol(DT), (ncol(DT) - 1)/(npts-1)))
 names(DT)= NULL
 DT  <- as.matrix(DT)
 pc1 <- suppressMessages({principal(scale(DT[,pos]), nfactors=ncomp, rotate="varimax") })
 pc2 <- suppressMessages({principal(scale(DT[,pos]^2), nfactors=ncomp, rotate="varimax") })
 A1  <- predict(pc1, DT[,pos], DT[,pos])
 A2  <- predict(pc2, DT[,pos]^2, DT[,pos]^2)
 colnames(A2) <- paste(colnames(A2),"_2",sep= "")
 MT <- as.data.frame(cbind(gr, A1[,1:ncomp], A2[,1:ncomp]))
 md <- glm(gr~ ., family="binomial", data=MT)
 marker <- predict(md, newdata= MT, type="response")
 prd <- roc(gr, marker, direction="<", quiet=TRUE)
 p <- seq(0,1,0.01)
 roc <- approxfun(1-prd$spec, prd$sens)(p)
 list(marker= marker, model= md, pc1= pc1, pc2= pc2, AUC= as.numeric(prd$auc), p= p, roc= roc, nm=names(MT))
}
})

# Training-testing
suppressMessages({
of.dis_PCA<- function(DT, gr, ncomp, prop, nrep,  npts=100) {
 pos<- round(seq(1,ncol(DT), (ncol(DT) - 1)/(npts-1)))
 names(DT)= NULL
 p<- seq(0,1,0.01)
 ROC_tra<- matrix(NA, ncol= nrep+1, nrow= length(p) )
 ROC_tt<- matrix(NA, ncol= nrep+1, nrow= length(p) )
 AUC_tra<- rep(NA, nrep)
 AUC_tt<- rep(NA, nrep)
 ROC_tt[,1]<- p
 ROC_tra[,1]<- p
 for (r in 1:nrep) {
  sel<- rbinom(nrow(DT), 1, prop)
  DTtra<- DT[sel==1, ]
  DTtt<- DT[sel==0, ]
  grtra<- gr[sel==1]
  grtt<- gr[sel==0]
  training<- suppressMessages({dis_PCA(DTtra, grtra, ncomp)})
  ROC_tra[,r+1]<- training$roc
  AUC_tra[r]<- training$AUC
  MTtt1<- DTtt[,pos]
  MTtt2<- as.matrix(DTtt[,pos])^2  
  B1<- predict(training$pc1, MTtt1)
  B2<- predict(training$pc2, MTtt2)
  colnames(B2)<- paste(colnames(B2),"_2",sep= "")
  MTtt<- as.data.frame(cbind(grtt, B1[, 1:ncomp], B2[,1:ncomp]))
  marker_testing<- predict(training$model, newdata= MTtt, type="response")
  prd_tt<- roc(grtt, marker_testing, direction="<", quiet=TRUE)
  ROC_tt[,r+1]<- approxfun(1 -prd_tt$spec, prd_tt$sens)(p)
  AUC_tt[r]<- prd_tt$auc}
 list (training_auc= AUC_tra, testing_auc= AUC_tt, training_roc= ROC_tra, testing_roc= ROC_tt)}
})


# Fourier expansion + PCA [2]

suppressMessages({
fun_PCA<- function(DT, gr, ncomp, npts=100, time=t) {
 FourierBasis <- create.fourier.basis(rangeval = c(min(time),max(time)), nbasis= npts)
 DT<- as.matrix(DT)
 curves.fd <- Data2fd(argvals = time, y= t(DT), basisobj = FourierBasis)
 curves.fd2 <- Data2fd(argvals = time, y=t(DT^2), basisobj = FourierBasis)
 MT1<- t(curves.fd[[1]])
 MT2<- t(curves.fd2[[1]])
 pc1<- suppressMessages({principal(scale(MT1), nfactors=ncomp, rotate="varimax")})
 pc2<- suppressMessages({principal(scale(MT2^2), nfactors=ncomp, rotate="varimax")})
 A1<- predict(pc1, MT1, MT1)
 A2<- predict(pc2, MT2, MT2)
 colnames(A2)<- paste(colnames(A2),"_2",sep= "")
 MT<- as.data.frame(cbind(gr, A1, A2))
 md<- glm(gr~ ., family="binomial", data=MT)
 marker<- predict(md, newdata= MT, type="response")
 prd<- roc(gr, marker, direction="<", quiet=TRUE)
 p<- seq(0,1,0.01)
 roc<- approxfun(1-prd$spec, prd$sens)(p)
 list(marker= marker, model= md, pc1= pc1, pc2= pc2, AUC= as.numeric(prd$auc), p= p, roc= roc)
}
})

# Training-testing

suppressMessages({
of.fun_PCA<- function(DT, gr, ncomp, prop, nrep,  npts=100, time=time) {
 FourierBasis <- create.fourier.basis(rangeval = c(min(time),max(time)), nbasis=npts)
 DT<- as.matrix(DT)
 names(DT)<- NULL
 curves.fd <- Data2fd(argvals = time, y= t(DT), basisobj = FourierBasis)
 curves.fd2 <- Data2fd(argvals = time, y=t(DT^2), basisobj = FourierBasis)
 F1<- t(curves.fd[[1]])
 F2<- t(curves.fd2[[1]])
 p<- seq(0,1,0.01)
 ROC_tra<- matrix(NA, ncol= nrep+1, nrow= length(p) )
 ROC_tt<- matrix(NA, ncol= nrep+1, nrow= length(p) )
 AUC_tra<- rep(NA, nrep)
 AUC_tt<- rep(NA, nrep)
 ROC_tt[,1]<- p
 ROC_tra[,1]<- p
 for (r in 1:nrep) {
  sel<- rbinom(nrow(DT), 1, prop)
  DTtra<- DT[sel==1, ]
  DTtt<- DT[sel==0, ]
  grtra<- gr[sel==1]
  grtt<- gr[sel==0]
  training<- fun_PCA(DTtra, grtra, ncomp, npts=npts, time=time) 
  ROC_tra[,r+1]<- training$roc
  AUC_tra[r]<- training$AUC
  F1tra<- F1[sel==1,]
  F2tra<- F2[sel==1,]
  F1test<- F1[sel==0,]
  F2test<- F2[sel==0,]
  B1<- predict(training$pc1, F1test, F1tra)
  B2<- predict(training$pc2, F2test, F2tra)
  colnames(B2)<- paste(colnames(B2),"_2",sep= "")
  MTtt<- as.data.frame(cbind(B1[, 1:ncomp], B2[,1:ncomp]))
  names(MTtt)<- c(colnames(B1)[1:ncomp], colnames(B2)[1:ncomp])
  marker_testing<- as.numeric(predict(training$model, newdata= MTtt, type="response"))
  prd_tt<- roc(grtt, marker_testing, direction="<", quiet=TRUE)
  ROC_tt[,r+1]<- approxfun(1 -prd_tt$spec, prd_tt$sens)(p)
  AUC_tt[r]<- prd_tt$auc}
 list (training_auc= AUC_tra, testing_auc= AUC_tt, training_roc= ROC_tra, testing_roc= ROC_tt)}
})

### Probability-Based-Classification PBC [3]

suppressMessages({
PBC<- function(DT, gr, time=t, dir) {
n<- length(gr)
AX<- matrix(NA, ncol= n, nrow= n)
for (j in 1:(n-1)) {
 for (i in (j+1):n) {
  AX[i,j]<- sum( (DT[i,] - DT[j,])^2) 
  AX[j,i]= AX[i,j]}}
AX<- abs(time[2] - time[1])*AX
marker<- rep(NA, n)
for (i in 1:n)  marker[i]<- as.numeric(gROC(AX[i,-i], gr[-i], side= dir)$auc)
roc<- gROC(marker, gr, side="right")
area<- roc$auc
list(mat_distance= AX, marker= marker, auc= area, t= roc$t, ROC=roc$roc)}
})

# Alternative if we already have the distance-matrix [very time-consuming]

suppressMessages({
PBC_mat<- function(AX, gr, time, dir) {
n<- length(gr)
marker<- rep(NA, n)
for (i in 1:n)  marker[i]<- as.numeric(gROC(AX[i,-i], gr[-i], side= dir)$auc)
roc<- gROC(marker, gr, side="right")
area<- roc$auc
list(mat_distance= AX, marker= marker, auc= area, t= roc$t, ROC=roc$roc)}
})

# Training-testing

suppressMessages({
of.PBC<- function(DT, gr, time, prop, nrep=10, dir) {
 p<- seq(0,1,0.01)
 ROC_tt<- matrix(NA, ncol= nrep+1, nrow= length(p) )
 AUC_tt<- rep(NA, nrep)
 ROC_tt[,1]<- p
 for (r in 1:nrep) {
  sel<- rbinom(nrow(DT), 1, prop)
  DTtra<- DT[sel==1, ]
  DTtt<- DT[sel==0, ]
  grtra<- gr[sel==1]
  n_tra<- length(grtra)
  grtt<- gr[sel==0]
  n_test<- length(grtt)
  AX<- matrix(0, ncol=  n_tra, nrow= n_test)
  for (i in 1:n_test) {for (j in 1:n_tra) {AX[i,j]<- sum( (DTtt[i,] - DTtra[j,])^2)}}
  AX<- abs(time[2]-time[1])*AX
  marker_testing<- rep(NA, n_test)
  for (i in 1:n_test)  marker_testing[i]<- as.numeric(gROC(AX[i,], grtra, side= dir)$auc)
  prd_tt<- roc(grtt, marker_testing, direction=">", quiet=TRUE)
  ROC_tt[,r+1]<- approxfun(1 -prd_tt$spec, prd_tt$sens)(p)
  AUC_tt[r]<- prd_tt$auc}
list(distance= AX, marker= marker_testing, testint_auc= AUC_tt, testing_roc= ROC_tt)}
})

# Using matrix
suppressMessages({
of.PBC_mat<- function(AX, gr, time, prop, nrep=10, dir) {
 p<- seq(0,1,0.01)
 ROC_tt<- matrix(NA, ncol= nrep+1, nrow= length(p) )
 AUC_tt<- rep(NA, nrep)
 ROC_tt[,1]<- p
 for (r in 1:nrep) {
  sel<- rbinom(nrow(AX), 1, prop)
  grtra<- gr[sel==1]
  grtt<- gr[sel==0]
  n_test<- length(grtt)
  n_tra<- length(grtra)
  AXS<- AX[sel==0, sel==1]
  marker_testing<- rep(NA, n_test)
  for (i in 1:n_test)  marker_testing[i]<- as.numeric(gROC(AXS[i,], grtra, side= dir)$auc)
  prd_tt<- roc(grtt, marker_testing, direction=">", quiet=TRUE)
  ROC_tt[,r+1]<- approxfun(1 -prd_tt$spec, prd_tt$sens)(p)
  AUC_tt[r]<- prd_tt$auc}
list(distance= AX, marker= marker_testing, testint_auc= AUC_tt, testing_roc= ROC_tt)}
 })





