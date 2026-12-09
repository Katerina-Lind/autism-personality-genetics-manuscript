# Independent R implementation, using the seven-trait rerun (not the eight-trait matrix).
args <- commandArgs(TRUE);stopifnot(length(args)==2)
S<-as.matrix(read.csv(file.path(args[1],'S.csv'),row.names=1,check.names=FALSE));V<-as.matrix(read.csv(file.path(args[1],'V.csv'),row.names=1,check.names=FALSE))
ids<-c('O','C','E','A','N','ASD_early','ASD_late');stopifnot(identical(rownames(S),ids),min(eigen(cov2cor(S),symmetric=TRUE)$values)>0,min(eigen(V,symmetric=TRUE)$values)>0)
lo<-lower.tri(S,diag=TRUE);theta<-S[lo];fn<-function(x){M<-matrix(0,7,7);M[lo]<-x;M<-M+t(M)-diag(diag(M));R<-cov2cor(M);r<-R[1:5,6:7];B<-solve(R[1:5,1:5],r);a<-rbind(B,colSums(B*r));a[,2]-a[,1]}
e<-fn(theta);J<-sapply(seq_along(theta),function(i){h<-1e-6*max(abs(theta[i]),.01);p<-m<-theta;p[i]<-p[i]+h;m[i]<-m[i]-h;(fn(p)-fn(m))/(2*h)});W<-J%*%V%*%t(J);se<-sqrt(diag(W));p<-2*pnorm(-abs(e/se));q<-drop(t(e[1:5])%*%solve(W[1:5,1:5],e[1:5]));out<-data.frame(term=c(ids[1:5],'R2'),estimate=e,SE=se,CI_low=e-1.96*se,CI_high=e+1.96*se,P=p);write.table(out,args[2],sep='\t',row.names=FALSE,quote=FALSE);cat('Joint Wald',q,'P',pchisq(q,5,lower.tail=FALSE),'\n')
