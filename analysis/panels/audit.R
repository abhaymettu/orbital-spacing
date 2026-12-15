# Rebuild the two panels from the printed table and the candidate orbital periods.
# Use no computed crossing list or saved correlations. Match independently to the graphics.
options(digits=10,stringsAsFactors=FALSE)
source("../chains/readback.R",chdir=TRUE)
ck <- readLines("../kepler/raw/table1.dat")
ck <- ck[startsWith(ck,"K0")]
tab <- data.frame(k=trimws(substr(ck,8,15)),p=as.numeric(substr(ck,69,82)),ko=substr(ck,17,25))
stopifnot(nrow(tab)==909,length(unique(tab$k))==355)
pair <- function(x){z <- diff(log(x)); cbind(head(z,-1),tail(z,-1))}
leftrows <- lapply(split(tab,tab$k),function(h){
 h <- h[order(h$p),];z <- diff(log(h$p));g <- which(z<log(4))
 if(length(g)<2)return(NULL)
 i <- head(g,-1);j <- tail(g,-1)
 data.frame(key=h$k[1],a=z[i],b=z[j],start=i,end=j,n=nrow(h),consecutive=j==i+1)
})
A <- do.call(rbind,leftrows)
P <- read.csv('results/planets.csv',colClasses="character")
KOI <- read.csv('raw/keplernames.csv',colClasses="character")
T <- read.csv('raw/orbits.csv',colClasses="character")
old <- read.csv('results/withdrawn.csv',colClasses="character")
T <- rbind(T[c('pl_name','pl_orbper','hostname')],old[c('pl_name','pl_orbper','hostname')])
# Every single period and planet name must be independently locatable.
key <- function(x,y,z) paste(x,y,round(as.double(z),8))
stopifnot(all(key(P$host,P$planet,P$days) %in% key(T$hostname,T$pl_name,T$pl_orbper)))
rightrows <- lapply(split(P,P$host),function(h){
 h <- h[order(as.numeric(h$days)),]
 id <- unique(na.omit(KOI$kepid[match(h$planet,KOI$pl_name)]))
 stopifnot(length(id)<=1)
 if(length(id)==0)id=paste0("external ",h$host[1])
 zz <- pair(as.numeric(h$days))
 ok <- apply(zz,1,max)<log(4)
 if(!any(ok))return(NULL)
 data.frame(key=id,a=zz[ok,1],b=zz[ok,2],n=nrow(h),host=h$host[1])
})
B <- do.call(rbind,rightrows)
matchfig <- function(rows,observed){
 M <- as.matrix(rows[,c('a','b')]); dist <- vapply(seq_len(nrow(M)),function(i)pmax(abs(M[i,1]-observed[,1]),abs(M[i,2]-observed[,2])),rep(0,nrow(observed)))
 hit <- dist<.0001
 stopifnot(all(rowSums(hit)==1),all(colSums(hit)==1))
 cat("unique matches",sum(hit),"maximum log residual",max(dist[hit]),"\n")
 k <- max.col(hit)
 out <- rows[k,];out$a=observed[,1];out$b=observed[,2]
 out
}
stopifnot(nrow(A)==165,nrow(B)==331)
A <- matchfig(A, log(left))
B <- matchfig(B, higher)
tag <- intersect(unique(A$key),unique(B$key))
cat("overlap",length(tag),sum(A$key%in%tag),sum(B$key%in%tag),"\n")
stopifnot(length(tag)==90,sum(A$key%in%tag)==144,sum(B$key%in%tag)==139)
r <- function(x) unname(cor(x$a,x$b))
new <- B[!B$key%in%tag,];cat("matched correlations",r(A),r(B),r(B)-r(A),"unique",r(new),"\n")
# Jackknife uses full recalculation, including all centering/scaling.
both <- union(A$key,B$key)
loo <- t(vapply(both,function(k)c(r(A[A$key!=k,]),r(B[B$key!=k,])),c(0.,0.)))
jk <- function(M){z <- sweep(M,2,colMeans(M));crossprod(z)*(nrow(M)-1)/nrow(M)}
V <- jk(loo)
print(V)
cat('deleting one star, se',sqrt(diag(V)),'for change',sqrt(V[1,1]+V[2,2]-2*V[1,2]),'range',range(loo[,2]-loo[,1]),'\n')
# Finite difference the ordinary weighted correlation, no influence function formula.
eps=1e-5
infl <- function(z) {
 vapply(both,function(k){
   f <- function(t)cov.wt(as.matrix(z[c("a","b")]),wt=1+t*(z$key==k),cor=TRUE)$cor[1,2]
   (f(eps)-f(-eps))/(2*eps)
 },0.)*sqrt(length(unique(z$key))/(length(unique(z$key))-1))
}
eA=infl(A);eB=infl(B);cat("finite-difference SE",sqrt(sum(eA^2)),sqrt(sum(eB^2)),sqrt(sum((eA-eB)^2)),"cov",sum(eA*eB),"\n")
# An entirely different resampling implementation. Resample hosts, bind both sides.
set.seed(1729)
mom <- function(d) {
 inner <- function(k) { w <- d[d$key==k,];x=w$a;y=w$b; c(length(x),sum(x),sum(y),sum(x^2),sum(y^2),sum(x*y)) }
 t(vapply(both,inner,rep(0,6)))
}
corr <- function(z){
 m <- z[,-1]/z[,1]
 (m[,5]-m[,1]*m[,2])/sqrt((m[,3]-m[,1]^2)*(m[,4]-m[,2]^2))
}
Z=cbind(mom(A),mom(B),mom(new))
samples <- do.call(rbind,lapply(1:50,function(j){
 boot <- t(rmultinom(1000,length(both),rep(1,length(both))))%*%Z
 a <- corr(boot[,1:6]);b <- corr(boot[,7:12]);c <- corr(boot[,13:18])
 cbind(a,b,b-a,c)
}))
unseen <- list(A=A,B=B,new=new)
ci <- apply(samples,2,quantile,c(.025,.5,.975))
print(ci)
write.csv(ci,'results/independent-intervals.csv')
write.csv(data.frame(rA=r(A),rB=r(B),diff=r(B)-r(A),new=r(new),seA=sqrt(sum(eA^2)),seB=sqrt(sum(eB^2)),seDiff=sqrt(sum((eA-eB)^2)),cov=sum(eA*eB)), 'results/independent-core.csv',row.names=FALSE)
write.csv(data.frame(id=B$key,host=B$host), 'results/independent-hosts.csv',row.names=FALSE)
