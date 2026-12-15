# Entirely different exact recursion via full permutations and polynomial multiplication.
# R double precision is used only after probabilities are normalized at each step.
runs <- read.csv("results/order_runs.csv")
options(digits=12)
permute<-function(a){
  if(length(a)==1)return(matrix(a))
  do.call(rbind,lapply(a,function(x)cbind(x,permute(a[a!=x]))))
}
cost<-function(x)sum(abs(diff(x)))
dist<-lapply(2:7,function(k){
  p<-permute(seq_len(k));tabulate(apply(p,1,cost)+1)/factorial(k)
})
convolve0<-function(a,b){
  x<-numeric(length(a)+length(b)-1)
  for(i in seq_along(a))x[(i-1)+seq_along(b)]<-x[(i-1)+seq_along(b)]+a[i]*b
  x
}
table0<-function(d){
  R<-lapply(strsplit(d$q,'|',fixed=TRUE),function(q)log(as.numeric(q)))
  m<-lengths(R)
  sel<-which(m>2)
  H<-Reduce(convolve0,dist[m[sel]-1],init=1)
  S<-seq_along(H)-1
  D<-sum(vapply(R[sel],function(q)cost(order(order(q))),numeric(1)))
  z<-sum(H*S);p<-min(1,2*sum(H[S<=D]),2*sum(H[S>=D]))
  f<-function(t){
    A<-log(H)+S*t;u<-exp(A-max(A));u/sum(u)
  }
  a<-uniroot(function(t)sum(f(t)[S>=D])-.025,c(-30,30),tol=1e-12)$root
  b<-uniroot(function(t)sum(f(t)[S<=D])-.025,c(-30,30),tol=1e-12)$root
  # Exact expected *moments*, summing over ordered distinct pairs within every run
  # before normalizing. No random draws, no covariance decomposition.
  EX<-sum(vapply(R,function(q)sum(q)*(length(q)-1)/length(q),numeric(1)))
  EXX<-sum(vapply(R,function(q)sum(q*q)*(length(q)-1)/length(q),numeric(1)))
  EXY<-sum(vapply(R,function(q)sum(outer(q,q)[row(q%o%q)!=col(q%o%q)])/length(q),numeric(1)))
  n<-sum(m-1)
  data.frame(selection=d$selection[1],D=D,E=z,p=p,lo=1-sum(f(b)*S)/z,hi=1-sum(f(a)*S)/z,moment_r=(n*EXY-EX^2)/(n*EXX-EX^2))
}
ts<-do.call(rbind,lapply(split(runs,runs$selection),table0))
print(ts);write.csv(ts,"results/r_order.csv",row.names=FALSE)
