# Independent checks using base R. Rebuild compact samples, integrate a
# marginal density, and calculate swaps via concordance (no variance code).
options(stringsAsFactors=FALSE,digits=12)
Sys.setlocale("LC_COLLATE","C")
getd=function(f)read.csv(paste0("results/",f,".csv"),check.names=FALSE)
bits=function(x)as.numeric(strsplit(x,"|",fixed=TRUE)[[1]])
mut=function(x)mean((x-mean(x))^2)
al=getd("allocations")
d=getd("hostspans")
sw=getd("swap_totals")
mu=getd("allocation_totals")
P=getd("parent")
ck=readLines("../kepler/raw/table1.dat",warn=FALSE)
ck=ck[startsWith(ck,"K0")]
kic=as.integer(substr(ck,8,15))
stopifnot(length(ck)==909,length(unique(kic))==355)
id=getd("hosts")
outside=setdiff(id$host,id$host[id$kic %in% kic])
W=split(as.numeric(substr(ck,69,82)),substr(ck,1,6))
T=split(P$days,P$host)
restrict=function(a)names(a)[sapply(a,function(x)length(x)>2&&max(diff(log(sort(x))))<log(4))]
stopifnot(setequal(al$host[al$group=="W"],restrict(W)),
          setequal(al$host[al$group=="P"],restrict(T)),
          setequal(al$host[al$group=="Poutside"],intersect(restrict(T),outside)))
Q=lapply(al$q,bits)
for(i in seq_along(Q)){
 h=al$host[i];p=if(al$group[i]=="W")W[[h]] else T[[h]]
 stopifnot(abs(al$first[i]-min(p))<1e-10,max(abs(diff(log(sort(p)))-Q[[i]]))<3e-5,
           abs(al$variance[i]-mut(Q[[i]]))<1e-10)
}
# Integrate density of one log gap. Slice volume for other m-1 gaps
# is proportional to the density of their sum (Irwin-Hall).
integral=function(z,lo,hi=log(4)){
 m=length(z);a=(sum(z)-m*lo)/(hi-lo)
 a=min(a,m-a)
 if(m==2)return((hi-lo)^2*a^2/12)
 upper=min(a,1)
 dens=function(x){
   s=0
   for(k in 0:(m-1))s=s+(-1)^k*choose(m-1,k)*pmax(a-x-k,0)^(m-2)
   s
 }
 knots=sort(unique(c(0,upper,pmax(0,pmin(upper,a-(0:m))))))
 area=function(f)sum(sapply(seq_len(length(knots)-1),function(j)
   integrate(f,knots[j],knots[j+1],rel.tol=1e-10,abs.tol=1e-15)$value))
 (hi-lo)^2*area(function(x)(x-a/m)^2*dens(x))/area(dens)
}
mp=match(paste(substr(d$group,1,1),d$host),paste(al$group,al$host))
err=mapply(integral,Q[mp],log(d$floor))-d$expect_unrestricted
cat("Integrals checked",nrow(d),"max abs",max(abs(err)),"\n")
stopifnot(max(abs(err))<1e-10)
# Variance equals the sum of squared distances for unordered slot pairs / m^2.
# Explicitly average all possible partners between slots for the expectation.
for(i in 1:nrow(mu)){
  f=strsplit(mu$name[i],"-",fixed=TRUE)[[1]]
  idx=which(al$group==f[1]);gg=split(idx,paste(al$m[idx],al$radius[idx]))
  averages=sapply(gg,function(z){
    x=do.call(rbind,Q[z]);m=ncol(x)
    if(f[2]=="all")m0=sum(dist(as.numeric(x))^2)/choose(length(x),2)*choose(m,2)/m^2 else
      m0=sum(combn(m,2,function(ab)mean(outer(x[,ab[1]],x[,ab[2]],"-")^2)))/m^2
    m0*length(z)
  })
  stopifnot(abs(sum(averages)/length(idx)-mu$analytic[i])<1e-12)
}
cat("Analytic allocation expectations via all pair distances",nrow(mu),"passed\n")
for(i in seq_len(nrow(sw))){
  f=strsplit(sw$name[i],"-",fixed=TRUE)[[1]]
  idx=which(al$group==f[1]);b=as.numeric(f[2])
  step=function(q)if(b==0) 0 else floor(log2(prod(exp(q)))/b)
  cell=sapply(Q,step)
  groups=split(idx,paste(al$m[idx],al$radius[idx],cell[idx]))
  win=lose=failed=blocked=0
  for(z in groups){
    z=z[order(al$first[z],al$host[z])]
    for(j in seq_len(floor(length(z)/2))){
      l=z[j*2-1];r=z[j*2];q=Q[[l]];v=Q[[r]];m=length(q)
      qq=c(q[-m],v[m]);vv=c(v[-m],q[m])
      detect=function(a,h){
        if(f[1]!="W")return(TRUE)
        p=al$first[h]*cumprod(c(1,exp(a)))
        return(all(p<bits(al$limit[h]))&&max(p)<=1071)
      }
      if(step(qq)!=cell[l]||step(vv)!=cell[r]){blocked=blocked+1;next}
      if(!all(detect(q,l),detect(qq,l),detect(v,r),detect(vv,r))){failed=failed+1;next}
      g=sign(prod(exp(q[-m]))-prod(exp(v[-m])))*sign(q[m]-v[m])
      win=win+(g==1);lose=lose+(g== -1)
    }
  }
  p=2*pbinom(min(win,lose),win+lose,.5)
  stopifnot(win==sw$same[i],lose==sw$swapped[i],failed==sw$snr[i],blocked==sw$cut[i],
            abs(min(p,1)-sw$p[i])<1e-10)
}
stopifnot(max(abs(p.adjust(sw$p,"holm")-sw$holm_p))<1e-12,
          max(abs(p.adjust(mu$p,"holm")-mu$holm_p))<1e-12)
cat("Concordance, exclusions, two-sided sign and Holm",nrow(sw),"passed\n")
