# Confirm all reported within/between decompositions by fitting host fixed effects,
# directly centring within each host. This second calculation uses source data
# from the plotting positions and CKS fields. It does not fit exchangeability.
options(digits=10,stringsAsFactors=FALSE)
getd=function(f)read.csv(paste0("results/",f,".csv"))
ref=getd("size_components")
x=getd("cks_size_plot");ck=getd("cks_sizes")
stopifnot(length(setdiff(x$key, ck$key))==27,
 sum(x$mark>0)==537,sum(x$swap)==504,sum(x$mark>0&x$swap==0)==42,
 abs(cor(log(x$x),log(x$y))-.262362949)<1e-7)
ta=readLines("../kepler/raw/table1.dat",warn=FALSE)
ta=ta[startsWith(ta,"K0")]
active=as.numeric(substr(ta,147,160))>0
tab=data.frame(R=as.numeric(substr(ta[active],147,160)),M=as.numeric(substr(ta[active],131,145)))
stopifnot(nrow(tab)==554, max(abs(sort(tab$R)-sort(x$x)))<5e-11,max(abs(sort(tab$M)-sort(x$y)))<6e-11)
ax=getd("radius_membership");am=getd("mass_membership");ps=getd("ps_choice")
kic=read.csv("raw/keplernames.csv")
ks=kic$kepid[kic$pl_name%in%getd('parent')$planet]
calc=function(dat){
  x=log(dat$ratio);y=log(dat$mean);h=factor(dat$host)
  xx=x-mean(x);yy=y-mean(y);a=ave(x,h);b=ave(y,h)
  rx=x-a;ry=y-b
  # Translation to the grand mean depends on the number of eligible pairs per star.
  q=sum(xx*yy);t=sqrt(sum(xx^2)*sum(yy^2));z=sum((a-mean(x))*(b-mean(y)))
  stopifnot(abs(q-z-sum(rx*ry))<1e-10)
  c(cor(x,y),z/t,sum(rx*ry)/t,cor(a,b),cor(rx,ry))
}
aaa=data.frame(host=ck$key,ratio=ck$x,mean=ck$y,kic=ck$kic,n=ck$planets)
errors=c()
for(i in 1:nrow(ref)){
  v=ref$variant[i];name=sub("_(full|residual|residual4)$","",v)
  if(name=="mass")set=am else if(name=="radius")set=ax else if(startsWith(name,"cks")){
    set=aaa
    if(name=="cks_parent")set=set[set$kic%in%ks,]
    if(startsWith(name,"cks_other"))set=set[!set$kic%in%ks,]
    if(endsWith(name,"multis"))set=set[set$n>=3,]
  }else{
    set=ps[ps$selection==if(startsWith(name,"default"))"default" else "all",]
    if(grepl("_",name))set=set[set$cohort==sub("^[^_]+_","",name),]
  }
  if(!endsWith(v,"full"))set=set[set$mean>=1,]
  if(endsWith(v,"4"))set=set[set$ratio<4,]
  stopifnot(nrow(set)==ref$pairs[i],length(unique(set$host))==ref$stars[i])
  u=calc(set)
  errors=c(errors,abs(u-as.numeric(ref[i,c("r","between_component","within_component","between","within")])))
}
cat("R centred moment contrasts",nrow(ref),max(errors),"\n")
stopifnot(max(errors)<1e-10)
# Compare canonical log slopes after host fixed effects via explicit regressions.
for(z in list(ax,ax[ax$mean>=1,],am)){
 u=cor(resid(lm(log(ratio)~factor(host),data=z)),resid(lm(log(mean)~factor(host),data=z)))
 cat("OLS residual check",nrow(z),u,"\n")
 stopifnot(abs(u-calc(z)[5])<1e-10)
}
