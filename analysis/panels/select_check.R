# Use raw membership rather than the Python selection flags for the core contrast.
d=read.csv('results/exposure.csv',stringsAsFactors=FALSE,colClasses='character')
cks=readLines('../kepler/raw/table1.dat')
kics=unique(trimws(substr(cks[startsWith(cks,'K0')],8,15)))
stopifnot(length(kics)==355L,all((d$kic %in% kics)==(d$cks=='1')))
s=read.csv('results/selection.csv')
h=read.csv('results/planets.csv',check.names=FALSE)
stopifnot(!anyDuplicated(h$planet))
discov=sapply(strsplit(d$planet_ids,'|',fixed=TRUE),function(a) all(h$method[match(a,h$planet)]=='Transit'))
stopifnot(all(discov==(d$discovery_transit=='1')))
d$x=log(as.numeric(d$x));d$y=log(as.numeric(d$y))
v=list()
for(t in c(4,25)){
  for(z in list('transits','discovery_transit','with_radius')){
    cond=pmax(d$x,d$y)<log(t) & d[[z]]=='1'
    r=NULL;se=NULL
    for(w in c('CKS','nonCKS')){
      a=d[cond & ((d$kic %in% kics)==(w=='CKS')),]
      f=function(x)cor(x$x,x$y)
      q=s[s$selection==paste(t,w,z,sep='_'),]
      # Independent delete-one-host jackknife and centered covariance.
      groups=unique(a$key);u=sapply(groups,function(g)f(a[a$key!=g,]))
      jse=sqrt(sum((u-mean(u))^2)*(length(u)-1)/length(u))
      n=nrow(a);x=as.numeric(scale(a$x));y=as.numeric(scale(a$y))
      zscore=(x*y-.5*f(a)*(x^2+y^2))/(n-1)
      st=sqrt(sum(rowsum(zscore,a$key)^2)*length(u)/(length(u)-1))
      stopifnot(nrow(q)==1,n==q$n,length(u)==q$stars,abs(f(a)-q$r)<1e-10,abs(st-q$se)<1e-10)
      r=c(r,f(a));se=c(se,jse)
    }
    err=sqrt(sum(se^2));v[[paste(t,z,sep='_')]]=c(diff(r),err,2*pnorm(-abs(diff(r))/err))
  }
}
a=as.data.frame(do.call(rbind,v));names(a)=c('diff','jack_SE','p');a$holm=p.adjust(a$p,'holm')
write.csv(a,'results/selection_jack.csv');print(a)
