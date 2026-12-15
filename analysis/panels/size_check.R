# Fig 10. Direct independent read of the final journal form. Calibrate from
# unit and 4 labels on both axes. Transform neither, one or both variables.
options(digits=10)
ln=readLines('work/journal-10-Im12-Fm0.bin',warn=FALSE)
xy=grep('^1 0 0 1 .* cm /P0 Do$',ln,value=TRUE)
q=do.call(rbind,lapply(strsplit(xy,' +'),function(r)as.numeric(r[5:6])))
a=cumsum(q[,1]);b=cumsum(q[,2])
x=4^((a-106.884375)/(326.264701-106.884375))
y=4^((b-210.930065)/(452.294257-210.930065))
stopifnot(length(x)==554,sum(y<1)==21)
r=read.csv('results/radius_membership.csv')
stopifnot(max(abs(log(x/r$ratio)))<1e-7,max(abs(log(y/r$mean)))<1e-7)
cat("Largest point error after 1-to-4 tick calibration",max(abs(log(x/r$ratio))),max(abs(log(y/r$mean))),"\n")
cat("Minimum distance to either cut",min(abs(y-1)),min(abs(x-4)),"\n")
fmt=function(z)paste(round(z,7),collapse=' ')
one=function(z,w){
 g=cor.test(z,w,method="pearson")
 c(unname(g$estimate),g$p.value)
}
report=list()
for(g in c('all','residual','small','middle','giants','whole_remove','whole_keep')){
 sub=switch(g,all=rep(TRUE,length(x)),residual=y>=1,small=y<1,middle=y>=1&y<=4,giants=y>4,
   whole_remove=!r$host%in%r$host[y<1],whole_keep=!r$host%in%r$host[y>=1])
 for(setting in c('all','cut','system')){
  s= sub & switch(setting,all=TRUE,cut=x<4,system=!r$host%in%r$host[x>=4])
  if(sum(s)<4) next
  u=x[s];v=y[s];h=r$host[s]
  loglog=one(log(u),log(v));xr=one(log(u),v);yr=one(u,log(v))
  a=one(u,v);sp=one(rank(u),rank(round(v,6)))
  # First-order delete-one jackknife estimates, independent from derivatives
  f=unique(h)
  z=unlist(lapply(f,function(j)cor(log(u[h!=j]),log(v[h!=j]))))
  se=sd(z)*(length(f)-1)/sqrt(length(f))
  rec=data.frame(restriction=g,cut=setting,stars=length(f),n=length(u),
     r_log=loglog[1],p_log=loglog[2],jackknife=se,min_delete=min(z),max_delete=max(z),
     r_raw=a[1],p_raw=a[2],r_logx=xr[1],p_logx=xr[2],r_logy=yr[1],p_logy=yr[2],
     r_rank=sp[1],p_rank=sp[2])
  report[[paste(g,setting)]]=rec
  if(g %in% c('all','residual','small','middle'))cat(g,setting,length(u),fmt(c(loglog,a,sp,se,range(z))),"\n")
 }
}
write.csv(do.call(rbind,report),'results/size_rival.csv',row.names=FALSE)
