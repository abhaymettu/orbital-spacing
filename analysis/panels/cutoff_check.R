# Independent checks of the cutoff sweep, directly from the broad panel.
options(digits=11)
r=function(x)read.csv(paste0('results/',x,'.csv'))
raw=r('direct7')
g=r('cutoffs')
# At the exact boundary, avoid the last-place tie among copies of one gap by
# reconstructing cumulative blocks in decreasing order of the limiting cut.
x=log(raw$x);y=log(raw$y);k=pmax(x,y)
keep=g[g$selection=='events'&g$n<=413,]
index=order(k)
recovered=sapply(keep$n,function(n)cor(x[index[seq_len(n)]],y[index[seq_len(n)]]))
stopifnot(max(abs(keep$r-recovered))<1e-10)
cat('distinct plotted samples',nrow(keep),'maximum r',max(recovered),'n',keep$n[which.max(recovered)],'\n')
direct=r('direct8')
stopifnot(max(abs(cor(log(direct$x),log(direct$y))-cor(x[k<log(4)],y[k<log(4)])))<1e-10)
pt=r('parent')
tail=r('tail')
seqs=lapply(split(pt$days,pt$host),function(p)diff(log(sort(p))))
# Enumerate exact joint laws of high-high counts using runs of binary
# occupancy. k positive cells in m slots grouped into g positive runs
# admit C(k-1,g-1)*C(m-k+1,g) patterns. They contribute k-g adjacencies.
for(i in 1:nrow(tail)){
  t=tail[i,];s=lapply(seqs,function(x)x>=log(t$cut))
  inner=unlist(lapply(s,function(x)head(x,-1)));outer=unlist(lapply(s,function(x)tail(x,-1)))
  cells=table(outer,inner)
  stopifnot(all(cells==c(t$low_low,t$low_high,t$high_low,t$high_high)))
  d=1
  for(v in s){
    m=length(v);h=sum(v);if(h<2)next
    r=seq_len(h);p=rev(choose(h-1,r-1)*choose(m-h+1,r)/choose(m,h))
    add=rep(0,length(d)+length(p)-1)
    for(j in seq_along(p))add[seq_along(d)+j-1]=add[seq_along(d)+j-1]+d*p[j]
    d=add
  }
  stopifnot(abs(sum(d)-1)<1e-10)
  q=seq_along(d)-1
  p=min(1,2*sum(d[q<=t$high_high]),2*sum(d[q>=t$high_high]))
  stopifnot(abs(p-t$two_sided)<1e-11,abs(sum(d*q)-t$conditional_mean)<1e-11)
}
cat('Seven high-high laws, exact runs formula agrees.\n')
