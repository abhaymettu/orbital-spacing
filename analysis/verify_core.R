# Standalone base R readback from the chart centres, original table and the crosswalk.
# Rscript --vanilla verify_core.R reference
options(digits=10)
args=commandArgs(TRUE)
dir_in=if(length(args))args[1] else 'reference'
readtab=function(s)read.csv(file.path(dir_in,paste0(s,'.csv')),check.names=FALSE,stringsAsFactors=FALSE)
a=readtab('left');b=readtab('right');c7=readtab('direct7');c8=readtab('direct8')
link=readtab('linkage');join=readtab('join')
j=join[!is.na(join$left),];v=readtab('exposure')
stopifnot(!anyDuplicated(a$mark),!anyDuplicated(b$mark),nrow(a)==165,nrow(b)==331,
    nrow(c7)==413,nrow(c8)==331,all(a$mark==seq_len(nrow(a))),all(b$mark==seq_len(nrow(b))),
    length(intersect(unique(a$kic),unique(na.omit(b$kic))))==90,nrow(j)==129,
    length(unique(j$kic))==87,!anyDuplicated(j$left),!anyDuplicated(j$right),
    all(a$planets[j$left]==j$koi),all(b$kic[j$right]==a$kic[j$left]),
    all(j$kic==b$kic[j$right]))
# The authors' PDF has ratio coordinates to about 11 significant digits.
eligible=pmax(c7$x,c7$y)<4
stopifnot(identical(as.integer(which(eligible)),as.integer(link$fig7[!is.na(link$fig8)])),
    max(abs(log(c7$x[eligible]/c8$x)),abs(log(c7$y[eligible]/c8$y)))<1e-9,
    max(abs(log(c8$x/b$x)),abs(log(c8$y/b$y)))<3e-5)
# Distinct endpoint and pair counts require no arithmetic assumption about unbroken stars.
count=function(p){
  pl=strsplit(p,'|',fixed=TRUE)
  links=unlist(lapply(pl,function(u)paste(u[c(1,length(u)-1)],u[c(2,length(u))])))
  c(length(unique(unlist(pl))),length(unique(links)),length(pl))
}
literal=a$bridge==0
stopifnot(all(count(b$planets)==c(767,549,331)),all(count(a$planets[literal])==c(368,265,162)),
          all(count(a$planets)==c(376,269,165)),all(count(v$planet_ids)==c(957,685,413)))
# Independently reconstruct both cuts on the row-level records. Ratio belongs to the outer planet.
q=readLines('kepler/raw/table1.dat',warn=FALSE);q=q[startsWith(q,'K0')]
cks=split(q,substr(q,1,6))
retrieve=function(lines,bridge){
  p=as.numeric(substr(lines,69,82));n=order(p);p=p[n];name=substr(lines[n],17,25)
  r=tail(p,-1)/head(p,-1);i=which(r<4)
  if(length(i)<2)return(NULL)
  first=head(i,-1);last=tail(i,-1)
  valid=bridge | last==first+1
  data.frame(k=seq_along(first),ko=substr(name[1],1,6),x=r[first],y=r[last],
      id=vapply(seq_along(first),function(k)paste(unique(name[c(first[k],first[k]+1,last[k],last[k]+1)]),collapse='|'),''))[valid,]
}
for(bridge in c(TRUE,FALSE)){
  tab=do.call(rbind,lapply(cks,retrieve,bridge=bridge))
  m=if(bridge)a else a[literal,]
  ids=match(tab$id,m$planets)
  stopifnot(length(ids)==nrow(m),!anyNA(ids),!anyDuplicated(ids),
     max(abs(tab$x-m$x_table[ids]),abs(tab$y-m$y_table[ids]))<1e-10)
  if(bridge)stopifnot(all(tab$id[order(tab$k,tab$ko)]==m$planets))
}
cat('Recovered 165 / 162 comparisons from Table 1 and 331 / 413 from Figure 7. Shared triples',nrow(j),'\n')
stats=function(x,y){
 n=length(x)
 r=cor(log(x),log(y))
 pv=function(s)2*pt(-abs(s)*sqrt((n-2)/(1-s^2)),n-2)
 c(n=n,r=r,p=pv(r),raw=cor(x,y),raw_p=pv(cor(x,y)),rho=cor(x,y,method='spearman'),rank_approx_p=pv(cor(x,y,method='spearman')))
}
u=rbind(earlier=stats(a$x_table,a$y_table),later=stats(c8$x,c8$y),
        literal=stats(a$x_table[literal],a$y_table[literal]),broad=stats(c7$x,c7$y),
        overlap_left=stats(a$x_table[j$left],a$y_table[j$left]),
        overlap_right=stats(c8$x[j$right],c8$y[j$right]))
print(u)
pv=function(x,n)pbeta(1-x*x,(n-2)/2,.5)
stopifnot(max(abs(u[,'r']-c(.459704,.295102,.464073,.306103,.426554,.426376)))<1e-6,
          all(u[2,c('p','raw_p','rank_approx_p')]>u[1,c('p','raw_p','rank_approx_p')]),
          pv(.455,165)<pv(.305,331),u[1,'p']<1e-5,u[2,'p']<1e-7)
cat('Nominal right/left p',u[2,'p']/u[1,'p'],'rounding-only minimum ratio',pv(.305,331)/pv(.455,165),'\n')
# Jackknife on the union of stars. Share each deletion across both frames.
left=as.character(a$kic);right=ifelse(is.na(b$kic),paste0('host-',b$host),as.character(b$kic))
keys=union(left,right)
d=function(g)cor(log(c8$x[right!=g]),log(c8$y[right!=g]))-cor(log(a$x_table[left!=g]),log(a$y_table[left!=g]))
deletions=sapply(keys,d)
stopifnot(length(keys)==231,all(deletions<0))
cat('Union host jackknife SE',sd(deletions)*230/sqrt(231),'range',range(deletions),'\n')
z=readtab('radius_membership');s=z[z$mean>=1,]
mx=log(s$mean);my=log(s$ratio);bmx=ave(mx,s$host);bmy=ave(my,s$host)
components=c(between=cov(bmx,bmy),within=cov(mx-bmx,my-bmy))/(sd(mx)*sd(my))
stopifnot(nrow(z)==554,nrow(s)==533,length(unique(s$host))==221,
    abs(cor(mx,my)-.12105)<1e-5,abs(sum(components)-cor(mx,my))<1e-10,
    components[1]>cor(mx,my),abs(cor(mx-bmx,my-bmy)+.028)<.001)
print(rbind(all=stats(z$ratio,z$mean),retained=stats(s$ratio,s$mean)))
print(components)
cat('Within r',cor(mx-bmx,my-bmy),'\nCore checks passed.\n')
