# Regenerate the two comparisons using only the tabulated source positions.
args=commandArgs(TRUE);d=if(length(args))args[1] else 'reference'
out=if(length(args)>1)args[2] else 'regenerated'
if(!exists('compact_only',inherits=FALSE))compact_only=FALSE
if(compact_only){ d='build';out='build/figures' }
dir.create(out,recursive=TRUE,showWarnings=FALSE)
tab=function(k)read.csv(file.path(d,paste0(k,'.csv')),stringsAsFactors=FALSE,check.names=FALSE)
L=tab('left');R=tab('direct8');links=tab('join');links=links[!is.na(links$left),]
R$host=tab('right')$host
L$host=L$kic;L$x=L$x_table;L$y=L$y_table
L$shared=L$mark %in% links$left;R$shared=R$mark %in% links$right
stopifnot(sum(L$shared)==129,sum(R$shared)==129)
ink='#142A3C';blue='#005E92';muted='#425A6B';rule='#CBD6DB';pale='#EAF2F6';amber='#BD5800'
W=11.5;H=7.55
label=function(x,y,s,size=10,col=ink,b=1,align=0,...)text(x,y,s,cex=size/10,col=col,font=b,adj=c(align,.5),...)
ln=function(x1,y1,x2,y2,col=rule,wd=.9,...)segments(x1,y1,x2,y2,col=col,lwd=wd,...)
panel=function(x,y,w,h,col)rect(x,y,x+w,y+h,col=col,border=NA)
fmt=function(x,n=3)sub('^(-?)0[.]','\\1.',sprintf(paste0('%.',n,'f'),x))
begin=function(title,sub,tag){
 par(mar=rep(0,4),xaxs='i',yaxs='i',family='sans',las=1)
 plot.new();plot.window(c(0,W),c(0,H));panel(0,0,W,H,'white')
 label(.43,7.21,tag,9.4,blue,2);ln(.43,7.02,11.07,7.02)
 label(.42,6.69,title,20,ink,2)
 label(.44,6.32,sub,10.4,muted)
}
savePlot=function(n,f){
 for(k in 'pdf'){
   dest=file.path(out,paste0(n,'.',k))
   pdf(dest,width=W,height=H,pointsize=10,useDingbats=FALSE,bg='white',family='Helvetica',title=n,version='1.4')
   f();dev.off()
   target=file.path(out,n)
   if(!nzchar(Sys.which('pdftoppm'))){message('PDF only. Install pdftoppm for PNG.');next}
   code=system2('pdftoppm',c('-r','200','-singlefile','-png',shQuote(dest),shQuote(target)))
   stopifnot(code==0,file.exists(paste0(target,'.png')))
 }
}
addpanel=function(df,x0,letter,title,subtitle){
  w=3.96;y0=1.48
  sc=function(x)log(x)/log(4)*w
  ticks=c(1,1.25,1.5,2,2.5,3,4)
  label(x0,5.93,letter,11,blue,2);label(x0+.26,5.93,title,12,ink,2)
  label(x0,5.67,subtitle,9.6,muted)
  for(i in seq_along(ticks)){
    x=sc(ticks[i])
    ln(x0+x,y0,x0+x,y0+w,'#E2E9EC',.8);ln(x0,y0+x,x0+w,y0+x,'#E2E9EC',.8)
    label(x0+x,y0-.14,as.character(ticks[i]),8.7,muted,align=.5)
    label(x0-.10,y0+x,as.character(ticks[i]),8.7,muted,align=1)
  }
  ln(x0,y0,x0+w,y0+w,'#8096A1',1.15,lty=2)
  ln(x0,y0,x0+w,y0,muted);ln(x0,y0,x0,y0+w,muted)
  label(x0+w/2,1.10,'Outer period / inner period, first pair',9.6,ink,align=.5)
  label(x0-.545,y0+w/2,'Outer period / inner period, next pair',9.6,ink,align=.5,srt=90)
  for(s in c(FALSE,TRUE)){
    k=df$shared==s
    points(x0+sc(df$x[k]),y0+sc(df$y[k]),pch=if(s)16 else 0,cex=if(s)1.01 else .88,col=if(s) adjustcolor(blue,.78) else '#566C7B',lwd=1.08)
  }
  # Place values in the empty upper-left corner.
  s=cor.test(log(df$x),log(df$y));p=formatC(s$p.value,digits=2,format='e')
  label(x0+.12,y0+w-.18,paste('r =',fmt(s$estimate)),12,ink,2)
  label(x0+.12,y0+w-.42,paste('p =',p),9,muted)
}
pairs=function(strict){
  a=if(strict)L[L$bridge==0,] else L
  begin(if(strict)'Orbital spacing across consecutive planet triples' else 'Orbital spacing as plotted in Figure 8',
        'Each point compares the period ratios of two pairs. Both ratios must be below four. The dashed line marks equal ratios.',
        if(strict)'01    /    CONSECUTIVE TRIPLES' else 'S1    /    ORIGINAL POINT SETS')
  addpanel(a,1.20,'A','California-Kepler Survey',sprintf('%d comparisons on %d stars',nrow(a),length(unique(a$host))))
  addpanel(R,6.65,'B','2024 period catalogue','331 triples on 217 stars')
  if(!strict)points(1.20+log(L$x[L$bridge==1])/log(4)*3.96,1.48+log(L$y[L$bridge==1])/log(4)*3.96,pch=4,lwd=2.2,col=amber,cex=1.55)
  points(.55,.72,pch=16,cex=1,col=blue);label(.72,.72,'Same 129 triples in both panels',9.3,ink,2)
  points(3.72,.72,pch=0,cex=1,col=muted);label(3.88,.72,'Other comparisons',9.3)
  if(strict)label(6.46,.72,'On the shared triples, r = .42655 and .42638.',9.4,blue,2)
  else {points(6.53,.72,pch=4,cex=1.1,lwd=2,col=amber);label(6.70,.72,'Three comparisons across an excluded gap',9.4,ink,2)}
  ln(.44,.50,11.06,.50)
  label(.44,.28,'Pearson r on log ratios. Nominal two-sided p assumes independent points. Triples share planets and stars.',9,muted)
}
savePlot('figure8-corrected',function()pairs(TRUE))
savePlot('figure8-as-plotted',function()pairs(FALSE))
contrast=function(){
 begin('The difference shrinks on the same stars',
 'Change in Pearson r on log ratios, 2024 minus 2018. Each row uses a different comparison.',
 '02    /    WHAT CATALOGUE OVERLAP CHANGES')
 q=tab('contrasts');stopifnot(identical(q$view,c('drawn','literal','same_hosts','same_planets')))
 x0=4.40;xf=9.04;sx=function(x)x0+(x+.34)/.39*(xf-x0)
 for(k in c(-.3,-.2,-.1,0)){
  ln(sx(k),1.95,sx(k),5.67,if(k==0)muted else rule,if(k==0)1.3 else .8,lty=if(k==0)2 else 1)
  label(sx(k),1.74,if(k==0)'0' else fmt(k,1),9.5,muted,align=.5)
 }
 label(.45,5.86,'Selection',10,muted,2)
 label(3.79,5.86,'Stars',10,muted,2,1)
 label(6.65,5.86,'Difference and 95% interval',10,muted,2,.5)
 label(11,5.86,'Change in r',10,muted,2,1)
 name=c('Both panels as printed','Consecutive triples only','The 90 shared stars','Identical ordered triples')
 for(i in 1:4){
  t=q[i,];h=5.17-.92*(i-1)
  ln(.45,h+.47,11.03,h+.47)
  label(.45,h+.10,name[i],11,ink,2)
  label(.45,h-.16,sprintf('%d earlier, %d later',t$n_left,t$n_right),9.6,muted)
  label(3.79,h,t$hosts,11,ink,1,1)
  ln(sx(t$low),h,sx(t$high),h,blue,2.25)
  points(sx(t$diff),h,pch=if(i<3)16 else 15,col=blue,cex=1.38)
  vals=if(i<4)sprintf('[%.3f, %.3f]',t$low,t$high) else sprintf('[%.5f, %.5f]',t$low,t$high)
  label(11,h+.10,sprintf(if(i<4)'%+.3f' else '%+.5f',t$diff),11,ink,2,1)
  label(11,h-.15,vals,8.7,muted,align=1)
 }
 panel(.44,.77,10.62,.70,pale)
 label(.62,1.12,'129 identical triples around 87 stars give almost the same correlation in both catalogues.',11.2,blue,2)
 label(.44,.46,'50,000 whole-star bootstrap draws. A star common to both panels receives the same weight in each draw.',9.3,muted)
 label(.44,.23,'The first two rows include all 231 distinct stars. The last two restrict the original panels separately. These rows overlap.',9.3,muted)
}
savePlot('shared-stars',contrast)
sizeplot=function(){
 begin('The remaining size association lies between systems',
 'Each point pairs an orbital period ratio with the mean radius of the two planets. Both axes use log scales.',
 '03    /    READING THE SIZE RESULT IN FIGURE 10')
 z=tab('radius_membership');h=z$mean<1
 x0=.99;y0=1.68;w=4.18
 sx=function(x)x0+log(x)/log(25)*w
 sy=function(y)y0+log(y/.4)/log(20/.4)*w
 for(t in c(1,1.5,2,3,4,6,10,15,25)){
  ln(sx(t),y0,sx(t),y0+w,'#E2E9EC');label(sx(t),y0-.16,as.character(t),8.6,muted,align=.5)
 }
 for(t in c(.4,.6,1,2,4,8,12,20)){
  ln(x0,sy(t),x0+w,sy(t),'#E2E9EC');label(x0-.105,sy(t),as.character(t),8.8,muted,align=1)
 }
 stopifnot(min(z$mean)>=.4,max(z$mean)<=20,max(z$ratio)<25)
 ln(x0,y0,x0+w,y0,muted);ln(x0,y0,x0,y0+w,muted)
 ln(x0,sy(1),x0+w,sy(1),ink,1.1,lty=2)
 points(sx(z$ratio[!h]),sy(z$mean[!h]),pch=16,cex=.81,col=adjustcolor(blue,.48))
 points(sx(z$ratio[h]),sy(z$mean[h]),pch=2,cex=.96,lwd=1.3,col=amber)
 label(x0+w/2,1.19,'Period ratio',10,ink,align=.5)
 label(.37,y0+w/2,'Mean radius of the pair (Earth radii)',10,ink,align=.5,srt=90)
 q=tab('size_components');u=q[q$variant=='radius_residual',]
 stopifnot(u$pairs==sum(!h),sum(h)==21)
 X=5.74
 label(X,5.70,'What changes after the 21 exclusions?',12,ink,2)
 label(X,5.38,'Pearson r on logs, with whole-star bootstrap intervals',9.6,muted)
 sc=function(u)X+(.18+u)/.47*5.10
 for(j in c(-.1,0,.1,.2)){
   ln(sc(j),2.25,sc(j),4.50,if(j==0)muted else rule,.9,lty=if(j==0)2 else 1)
   label(sc(j),2.06,if(j==0)'0' else fmt(j,1),9.1,muted,align=.5)
 }
 for(i in 1:3){
    vals=list(unlist(q[1,c('r','r_lo','r_hi')]),unlist(u[c('r','r_lo','r_hi')]),unlist(u[c('within','within_lo','within_hi')]))[[i]]
    ht=4.48-(i-1)*1.04
    panel(X,ht+.22,5.2,.36,'white')
    label(X,ht+.39,c('All 554 pairs','533 retained pairs','Retained, centered within each star')[i],10,ink,2)
    label(10.98,ht+.39,sprintf('%+.3f',vals[1]),10,ink,2,1)
    ln(sc(vals[2]),ht,sc(vals[3]),ht,blue,2)
    points(sc(vals[1]),ht,pch=if(i==3)15 else 16,cex=1.3,col=blue)
 }
 label(X,1.48,'The retained pairs show a weak pooled relationship.',10,ink,2)
 label(X,1.19,'Within a star, the interval includes zero.',10,ink,2)
 points(.65,.78,pch=2,col=amber,cex=1.1);label(.80,.78,'21 pairs below one Earth radius on average',9.4)
 points(5.89,.78,pch=16,col=blue,cex=1.1);label(6.05,.78,'533 retained pairs on 221 stars',9.4)
 ln(.44,.55,11.06,.55)
 label(.44,.30,'Intervals use 50,000 resamples of stars. Centering subtracts the host mean log value on each axis.',9,muted)
}
if(!compact_only)savePlot('size-and-spacing',sizeplot)
