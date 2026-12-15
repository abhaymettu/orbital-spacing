# Independent vector recurrence and interval counts, using true ticks and graph components.
X <- readLines("work/Pratio_pratio25.bin",warn=FALSE)
ix <- grep("/P0 Do",X,fixed=TRUE)
stopifnot(length(ix)==413)
D <- t(vapply(strsplit(X[ix]," +"),function(y){
    stopifnot(identical(y[1:4], c("1","0","0","1")))
    as.numeric(y[5:6])
},numeric(2)))
L <- sweep(sweep(apply(D,2,cumsum),2,c(84.54375,73.340625)),2,c(468.72,498.96),"/")*log(25)
n <- nrow(L)
A <- abs(outer(L[,2],L[,1],"-"))<1e-9
j <- which(A,arr.ind=TRUE)
stopifnot(nrow(j)==141, all(j[,2]==j[,1]+1),!any(diag(A)))
groups <- cumsum(colSums(A)==0)
seqs <- lapply(split(data.frame(x=L[,1],y=L[,2]),groups),function(b)c(b$x[1],b$y))
# Represent each bin by edges of a path, never use a 'points + hosts' shortcut.
endpoints <- function(q,b,k){
    ok <- which(q<log(b))
    W <- lapply(ok,function(i) i:(i+1))
    groups <- list()
    for(i in seq_along(W)){
       if(i==1 || max(groups[[length(groups)]])<min(W[[i]])) groups <- append(groups,list(W[[i]]))
       else groups[[length(groups)]]<-union(groups[[length(groups)]],W[[i]])
    }
    gs <- Filter(function(x)length(x)>=k,groups)
    c(H=as.integer(length(gs)>0),R=length(gs),N=sum(lengths(gs)),E=sum(lengths(gs)-1),T=sum(pmax(lengths(gs)-2,0)))
}
get <- function(b,k) t(vapply(seqs,function(u)endpoints(u,b,k),numeric(5)))
p <- get(4,2);t0 <- get(4,3);w <- get(25,2)
print(rbind(all_visible=colSums(w),pair_visible=colSums(p),triple_visible=colSums(t0)))
stopifnot(all(colSums(p)==c(268,273,877,604,331)),all(colSums(t0)==c(217,218,767,549,331)))
cat("component numbers of split stars in 6:",which(p[,2]>1),"and in 8:",which(t0[,2]>1),"\n")
# Every one of the seven residual pairs adds both endpoints. They are on the ten
# hosts absent at 25, each with only three planets, hence cannot connect.
stopifnot(611-sum(p[,4])==275-sum(p[,1]),sum(p[,3])+2*(611-sum(p[,4]))==891)
H<-read.csv('results/parent.csv',check.names=FALSE)
P<-lapply(split(H,H$host),function(d)sort(d$days))
stopifnot(length(P)==282,length(unique(H$planet))==991,all(table(lengths(P))==c(184,65,22,9,1,1)))
Q<-lapply(P,function(x)diff(log(x)))
checks<-function(lim){
    E<-t(vapply(Q,function(q)endpoints(q,lim,2),numeric(5)))
    F<-t(vapply(Q,function(q)endpoints(q,lim,3),numeric(5)))
    M<-do.call(rbind,lapply(Q,function(q)cbind(head(q,-1),tail(q,-1))))
    M<-M[apply(M,1,max)<log(lim),]
    print(rbind(pair=colSums(E),triple=colSums(F)))
    cat('lim',lim,'r',cor(M[,1],M[,2]),'rho',cor(M[,1],M[,2],method='spearman'),'p',cor.test(M[,1],M[,2])$p.value,'\n')
    data.frame(limit=lim,stars=sum(E[,1]),planets=sum(E[,3]),pairs=sum(E[,4]),triples=sum(E[,5]),full_r=cor(M[,1],M[,2]),rho=cor(M[,1],M[,2],method='spearman'))
}
T<-do.call(rbind,lapply(c(4,25,Inf),checks))
stopifnot(all(T$planets==c(891,977,991)),all(T$pairs==c(611,695,709)),all(T$triples==c(331,413,427)))
write.csv(T,'results/r_parent.csv',row.names=FALSE)
reader<-function(nm)readLines(paste0('work/Hist_',nm,'.bin'),warn=FALSE)
tableB<-read.csv('results/margins.csv')
# Locate rectangle strokes directly, independently of the Python parser. Compare all increments.
for(f in c(2,5,6)){
    lab<-switch(as.character(f),'2'='period_npl','5'='pratio_npl25','6'='pratio_npl4')
    X<-reader(lab)
    steps<-switch(as.character(f),'2'=5.11753846154,'5'=5.544,'6'=7.186666666667)
    c0<-tableB[tableB$figure==f,]
    starts<-grep('^[0-9.]+ [0-9.]+ m$',X)
    starts<-starts[X[starts+4]=='h' & X[starts+6]=='B']
    starts<-head(starts,nrow(c0))
    y<-function(lines)as.numeric(sub('^.* ([0-9.]+) [ml]$','\\1',lines))
    b<-round((y(X[starts+3])-y(X[starts]))/steps)
    stopifnot(length(b)==nrow(c0),all(b==c0$published),all(b==c0$recovered))
    obs<-c()
    for(m in c('3','4','5','6+')){
        blk<-c0[c0$multiplicity==m,]
        # Independent bins via closed last interval. Count only planets with membership in this series.
        data<-if(f==2)P else lapply(Q,function(q)exp(q[q<log(if(f==5)25 else 4)]))
        data<-unlist(data[pmin(lengths(P),6)==as.numeric(sub('\\+','',m))])
        cuts<-c(blk$lower,tail(blk$upper,1)); cuts[1]<-cuts[1]-1e-7;cuts[length(cuts)]<-cuts[length(cuts)]+1e-7
        obs<-c(obs,hist(data,breaks=cuts,plot=FALSE,right=FALSE)$counts)
    }
    stopifnot(all(obs==b))
    cat('Fig',f,'matched all',length(obs),'bars. Sum',sum(obs),'\n')
}
# Independent period-only matching, with an identifier check.
left<-read.csv('results/left.csv');right<-read.csv('results/right.csv')
l<-left[left$bridge==0,]
d<-function(s) do.call(rbind,lapply(strsplit(s,'|',fixed=TRUE),function(v)log(as.numeric(v))))
a<-d(l$days);b<-d(right$days)
U<-do.call(pmax,lapply(1:3,function(j)abs(outer(a[,j],b[,j],'-'))))
U[is.na(outer(l$kic,right$kic,'=='))|!outer(l$kic,right$kic,'==')]<-Inf
w0<-which(U<=.01,arr.ind=TRUE)
stopifnot(nrow(w0)==129,length(unique(l$kic[w0[,1]]))==87,nrow(which(U<=.001,arr.ind=TRUE))==128)
ids<-read.csv('raw/keplernames.csv')
mp<-setNames(ids$koi_name,ids$pl_name)
for(i in 1:nrow(w0))stopifnot(all(strsplit(l$planets[w0[i,1]],'|',fixed=TRUE)[[1]]==mp[strsplit(right$planets[w0[i,2]],'|',fixed=TRUE)[[1]]]))
Y<-read.csv('results/direct8.csv')[w0[,2],]
cat('shared physical triples',nrow(w0),'on',length(unique(l$kic[w0[,1]])),'stars. r',
cor(log(l$x_table[w0[,1]]),log(l$y_table[w0[,1]])),cor(log(Y$x),log(Y$y)),'\n')
cat('OK\n')
