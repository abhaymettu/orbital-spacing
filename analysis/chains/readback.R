# Independent paths. Use clipping rectangles around each point and a different axis calibration.
options(digits=11)
clips <- function(path, width, scale, count, prefix) {
  rows <- readLines(path,warn=FALSE)
  only <- grep("^[0-9.]+ [0-9.]+ [0-9.]+ [0-9.]+ re$",rows,value=TRUE)
  dims <- read.table(text=sub(" re$","",only))
  frame <- unlist(dims[which.min(abs(dims$V3-width)),])
  box <- dims[abs(dims$V3-prefix)<.005 & abs(dims$V4-prefix)<.005,]
  stopifnot(nrow(box)==count)
  xy <- as.matrix(box[,1:2]+box[,3:4]/2)
  centers <- sweep(sweep(xy,2,frame[1:2],"-"),2,frame[3:4],"/")*log(scale)
  cat(path,nrow(centers),range(exp(centers)),"\n");centers
}
lower <- clips("work/chalmers8-Im9.bin",257.147,25,413,4.102)
higher <- clips("work/chalmers9-Im10.bin",188.265,4.2,331,3.344)
ref1 <- log(as.matrix(read.csv("results/fig7.csv")[,3:4]))
ref2 <- log(as.matrix(read.csv("results/fig8.csv")[,3:4]))
cat("alternative calibration deltas",max(abs(lower-ref1)),max(abs(higher-ref2)),"\n")
one <- lower[apply(lower,1,max)<log(4),]
idx <- apply(higher,1,function(x) which.max(as.numeric(apply(abs(sweep(one,2,x)),1,max)<1e-4)))
stopifnot(nrow(one)==331, length(unique(idx))==331, max(abs(one[idx,]-higher))<1e-4)
cat("nested triples",nrow(one),"worst axis difference",max(abs(one[idx,]-higher)),"\n")
left <- as.matrix(read.csv("../kepler/results/plot.csv")[,3:4])
# independent marginal significance by regularized incomplete beta
sig <- function(r,n) pbeta(1-r*r,(n-2)/2,1/2)
for (z in list(log(left),higher,lower)) {
  for (v in list(z,exp(z))) {
    r <- cor(v[,1],v[,2]);n <- nrow(v)
    print(c(n=n,r=r,beta=sig(r,n),Pearson=cor.test(v[,1],v[,2])$p.value))
    stopifnot(abs(cor.test(v[,1],v[,2])$p.value/sig(r,n)-1) < 1e-7)
  }
}
stopifnot(sig(.455,165)<sig(.305,331))
print(c(left_max=sig(.455,165),right_min=sig(.305,331)))
