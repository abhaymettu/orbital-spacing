# Fresh path using clipping rectangles and geometry only. Reuse the already checked extraction of the PDF streams.
source('../chains/readback.R',chdir=TRUE)
form <- function(z) {
  # A gap equality can be accepted when two successive vector marks have matching coordinates.
  ns <- nrow(z)
  lens <- abs(z[-ns,2]-z[-1,1])
  same <- lens<.0001
  groups <- cumsum(c(1,!same))
  cat('readback runs',length(unique(groups)), 'max retained and minimum rejected error',max(lens[same]),min(lens[!same]),'\n')
  return(groups)
}
b <- form(lower)
t <- form(higher)
stopifnot(length(unique(b))==272,length(unique(t))==218)
o <- which(apply(lower,1,max)<log(4))
stopifnot(max(abs(higher-lower[o,]))<.0001)
a <- b[o]
same <- unique(data.frame(star=a,segment=t))
repeated <- unique(same$star[duplicated(same$star)])
cat("identified stars",length(unique(a)),"with split segments",repeated,"\n")
stopifnot(length(unique(a))==217,length(repeated)==1)
all <- which(b==repeated)
# Count physical indices used in the cut by direct set unions per run of the broad panel.
planets <- unlist(lapply(o,function(i) paste(b[i],i+(0:2))))
pairs <- unlist(lapply(o,function(i) paste(b[i],i+(0:1))))
cat('distinct pairs and planets on consecutive runs',length(unique(pairs)),length(unique(planets)),'\n')
stopifnot(length(unique(pairs))==549,length(unique(planets))==767)
print(data.frame(broad=all,tight=match(all,o),exp(lower[all,])))
for(q in list(log(left),higher)) {
 print(c(n=nrow(q),spearman=cor(q[,1],q[,2],method="spearman"),
  rank_p=cor.test(q[,1],q[,2],method="spearman",exact=FALSE)$p.value))
}
