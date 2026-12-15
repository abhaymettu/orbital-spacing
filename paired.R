# Independent base R check from the two publications and the proposed crosswalk.
# The extended replay estimates the same contrasts on the original plot readings.
read <- function(name) read.csv(file.path("build",paste0(name,".csv")),stringsAsFactors=FALSE)
left <- read("left")
right <- read("right")
xy <- read("direct8")
id <- read("join")
id <- id[!is.na(id$left), ]
stopifnot(nrow(id)==129, !anyDuplicated(id$left), !anyDuplicated(id$right),
          all(xy$mark==right$mark), all(right$koi[id$right]==left$planets[id$left]))
a <- data.frame(star=as.character(left$kic),x=log(left$x_table),y=log(left$y_table))
b <- data.frame(star=ifelse(is.na(right$kic),right$host,as.character(right$kic)),
                x=log(xy$x),y=log(xy$y))
shared <- intersect(a$star,b$star)
stopifnot(length(shared)==90, length(union(a$star,b$star))==231)

# A plotted p label is a limit. Reconstruct the usual independence calculation
# for comparison only. Resampling below instead uses stars as the sampling unit.
nominal <- function(d) {
    p <- cor.test(d$x,d$y)
    s <- cor.test(d$x,d$y,method="spearman",exact=FALSE)
    c(n=nrow(d),log_r=unname(p$estimate),nominal_p=p$p.value,
      raw_r=cor(exp(d$x),exp(d$y)),rho=unname(s$estimate),approx_p=s$p.value)
}
stats <- rbind(earlier=nominal(a), later=nominal(b), adjacent=nominal(a[left$bridge==0,]))
print(stats)
pval <- function(r,n) pbeta(1-r*r,(n-2)/2,0.5)
stopifnot(pval(.305,331) > 17.9*pval(.455,165), stats[2,"approx_p"]>stats[1,"approx_p"])
write.csv(stats, "build/nominal.csv")

# Summing these six columns after resampling a star is equivalent to copying
# every one of its rows, with exactly the same count on both sides.
contributions <- function(d, stars) {
    sums <- rowsum(with(d,cbind(n=1,x,y,x*x,y*y,x*y)),d$star)
    out <- matrix(0,length(stars),6)
    out[match(rownames(sums),stars),] <- sums
    out
}
pearson <- function(m) {
    (m[,1]*m[,6]-m[,2]*m[,3]) /
        sqrt((m[,1]*m[,4]-m[,2]^2)*(m[,1]*m[,5]-m[,3]^2))
}
contrast <- function(label,old,new) {
    stars <- union(old$star,new$star)
    n <- length(stars)
    H <- cbind(contributions(old,stars),contributions(new,stars))
    est <- cor(new$x,new$y)-cor(old$x,old$y)
    values <- replicate(50, {
        weights <- rmultinom(1000,n,rep(1,n))
        M <- crossprod(weights,H)
        pearson(M[,7:12])-pearson(M[,1:6])
    })
    limits <- quantile(values,c(.025,.975),names=FALSE)
    data.frame(view=label,hosts=n,n_left=nrow(old),n_right=nrow(new),
               diff=est,low=limits[1],high=limits[2])
}
set.seed(20261215)
res <- rbind(contrast("drawn",a,b),contrast("literal",a[left$bridge==0,],b),
             contrast("same_hosts",a[a$star %in% shared,],b[b$star %in% shared,]),
             contrast("same_planets",a[id$left,],b[id$right,]))
gold <- read.csv("evidence/contrasts.csv")
stopifnot(all(res$view==gold$view), all(res$hosts==gold$hosts),
          max(abs(res$diff-gold$diff))<3e-6, max(abs(res$low-gold$low))<.006,
          max(abs(res$high-gold$high))<.006, res$high[1]<0, res$high[3]>0)
print(res)
write.csv(res,"build/contrasts.csv",row.names=FALSE)
