# Run from the repository root after python3 reproduce.py --compare.
# Outputs go to build/figures. The committed images are left alone.
stopifnot(file.exists("build/runs.csv"), file.exists("build/direct8.csv"))
runs <- read.csv("build/runs.csv")
shuffled <- read.csv("build/shuffled.csv")$r
r <- cor(runs$x_log, runs$y_log)
stopifnot(length(shuffled) == 50000, abs(r - 0.29510179878) < 1e-10)
dir.create("build/figures", showWarnings = FALSE)
ink <- "#122A3A"
blue <- "#006193"
note <- "#465F70"
mark <- "#A84500"
grid <- "#D2DDE2"
path <- "build/figures/shuffle"
pdf(paste0(path, ".pdf"), width = 8, height = 4.78, useDingbats = FALSE,
    family = "Helvetica", pointsize = 11, bg = "white", title = "Orbital spacing")
par(mar = rep(0,4), xaxs = "i", yaxs = "i", las = 1)
plot.new()
plot.window(c(0,8), c(0,4.78))
label <- function(x,y,s,col=ink,size=11,bold=FALSE,align=0) {
    text(x,y,s,adj=c(align,.5),cex=size/11,col=col,font=if (bold) 2 else 1)
}
label(.32, 4.41, "A similar correlation after shuffling the gaps", size=19,bold=TRUE)
label(.33, 4.03, "50,000 shuffles within 218 runs of observed period ratios",note,12)
h <- hist(shuffled, breaks=seq(.1,.5,.004), plot=FALSE)
xx <- function(x) .79 + (x - .19) / .22 * 6.81
yy <- function(y) .83 + y / 4000 * 2.1
stopifnot(max(h$counts) < 4000)
for (v in c(0,2000,4000)) {
    segments(xx(.19),yy(v),xx(.41),yy(v),col=grid)
    label(.66,yy(v),format(v,big.mark=","),note,9.5,align=1)
}
label(.32,3.25,"Shuffles",note,10)
# All simulation draws must fit on the axes.
bins <- seq(.19,.41,.004)
counts <- hist(shuffled,breaks=bins,plot=FALSE)$counts
stopifnot(sum(counts)==50000)
rect(xx(head(bins,-1))+.005, yy(0), xx(tail(bins,-1))-.005,
     yy(counts), col="#A7CFE1", border=NA)
segments(xx(.19),yy(0),xx(.41),yy(0),col=note,lwd=1)
for (tick in seq(.20,.40,.04)) {
    label(xx(tick),.62,sprintf("%.2f",tick),note,10,align=.5)
}
label(4.19,.24,"Pearson correlation of adjacent log period ratios",ink,11,TRUE,.5)
segments(xx(r),yy(0),xx(r),3.37,col=mark,lwd=2.4)
segments(xx(r)-.17,3.37,xx(r),3.37,col=mark,lwd=2.4)
label(xx(r)-.25,3.37,sprintf("Observed  %.4f",r),mark,12,TRUE,1)
u <- mean(shuffled)
segments(xx(u),yy(0),xx(u),3.37,col=blue,lwd=2,lty=2)
segments(xx(u),3.37,xx(u)+.17,3.37,col=blue,lwd=2,lty=2)
label(xx(u)+.25,3.37,sprintf("Mean  %.4f",u),blue,12,TRUE)
dev.off()
if (nzchar(Sys.which("pdftoppm"))) {
    stopifnot(system2("pdftoppm",c("-r","200","-singlefile","-png",paste0(path,".pdf"),path))==0)
}

# Reuse the panel plotter for the two historical selections. The paired difference
# is recalculated here. The size analysis needs the extended inputs.
source("paired.R")
source("analysis/plot.R", local = list2env(list(compact_only=TRUE),parent=globalenv()))
