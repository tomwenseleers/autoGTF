# Recreate the crossed-table and split-validation figures from the
# public diagnostics and archived numerical results. Use the repository root.
suppressPackageStartupMessages(library(autoGTF))
source("benchmarks/plot_style.R")
fig <- "autoGTF-paper/source/figures"

# A crossed table with two states per mode shown under three unfoldings.
Y <- array(10*diag(4),rep(2L,4L))
new_figure("crossed", height=4.65)
layout(rbind(c(1,1,2,2,3,3), c(4,4,4,5,5,5)),heights=c(.95,1.05))
par(bg='white',cex=1, mar=c(1.25,1.6,3.05,.75))
pair_panel <- function(A, letter, title) {
    z <- matrix(aperm(Y,c(A,setdiff(1:4,A))),nrow=4)
    plot.new()
    plot.window(xlim=c(.5,4.5),ylim=c(.5,4.5),asp=1)
    for (i in 1:4) for (j in 1:4) {
        v <- z[i,j]
        rect(j-.49,5-i-.49,j+.49,5-i+.49,
             col=if(v>0)teal else pale,border="white")
        if(v>0) text(j,5-i,v,col="white",font=2,cex=1.03)
    }
    combos <- c("11","21","12","22")
    axis(1,1:4,combos,tick=FALSE,line=-.12)
    axis(2,4:1,combos,tick=FALSE,line=-.09)
    mtext(paste0(letter,"   ",title),side=3,line=1.38,font=2,cex=1.03,col=ink)
    mtext(paste("Matrix rank",qr(z)$rank),side=3,line=.10,cex=.91,col=muted)
}
pair_panel(1:2, "A","ij  |  kl")
pair_panel(c(1,3),"B","ik  |  jl")
pair_panel(c(1,4),"C","il  |  jk")
par(cex=1,mar=c(3.0,4.2,2.65,1.1))
x <- 0:4
single <- cp_error_bound(Y,x,cuts=as.list(1:4))$rss_lower
all <- cp_error_bound(Y,x)$rss_lower
run <- read_table("crossed_caps")
stopifnot(max(abs(run$rss-all[run$k+1L]))<1e-8)
plot(x,all,type="n",axes=FALSE,xlab="",ylab="",ylim=c(-12,412),xlim=c(-.06,4.06))
axes(x,0:4*100,"CP component count","Residual sum of squares")
heading("D","Best possible squared error")
lines(x,single,col=blue,lty=2,lwd=1.8,type="b",pch=1)
lines(x,all,col=teal,lwd=2)
points(run$k,run$rss,col=teal,bg="white",pch=21,lwd=1.35)
text(2.1,338,"All cuts",col=teal,pos=4,cex=.96)
text(.38,49,"Single modes",col=blue,cex=.89,pos=4)
d <- read_table("crossed_rotations")
y <- log10(pmax(1e-13,abs(d$gap)))
z <- log10(pmax(1e-13,abs(d$tight_gap)))
par(mgp=c(2.40,.28,0),mar=c(3.50,4.4,2.65,.90))
x <- seq_len(nrow(d))
plot(x,y,type="n",axes=FALSE,xlab="",ylab="",ylim=c(-13.45,-.5),xlim=c(0,19))
rect(6.5,-13.45,12.5,-.5,border=NA,col="#EDF2F5")
axes(c(3.5,9.5,15.5),c(-12,-9,-6,-3),"Mode size","Absolute objective gap",
     xl=c(2,3,4),yl=expression(10^{-12},10^{-9},10^{-6},10^{-3}))
heading("E","Numerical optimisation")
abline(h=-6,col=muted,lty=3)
segments(x,y,x,z,col=line,lwd=1.3)
points(x,y,pch=16,col=amber,cex=.88)
points(x,z,pch=2,col=blue,cex=.9)
legend(.01,-.4,bty="n",col=c(amber,blue),pch=c(16,2),cex=.81,
       legend=c("Default","Tighter"),text.col=ink,inset=c(-.035,-.065))
finish_figure("autoGTF","crossed")

# Power on a second noisy array, varying the training precision.
d <- read_table("split_validation")
new_figure("independent-arrays", height=2.52)
layout(matrix(1:2,nrow=1))
par(bg="white",cex=1,mar=c(3.2,3.7,2.5,1.05))
for (a in c(1L,16L)) {
    t <- d[d$averages==a,]
    plot(0,0,type="n",axes=FALSE,xlab="",ylab="",xlim=c(-.2,12.25),ylim=c(-2,102))
    axes(t$strength,seq(0,100,25),"Signal norm","Fraction of runs (%)")
    heading(if(a==1)"A" else "B",
            if(a==1)"One training array" else "Mean of 16 training arrays")
    for(j in 1:3) {
        val <- t[[c("fitted","known","free")[j]]]
        lines(t$strength,100*val/t$nrep,col=c(muted,teal,amber)[j],lwd=1.55,
              lty=c(3,1,2)[j],type="b",pch=c(1,16,2)[j],cex=.93)
    }
    if (a==1) legend("topleft",bty="n",col=c(muted,teal,amber),pch=c(1,16,2),
        lty=c(3,1,2),lwd=1.5,text.col=ink,cex=.87,inset=c(0,.01),
        legend=c("Fitted","Known variance","Free variance"))
}
finish_figure("autoGTF","independent-arrays")
