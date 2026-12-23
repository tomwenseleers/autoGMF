source("benchmarks/plot_style.R")
fig <- file.path("autoGMF-paper","source","figures")
pc <- read_table("cancer_lines_scores")
spec <- read_table("cancer_lines_spectrum")
perf <- read_table("cancer_lines_summary")
new_figure("cancer-lines",width=6.52,height=5.35)
layout(matrix(c(1,2,3,3),2,byrow=TRUE),widths=c(1.09,1),heights=c(1.12,1))
par(cex=1,mar=c(5.85,3.05,2.1,.55))
tissue <- c("BREAST","CNS","COLON","LEUKEMIA","MELANOMA","NSCLC","OVARIAN","PROSTATE","RENAL")
codes <- match(pc$tissue,tissue)
colours <- c("#A65488","#436743","#CD7411","#006E68","#4B4094","#A23824","#6186BB","#785A39","#243D52")
shapes <- c(21,22,24,21,23,24,21,22,25)
plot(0,0,type="n",xlim=c(-55,67),ylim=c(-28,57),axes=FALSE,xlab="",ylab="")
heading("A","Expression profiles")
axes(seq(-40,60,20),seq(-20,50,10),sprintf("PC1  (%.1f%%)",spec$percent[1]),
     sprintf("PC2  (%.1f%%)",spec$percent[2]),grid="")
abline(h=0,v=0,col=line,lty=2)
points(pc$axis1,pc$axis2,pch=shapes[codes],bg=colours[codes],col="white",cex=1.18,lwd=.55)
legend("bottom",inset=c(0,-.55),ncol=3,legend=c("Breast","CNS","Colon","Leukaemia",
    "Melanoma","NSCLC","Ovary","Prostate","Renal"),pch=shapes,pt.bg=colours,col=colours,
    cex=.83,bty="n",xpd=NA,x.intersp=.55,y.intersp=1.02)
par(mar=c(5.85,3.30,2.1,.70))
plot(0,0,type="n",xlim=c(0,60),ylim=c(0,200),axes=FALSE,xlab="",ylab="")
heading("B","Two rank criteria")
axes(seq(0,60,10),seq(0,200,50),"Component","Singular value")
a <- spec$prediction_cut[1]
b <- spec$support_cut[1]
abline(h=a,col=teal,lwd=1.15)
abline(h=b,col=amber,lwd=1.15,lty=2)
points(spec$component,spec$singular,pch=16,cex=.61,
       col=ifelse(spec$singular>a,teal,ifelse(spec$singular>b,amber,muted)))
legend("bottom",inset=c(0,-.52),legend=c(sprintf("Prediction   k = %d",sum(spec$singular>a)),
        sprintf("Support      k = %d",sum(spec$singular>b))),
        col=c(teal,amber),lty=1:2,lwd=1.3,cex=.91,bty="n",xpd=NA)
par(mar=c(2.9,8.7,2.15,1.15))
methods <- c("Prediction","Attenuated","Support","PC2","PC5","PC10","PC20","PC30","PC40","All")
perf <- perf[match(methods,perf$method),]
lab <- c("Prediction","Attenuated","Support","Fixed 2","Fixed 5","Fixed 10","Fixed 20","Fixed 30","Fixed 40","All directions")
cols <- c(teal,blue,amber,rep(muted,7))
j <- nrow(perf):1
plot(0,0,type="n",xlim=c(12,36),ylim=c(.3,length(j)+.7),axes=FALSE,xlab="",ylab="")
heading("C","Predicting unobserved genes in held-out lines")
abline(v=seq(12,36,4),col=pale,lwd=.8)
abline(h=7.5,col=line)
axis(1,seq(12,36,4),col=line)
title(xlab="Reduction in squared error relative to training gene means (%)")
axis(2,j,lab,tick=FALSE,col.axis=ink,cex.axis=.89)
segments(100*perf$lowest,j,100*perf$highest,j,col=cols,lwd=1.5)
points(100*perf$r2,j,pch=21,bg=cols,col="white",lwd=.55,cex=1.1)
text(100*perf$highest+.38,j,sprintf("%.1f",100*perf$r2),adj=0,cex=.84,col=cols)
finish_figure("autoGMF","cancer-lines")
