# Redraw publication and website figures from the archived result tables.
file <- function(n)file.path("benchmarks","results",paste0(n,".csv"))
read <- function(n)read.csv(file(n))
figs <- "bestrankGMF/man/figures"
dir.create(figs,recursive=TRUE,showWarnings=FALSE)
ink <- "#132D44"
muted <- "#41596C"
grey <- "#DBE4E9"
pal <- c(prediction="#007876",support="#C05A1E",simulated="#5244A3",chen_li="#576B7D",
         edge="#BA3B65",shrink="#5244A3")
open <- function(n,w=10,h=4.7){
  ragg::agg_png(file.path(figs,paste0(n,".png")),width=w,height=h,units="in",res=190,background="white")
  par(mfrow=c(1,2),mai=c(.65,.62,.42,.18),omi=c(.34,.08,.08,.08),las=1,
      fg=ink,col.axis=muted,col.lab=ink,col.main=ink,cex=1,cex.axis=.83,cex.lab=.95,
      mgp=c(2,.52,0),tcl=-.21,family="sans",xaxs="i",yaxs="i")
}
key <- function(x,labels){
  par(fig=c(0,1,0,1),mar=rep(0,4),oma=rep(0,4),new=TRUE)
  plot.new()
  legend("bottom",legend=labels,col=pal[x],text.col=ink,pch=16,lwd=2.4,horiz=TRUE,cex=.81,bty="n",x.intersp=.85,
         lty=ifelse(x=="edge",3,ifelse(x=="chen_li" & length(x)>3,2,1)))
  dev.off()
}
sp <- read("spikes")
methods <- c("prediction","support","simulated","chen_li","edge")
open("signal")
for(q in c("exact","loss")){
  exact <- q=="exact"
  ylim <- if(exact)c(-.03,1.05) else c(-.1,5.4)
  lab <- if(exact)"A    Fraction at the true rank" else "B    Squared Frobenius loss / (n + p)"
  plot(1,type="n",xlim=c(-.15,8.2),ylim=ylim,xlab="Relative signal strength",ylab="",axes=FALSE)
  title(lab,adj=0,cex.main=1.03,line=.6)
  yt <- if(exact)seq(0,1,.25) else 0:5
  abline(h=yt,col=grey)
  abline(v=1,col="#A3B5BF",lty=3)
  axis(1,at=c(0,1,2.4,4,6,8),col=grey)
  axis(2,at=yt,labels=if(exact)paste0(yt*100,"%") else yt,col=NA,col.ticks=NA)
  for(m in rev(methods)){
    g <- subset(sp,method==m)
    ys <- split(g[[q]],g$level)
    x <- as.numeric(names(ys))
    mid <- sapply(ys,mean)
    err <- 1.96*sapply(ys,sd)/sqrt(lengths(ys))
    if(exact){
      n <- lengths(ys)
      ctr <- (mid+1.96^2/(2*n))/(1+1.96^2/n)
      err <- 1.96*sqrt(mid*(1-mid)/n+1.96^2/(4*n^2))/(1+1.96^2/n)
    }else ctr <- mid
    lines(x[-1],mid[-1],col=pal[m],lwd=if(m%in%c("prediction","simulated"))2.3 else 1.6,
          lty=if(m=="edge")3 else if(m=="chen_li")2 else 1)
    segments(x,ctr-err,x,ctr+err,col=pal[m],lwd=1.3)
    points(x,mid,pch=16,cex=.72,col=pal[m])
  }
}
key(methods,c("Prediction / GD","Support","Simulated null","Chen-Li","Noise edge"))
cf <- subset(read("confirmation"),amplitude>0)
paired <- merge(subset(cf,ic=="prediction"),subset(cf,ic=="shrink"),by=c("seed","panel","amplitude"))
paired$delta <- paired$risk.x-paired$risk.y
panelnames <- c(scRNA="Cell counts",GWAS="Genotypes",GWAS_LD="Linked markers")
open("prediction",10,4.75)
for(a in c(.55,1)){
  plot(1,xlim=c(.5,3.5),ylim=c(-.002,.028),axes=FALSE,xlab="",ylab="",type="n")
  title(if(a==1)"B    Stronger signal" else "A    Weaker signal",adj=0,cex.main=1.05,line=.65)
  axis(2,seq(0,.02,.005),las=1,col=NA)
  abline(h=seq(0,.02,.005),col=grey)
  abline(h=0,col=muted,lty=2)
  axis(1,1:3,panelnames,col=NA,cex.axis=.85)
  for(j in 1:3){
    u <- subset(paired,panel==names(panelnames)[j]&amplitude==a)$delta
    points(j+seq(-.18,.18,length.out=length(u)),sort(u),pch=16,cex=.88,col="#007876A8")
    ci <- qt(.975,length(u)-1)*sd(u)/sqrt(length(u))
    segments(j,mean(u)-ci,j,mean(u)+ci,col=ink,lwd=2.2)
    segments(j-.19,mean(u),j+.19,mean(u),col=ink,lwd=2.4)
    text(j,.025,sprintf("%+.4f",mean(u)),font=2,col=ink,cex=.85)
  }
}
mtext("Reduction in twice marginal KL per entry after shrinkage",outer=TRUE,side=1,line=-.3,cex=1,col=ink)
dev.off()
write.csv(paired[c("panel","amplitude","seed","delta")],file("paired_risk"),row.names=FALSE)
ch <- subset(read("chromatography"),set!="sim")
g <- aggregate(cbind(truth,k,matched,FP,FN)~set+algorithm,ch,sum)
g$precision <- g$matched/g$k;g$recall <- g$matched/g$truth
g$F1 <- 2*g$matched/(g$k+g$truth)
write.csv(g,file("chromatography_summary"),row.names=FALSE)
open("chromatography",10.3,4.9)
for(mode in c("global","local")){
  plot(1,type="n",xlim=c(.45,3.55),ylim=c(0,1.13),xlab="",ylab="",axes=FALSE)
  title(if(mode=="global")"A    Pooled F1 with global pricing" else "B    Pooled F1 with local pricing",adj=0,line=.4,cex.main=1.03)
  abline(h=c(.25,.5,.75,1),col=grey)
  axis(2,at=seq(0,1,.25),labels=seq(0,1,.25),col=NA)
  for(i in 1:3)for(j in 1:3){
    m <- c("prediction","support","chen_li")[j]
    f <- subset(g,algorithm==paste0(m,"_",mode)&set==c("toy","pool","sample")[i])$F1
    x <- i+.26*(j-2)
    rect(x-.11,0,x+.11,f,border=NA,col=pal[m])
    text(x,f+.045,sprintf("%.3f",f),cex=.67,col=ink)
  }
  axis(1,1:3,c("Synthetic","Library pool","Archive"),col=grey)
}
key(c("prediction","support","chen_li"),c("Prediction","Support","Chen-Li"))

