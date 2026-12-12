source("benchmarks/swimmer_pixels.R")
source("benchmarks/tissues.R")
source("benchmarks/pbmc.R")
# Small multiples used in the README and on the package website.
# Renders fitted values and supports directly from the model objects.
library(grid)
navy <- "#102E43"
teal <- "#007A79"
slate <- "#49667A"
pale <- "#EFF5F7"
cols <- c("#008477", "#6548B4", "#CC4D20", "#166BBC")

start_plot <- function(file, h) {
  ragg::agg_png(file, width = 2000, height = 2*h, units = "px", res = 144,
                background = "white")
  grid.newpage()
  pushViewport(viewport(xscale = c(0,1000), yscale = c(h,0)))
}
box_at <- function(x,y,w,h,fill) {
  grid.rect(x+w/2, y+h/2, w, h, default.units = "native",
            gp = gpar(col = NA, fill = fill))
}
label_at <- function(x,y,label,size,col=navy,bold=FALSE,just="left") {
  grid.text(label, x, y, default.units = "native", just = c(just, "centre"),
            gp = gpar(col = col, fontsize = size, fontfamily = "sans",
                      fontface = if (bold) "bold" else "plain"))
}
tile_at <- function(x,y,s,mat) {
  grid.raster(as.raster(mat[nrow(mat):1,,drop=FALSE]), x+s/2, y+s/2, s, s, just = "centre",
              default.units = "native", interpolate = FALSE)
}

draw_swimmer <- function(obj, file) {
  start_plot(file, 465)
  on.exit(dev.off())
  box_at(0,0,1000,465,"#F4F8FA")
  box_at(0,0,1000,5,teal)
  label_at(25,36,"Sparse logistic NMF",20,teal,TRUE)
  label_at(25,71,"256 noisy Swimmer images",25,navy,TRUE)
  label_at(25,107,"Observed, 1% flip probability",17,slate,TRUE)
  label_at(25,284,"Recovered images",17,slate,TRUE)
  ix <- c(11,143,251)
  for(i in 1:3) {
    x <- 25+(i-1)*150
    z <- matrix(ifelse(obj$observed[ix[i],]==1,navy,"white"),32,32)
    tile_at(x,126,139,z)
    prob <- matrix(obj$probabilities[ix[i],] >= 0.5,32,32)
    lut <- colorRampPalette(c("white",navy))(256)
    tile_at(x,303,139,matrix(lut[1+round(255*prob)],32,32))
  }
  box_at(491,25,1.3,418,"#CAD9E0")
  label_at(518,36,"16 components selected",20,teal,TRUE)
  label_at(518,71,"Four positions per limb",25,navy,TRUE)
  # Sort extracted masks by location, using only the fitted pixel positions.
  loc <- t(apply(obj$masks,2,function(z) colMeans(arrayInd(which(z),c(32,32)))))
  group <- 1 + (loc[,2] > 16) + 2*(loc[,1]>16)
  stopifnot(all(tabulate(group)==4))
  groups <- c("L arm","R arm","L leg","R leg")
  for (h in 1:4) {
    j <- which(group==h)
    j <- j[order(loc[j,1],abs(loc[j,2]-16))]
    yy <- 96+(h-1)*88
    label_at(518, yy+41, groups[h],16,cols[h],TRUE)
    for (q in 1:4) {
      z <- rep("white",1024)
      z[obj$torso] <- "#ADC1CC"
      z[obj$masks[,j[q]]] <- cols[h]
      tile_at(596+(q-1)*96,yy,82,matrix(z,32,32)[4:29,4:29])
    }
  }
}

draw_tissues <- function(obj, file) {
  stopifnot(obj$summary$k == 4L, obj$summary$total == 400L)
  start_plot(file, 328)
  on.exit(dev.off())
  box_at(0,0,1000,328,"#F4F8FA")
  box_at(0,0,1000,5,teal)
  label_at(25,35,"Single-cell RNA-seq, Poisson NMF",20,teal,TRUE)
  label_at(25,70,"400 simulated single cells",25,navy,TRUE)
  label_at(974,70,"4 components selected",22,teal,TRUE,"right")
  # Match after fitting. Group cells by their tissue and order by contribution.
  r <- obj$scores[,obj$to]
  r <- r / pmax(rowSums(r), .Machine$double.eps)
  for(h in 1:4) {
    y <- 132+(h-1)*38
    label_at(25,y+15,paste("Component",h),17,cols[h],TRUE)
    pal <- colorRampPalette(c("#FFFFFF",cols[h]))(256)
    for (j in 1:4) {
      ii <- which(as.integer(obj$tissue)==j)
      ii <- ii[order(-r[ii,j])]
      x <- 163+(j-1)*205
      if(h==1)label_at(x+99,106,levels(obj$tissue)[j],18,navy,TRUE,"centre")
      strip <- matrix(pal[1 + round(r[ii,h]*255)], nrow = 1)
      grid.raster(as.raster(strip), x+99, y+15, 198, 31, default.units = "native",
                  interpolate = FALSE)
    }
  }
  label_at(25,303,"Each column is one cell. Darker colours indicate a larger share of its fitted counts.",17,slate)
}

# Display the fraction of cells for which each term contributes the most
# fitted counts. Row and column order do not affect fitting or scoring.
draw_pbmc <- function(obj, file) {
  freq <- prop.table(obj$score$counts, 1)
  k <- ncol(freq)
  # Arrange the four non-T populations first. Show empty columns as well.
  first <- c(1L, 2L, 3L, 5L, 4L, 6:10)
  freq <- freq[first,,drop=FALSE]
  ord <- order(apply(freq,2,function(z) if(sum(z)==0) Inf else which.max(z)),
               -apply(freq,2,max))
  freq <- freq[,ord,drop=FALSE]
  pal <- colorRampPalette(c("#FFFFFF","#ABE0D9","#42B3A4","#006B67","#074B54"))(101)
  start_plot(file, 465)
  on.exit(dev.off())
  box_at(0,0,1000,465,"#F4F8FA")
  box_at(0,0,1000,5,teal)
  label_at(25,34,"Negative-binomial NMF, 500 genes",19,teal,TRUE)
  label_at(25,69,"10 purified blood cell populations",25,navy,TRUE)
  label_at(974,69,paste(k,"components selected"),22,teal,TRUE,"right")
  w <- 792/k
  label_at(25,104,"Population",15,slate,TRUE)
  for(j in seq_len(k)){
    x <- 183+(j-1)*w
    label_at(x+w/2,104,paste0("C",j),15,slate,TRUE,"centre")
    for(i in 1:10){
      y <- 119 + (i-1)*29
      if (j==1) label_at(25,y+13,rownames(freq)[i],16,navy)
      v <- round(100*freq[i,j])
      box_at(x+1.5,y,w-3,26,pal[v+1])
      if (v>0) label_at(x+w/2,y+13,as.character(as.integer(obj$score$counts[first[i],ord[j]])),
                        15, if(v>=60)"white" else navy, v>=40, "centre")
    }
  }
  label_at(25,435,"Each row contains 40 cells, grouped by the component contributing the most fitted counts.",15,slate)
}

# Same 400 non-pilot cells on the left and right in each of five draws.
# Rows give the cell of origin, columns the origins of its nearest neighbours.
draw_neighbours <- function(file = "bestrankGMF/man/figures/metagenes.png") {
  counts <- read.csv("benchmarks/results/pbmc_pairs.csv")
  perf <- read.csv("benchmarks/results/pbmc_scale.csv")
  n <- max(perf$cells)
  k <- perf$k[perf$model=="NB" & perf$cells==n]
  stopifnot(length(k)==1)
  labels <- c("B cells","Monocytes","NK cells","CD34+","CD4 T cells","Naive CD4",
              "Memory T","Regulatory T","CD8 T cells","Naive CD8")
  pal <- colorRampPalette(c("#FFFFFF","#D4EEEA","#5EC4B4","#047773","#074451"))(101)
  start_plot(file, 512)
  on.exit(dev.off())
  box_at(0,0,1000,512,"#F4F8FA")
  box_at(0,0,1000,5,teal)
  label_at(25,34,"Single-cell RNA sequencing",19,teal,TRUE)
  label_at(25,70,paste(format(n,big.mark=","),"cells from 10 blood populations"),25,navy,TRUE)
  label_at(975,69,paste(k,"components selected"),22,teal,TRUE,"right")
  heads <- c("All 32,738 genes", paste("NMF scores from 64 metagenes"))
  for (j in 1:2) {
    d <- subset(counts,panel==c("all","KL64_NB")[j])
    tab <- xtabs(neighbours~from+to,d)[labels,labels]
    freq <- prop.table(tab,1)
    x0 <- c(182,596)[j]
    label_at(x0+190,112,heads[j],18,navy,TRUE,"centre")
    for (i in seq_along(labels)) {
      y <- 132+(i-1)*30
      if (j==1) label_at(25,y+13,labels[i],16,navy)
      for (h in seq_along(labels)) {
        x <- x0+(h-1)*38
        v <- round(100*freq[i,h])
        box_at(x+1,y,36,28,pal[v+1])
        if (v>=4 || i==h) label_at(x+19,y+13,as.character(v),15,
                   if (v>=59) "white" else navy, i==h,"centre")
      }
    }
    label_at(x0+190,452,paste0(round(100*mean(diag(freq)),1),
              "% from the same population"),18,teal,TRUE,"centre")
  }
  label_at(25,490,"Origin of the ten nearest neighbours (%). Rows and columns follow the same population order.",16,slate)
}

# Generate each panel from the corresponding fit.
gallery <- function(a = read_tissues(), blood = read_pbmc()) {
  directory <- "bestrankGMF/man/figures"
  sw <- swimmer_example()
  stopifnot(sw$summary$k == 16, sw$summary$masks == 16, sw$summary$errors == 0)
  draw_swimmer(sw, file.path(directory, "swimmer.png"))
  d <- tissue_counts(a, 612)
  cell <- tissue_fit(d$control, d$tissue, d$ref)
  stopifnot(cell$summary$k == 4L, cell$profile_rank == 4L)
  draw_tissues(cell, file.path(directory, "tissues.png"))
  immune <- pbmc_fit(blood)
  draw_pbmc(immune, file.path(directory, "pbmc.png"))
  draw_neighbours()
  invisible(list(swimmer = sw$summary, cells = cell$summary, pbmc = immune$result))
}
