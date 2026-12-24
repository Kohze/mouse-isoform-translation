# U2c. A minimal independent reconstruction using the archived counts.
# Inputs under ref/mouse2, retrieved from GEO GSE303288 and the article repository.
suppressPackageStartupMessages(library(DESeq2))
d <- "ref/mouse2"
out <- "out/U2"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
C <- read.csv(gzfile(file.path(d,"Polysom_Profiling_counts.csv.gz")),check.names=FALSE)
D <- read.csv(gzfile(file.path(d,"Polysom_Profiling_data.csv.gz")),check.names=FALSE)
T0 <- read.csv(file.path(d,"TIFs_PP2.csv"),check.names=FALSE,na.strings=c("NA",""))
id <- paste0(C$seqnames,":",C$start,"-",C$end,":",C$strand)
stopifnot(!anyDuplicated(id),identical(D[[1]],T0[[1]]))
z <- match(D[[1]],id)
stopifnot(!anyNA(z),setequal(z,which(C$totalCov>10)),length(z)==7123)
X <- as.matrix(C[z,c("Free1","Light1","Heavy1","Free2","Light2","Heavy2")])
rownames(X) <- id[z]
F0 <- data.frame(row.names=colnames(X),fraction=factor(rep(c("free","light","heavy"),2)))
dset <- DESeqDataSetFromMatrix(X,F0,~fraction)
dset <- estimateSizeFactors(dset)
V <- assay(rlog(dset,blind=FALSE))
stopifnot(identical(rownames(V),T0[[1]]))
R <- 0.5*(V[,1:3]+V[,4:6])
F <- R[,1]
L <- R[,2]
H <- R[,3]
cLen <- T0$Tx_length
total <- cLen+T0$UTR5_len+T0$UTR3_len
P <- cLen*total
predictions <- cbind(archive=(H/F)/total,TE=(H/F)/P,TE2=((H+L)/F)/P,TE3=(H/(F+L+H))/P)
observations <- cbind(archive=D$TE, TE=T0$TE,TE2=T0$TE2, TE3=T0$TE3)
stopifnot(all(is.finite(observations)==is.finite(predictions)))
errors <- abs(predictions-observations)
summary0 <- data.frame(column=colnames(predictions),valid=colSums(is.finite(observations)),maxAbs=apply(errors,2,max,na.rm=TRUE),
   medianAbs=apply(errors,2,median,na.rm=TRUE),maxRel=apply(errors/abs(observations),2,max,na.rm=TRUE))
print(summary0)
stopifnot(max(summary0$maxRel)<1e-8, max(summary0$maxAbs)<1e-9)
w <- !is.na(T0$seq5UTR)&!is.na(T0$seq3UTR)
Q <- function(y) as.integer(cut(y,breaks=quantile(y,c(0,.25,.75,1)),include.lowest=TRUE))
stopifnot(sum(w)==6262,identical(Q(T0$TE3[w]),Q(predictions[w,"TE3"])))
options(digits=16)
write.csv(summary0,file.path(out,"reconstruction.csv"),row.names=FALSE)
write.csv(data.frame(library=colnames(X),factor=sizeFactors(dset)),file.path(out,"size_factors.csv"),row.names=FALSE)
write.csv(data.frame(ident=rownames(X),F=F,L=L,H=H,predictions),file.path(out,"recreated.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,"reconstruction_session.txt"))
