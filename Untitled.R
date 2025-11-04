library(readr)
library(SummarizedExperiment)
require(MASS)

#DATA
data1 <- read_delim("ST003836_AN006299.txt", 
                    delim = "\t", escape_double = FALSE, 
                    trim_ws = TRUE, skip = 93, n_max = 133)
data1 <- data1[-1, ]

data2 <- read_delim("ST003836_AN006300.txt", 
                    delim = "\t", escape_double = FALSE, 
                    trim_ws = TRUE, skip = 92, n_max = 118)
data2 <- data2[-1, ]

data <- rbind(data1, data2)
row_names <- data[[1]]   
data <- data[, -1]      
rownames(data) <- row_names
data <- data.frame(lapply(data, as.numeric))

#METADATA_MOSTRES
metadata_mostres <- read_delim("ST003836_AN006299.txt", 
                               delim = "\t", escape_double = FALSE, 
                               col_names = FALSE, trim_ws = TRUE, skip = 32, n_max = 10)

#METADATA_METABOLITS
metadata_metabolits1 <- read_delim("ST003836_AN006299.txt", 
                                   delim = "\t", escape_double = FALSE, 
                                   trim_ws = TRUE, skip = 230)
metadata_metabolits1 <- metadata_metabolits1[1:(nrow(metadata_metabolits1)-2), ]

metadata_metabolits2 <- read_delim("ST003836_AN006300.txt", 
                                   delim = "\t", escape_double = FALSE, 
                                   trim_ws = TRUE, skip = 214)
metadata_metabolits2 <- metadata_metabolits2[1:(nrow(metadata_metabolits2)-2), ]

metadata_metabolits <- rbind(metadata_metabolits1, metadata_metabolits2)

metadata_metabolits <- as.data.frame(metadata_metabolits)
rownames(metadata_metabolits) <- metadata_metabolits[, 1]

#Info dades
colnames(data)
dim(data)
colnames(metadata_mostres)
dim(metadata_mostres)
colnames(metadata_metabolits)
dim(metadata_metabolits)

#SE
SE <- SummarizedExperiment(
  assays = list(counts = as.matrix(data)), 
  colData = metadata_mostres,
  rowData = metadata_metabolits
)
SE

#Info SE
assays(SE)$counts
colData(SE)
rownames(SE)
colnames(SE)

#Eliminar valors=0
nozeros <- rowSums(assay(SE, "counts") != 0) > 0
SE_nozeros <- SE[nozeros, ]
SE_nozeros

x <- assay(SE_nozeros, "counts")

#Summary
summary(x)

#Histograms
opt <- par(mfrow=c(2,5))
for (i in 1:ncol(x))
  hist(log10(x[,i]), main = colnames(x)[i])
par(opt)

#Boxplot
groupColors <- c(rep("red", 5), rep("blue", 5))
boxplot(log10(x), col=groupColors, main="Expression values for\n 8 samples, two groups",
        xlab="Slides",
        ylab="Expression", las=2, cex.axis=0.7, cex.main=0.7)

#PCA
pcX<-prcomp(t(log10(x+1)), scale=TRUE, center=TRUE)
loads<- round(pcX$sdev^2/sum(pcX$sdev^2)*100,1)

xlab <- paste0("PC1 (", loads[1], "%)")
ylab <- paste0("PC2 (", loads[2], "%)")
plot(pcX$x[,1:2],xlab=xlab,ylab=ylab, col=groupColors, 
     main ="Principal components (PCA)")

text(pcX$x[,1],pcX$x[,2],labels=colnames(x), pos=2, cex=.8)

#Cluster
clust.euclid.average <- hclust(dist(t(log10(x+1))), method = "average")
plot(clust.euclid.average, hang=-1)

#Heatmap
manDist <- dist(t(log10(x+1)))
heatmap (as.matrix(manDist), col=heat.colors(16))

#Sammon
sam1<-sammon (manDist, trace=FALSE)
plot(sam1$points)
text(sam1$points, colnames(x), pos=2)
