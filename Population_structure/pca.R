## PCA of CanD537 samples
## Kaichi Huang 2026 Jul

library(tidyverse)
library(SNPRelate)
library(RColorBrewer)

vcf.file <- "CanD537.vcf.gz"
gds.file <- "pca.gds"
snpgdsVCF2GDS(vcf.file, gds.file, method="biallelic.only")
genofile <- snpgdsOpen(gds.file)
set.seed(1000)
pca <- snpgdsPCA(genofile, autosome.only=F, num.thread=2, eigen.cnt=10)
snpgdsClose(genofile)
tab <- data.frame(pca$sample.id, pca$eigenvect, stringsAsFactors=FALSE)
colnames(tab) <- c("Sample",paste0("PC",1:10))
write_tsv(tab, "pca.txt")
pc.percent <- pca$varprop[!is.na(pca$varprop)]*100
pc.percent <- as.data.frame(pc.percent)
rownames(pc.percent) <- paste0("PC",1:10)
write_tsv(pc.percent, "pca_perc.txt")

my.dataset <- read_tsv("CanD_metadata.txt", col_names=T) %>% select(Sample=CanD_number, Group=Chemotype) # Sample information
my.dataset <- my.dataset %>% filter(!is.na(Group))
my.dataset$Group <- factor(my.dataset$Group, levels=c("CBD", "THC", "Balanced", "Specialty"))

tab <- read_tsv("pca.txt", col_names=T) %>% inner_join(., my.dataset)
pc.percent <- read_tsv("pca_perc.txt", col_names=T)

myPalette = colorRampPalette(brewer.pal(name="Accent", n=8))(length(unique(my.dataset$Group)))
pdf("PCA.pdf", width=9, height=8)
ggplot(tab) + theme_bw() +
	geom_point(aes(x=PC1, y=PC2, col=Group), size=2, alpha=0.5) +
	scale_color_manual(values = myPalette) +
	xlab(paste0("PC1"," (",round(pc.percent[1,],2)," %)")) +
	ylab(paste0("PC2"," (",round(pc.percent[2,],2)," %)")) +
	ggtitle("PC1~PC2")
dev.off()
