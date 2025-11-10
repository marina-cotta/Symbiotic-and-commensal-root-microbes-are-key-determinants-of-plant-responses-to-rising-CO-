#
# originally by Ruben Garrido-Oter
# garridoo@mpipz.mpg.de


# load plotting functions

source("plotting_functions.R")
source("plotting_parameters.R")
source("cpcoa.func.R")

# load plotting functions

library("ggplot2")
library("scales")
library("grid")
library("vegan")
library("reshape2")
library("tidyverse")
library("dplyr")

# files

design.file <- paste(data.dir, "design.txt", sep="")
asv_table.file <- paste(data.dir, "merged_asv_table.txt", sep="")
taxonomy.file <- paste(data.dir, "taxonomy.txt", sep="")

# load data

design <- read.table(design.file, header=T, sep="\t")
asv_table <- read.table(asv_table.file, sep="\t", header=T, check.names=F)
taxonomy <- read.table(taxonomy.file, sep="\t", header=T)

# make row names for asv table

rownames(asv_table) <- asv_table[,1]
asv_table <- asv_table[,-1]

# re-order data matrices

idx <- design$SampleID %in% colnames(asv_table)
design <- design[idx, ]
design$CO2 <- as.character(design$CO2)

idx <- match(design$SampleID, colnames(asv_table))
asv_table <- asv_table[, idx]

# in-silico removal of LjNodule218

idx <- rownames(asv_table)!="LjNodule218"
asv_table <- asv_table[idx, ]

# normalize otu tables

design$depth <- colSums(asv_table)
asv_table_norm <- apply(asv_table, 2, function(x) x/sum(x))

# re-order taxonomy table

idx <- match(rownames(asv_table), taxonomy$strain_ID) 
taxonomy <- taxonomy[idx, ]

### subset samples of interest

idx <- T &
       design$compartment %in% c("roots", "rhizo") &
       design$CO2 %in% 800 #&
       # design$replicate %in% c("A") &
       # design$treatment %in% c("SC_m_symbiont") &
       # design$treatment %in% c("SC_p_symbiont") &
       # design$treatment %in% c("B_A_SC") &
       # design$treatment %in% c("SC_p_symbiont", "B_A_SC") &
       # !is.na(design$absolute_abundance) &
       T

design_subset <- design[idx, ]
asv_table_subset <- asv_table_norm[, idx]

### beta diversity

colors <- data.frame(group=c("SC_m_symbiont", "SC_p_symbiont", "B_A_SC"),
                     color=c("#0000FF", "#FF69B4", "#32CD32"))


shapes <- data.frame(group=c("roots", "rhizo"),
                     shape=c(root_shape, rhizosphere_shape))

# PCoA Bray-Curtis

bray_curtis <- vegdist(t(asv_table_subset), method="bray")

k <- 2
pcoa <- cmdscale(bray_curtis, k=k, eig=T)
points <- pcoa$points
eig <- pcoa$eig
points <- as.data.frame(points)
colnames(points) <- c("x", "y")

points <- cbind(points, design_subset[match(rownames(points), design_subset$SampleID), ])

colors <- colors[colors$group %in% points$treatment, ]
points$treatment <- factor(points$treatment, levels=colors$group)

shapes <- shapes[shapes$group %in% points$compartment, ]
points$compartment <- factor(points$compartment, levels=shapes$group)

# calculate centroids per condition and joining segments

centroids <- aggregate(cbind(points$x, points$y) ~ compartment, data=points, FUN=mean)
segments <- merge(points, setNames(centroids, c('compartment','seg_x','seg_y')), by='compartment', sort=FALSE)

# set caption order

points$treatment<-factor(points$treatment,levels=c("SC_m_symbiont",
                                                           "SC_p_symbiont",
                                                           "B_A_SC"))
# set caption labels

custom_labels <- c("SC_m_symbiont" = "Bacterial SynCom",
                     "SC_p_symbiont" = "SynCom + Rhizobia",
                     "B_A_SC" = "SynCom + Rhizobia + AMF")

# plot PCo 1 and 2

p <- ggplot(points, aes(x=x, y=y, color=treatment, shape=compartment)) +
     geom_point(alpha=pcoa_alpha, size=pcoa_size) +
     geom_point(alpha=pcoa_alpha, size=pcoa_size) +
     geom_segment(data=segments, mapping=aes(xend=seg_x, yend=seg_y), alpha=segment_alpha, size=0.5) +
     scale_colour_manual(values=as.character(colors$color), labels=custom_labels) +
     scale_shape_manual(values=shapes$shape) +
     labs(x=paste("PCoA 1 (", format(100 * eig[1] / sum(eig), digits=4), "%)", sep=""),
     y=paste("PCoA 2 (", format(100 * eig[2] / sum(eig), digits=4), "%)", sep="")) +
     ggtitle(paste("PCoA - 800 ppm")) +
     main_theme +
     theme(legend.position = "top", legend.box = "vertical") +
     theme(legend.text = element_text(size = 10)) +
     theme(legend.title = element_text(size = 10)) +
     theme(legend.key.height = unit(0, "cm")) +
     theme(plot.title = element_text(hjust = 0.5)) 

ggsave(paste(figures.dir, "PCoA-800.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)

