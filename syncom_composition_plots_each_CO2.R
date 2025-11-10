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


# melt the dataframe and add meta data
asv_melted = melt(asv_table_norm)
colnames(asv_melted) = c("strain_ID", "SampleID", "RA")
head(design)
head(asv_melted)

# adding the meta-data
asv_table = asv_melted %>% left_join(design) %>% left_join(taxonomy) 

# subset only the data containing a syncom treatment
asv_table_subset = asv_table %>% dplyr::filter(treatment %in% c("SC_m_symbiont", "SC_p_symbiont", "B_A_SC"))
asv_table_subset = asv_table_subset %>% dplyr::filter(CO2 %in% c("200"))

# convert the CO2 concentration to a character
asv_table_subset$CO2 = as.character(asv_table_subset$CO2)


# get the mean per group (per treatment, per CO2, per strain)
mean_RA = asv_table_subset %>% 
  dplyr::group_by(sample,treatment, compartment, CO2, strain_ID, family) %>% 
  dplyr::summarise(meanRA = mean(RA))

mean_RA$CO2 = as.character(mean_RA$CO2)
mean_RA$CO2 = as.numeric(mean_RA$CO2)

mean_RA$treatment<-factor(mean_RA$treatment,levels=c("SC_m_symbiont",
                                               "SC_p_symbiont",
                                               "B_A_SC"))

custom_labels <- c("SC_m_symbiont" = "SC", "SC_p_symbiont" = "SC + M", "B_A_SC" = "SC + M + A")

 
mean_RA$compartment<-factor(mean_RA$compartment,levels=c("input",
                                               "rhizo",
                                               "roots"))

custom_labels2 <- c("input" = "Inputs", "rhizo" = "Rhizosphere", "roots" = "Roots")


mean_RA$family<-factor(mean_RA$family,levels=c("Flavobacteriaceae",
                                               "Pseudomonadaceae",
                                               "Xanthomonadaceae",
                                               "Comamonadaceae",
                                               "Oxalobacteraceae",
                                               "Microbacteriaceae",
                                               "Alcaligenaceae",
                                               "Hyphomicrobiaceae",
                                               "Caulobacteraceae",
                                               "Rhizobiaceae",
                                               "Bradyrhizobiaceae",
                                               "Mycobacteriaceae",
                                               "Intrasporangiaceae",
                                               "Streptomycetaceae",
                                               "Bacillaceae"))

# bar plot by compartment
p <- ggplot(mean_RA, aes(x=treatment, y=meanRA, fill=family)) +
  geom_bar(stat = "identity") +
  facet_wrap(~compartment, scales = "free_x", labeller = labeller(compartment = custom_labels2)) +
  scale_fill_manual(values=c("#D7BAFF", "#FF9AA2",  "#7F8C8D", "#FFDAC1", "#BAFFC9", 
                             "#F39C12", "#BDC3C7", "#D35400", "#2980B9", "#BAE1FF", 
                             "#FFFFBA", "#8E44AD", "#2C3E50", "#27AE60", "#F1C40F"  )) +
                                        theme_bw()+
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank())+
  theme(panel.border = element_rect(colour="grey"))+
  theme(panel.border = element_rect(colour="grey"))+
  theme(strip.background = element_rect(fill = "grey", colour = "grey"))+
  ggtitle("Microbial profile composition - 200 (ppm)") +
  ylab("Mean of relative abundance") +
  scale_x_discrete(labels = custom_labels) +
  theme(plot.title=element_text(hjust=0.5, size=24)) +
  theme(strip.text = element_text(size=14)) +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_text(size=14, angle=45, vjust=1, hjust=1)) +
  theme(axis.title.y = element_text(size=18, angle=90),
        axis.text.y = element_text(size=12, angle=360))+
  theme(legend.position = "bottom", legend.box = "horizontal") +
  theme(legend.text = element_text(size = 10)) +
  theme(legend.position="none") +
  scale_y_continuous(limits = c(0,1),breaks = seq(0,1,0.25), expand = c(0,0)) 

ggsave(paste(figures.dir, "SC_composition_200.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)


