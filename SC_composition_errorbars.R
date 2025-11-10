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
asv_table_subset = asv_table_subset %>% dplyr::filter(compartment %in% c("roots"))

# convert the CO2 concentration to a character
asv_table_subset$CO2 = as.character(asv_table_subset$CO2)


# get the mean per group (per treatment, per CO2, per strain)
mean_RA = asv_table_subset %>% 
  dplyr::group_by(sample, treatment, compartment, CO2, strain_ID, family) %>% 
  dplyr::summarise(
    meanRA = mean(RA),
    sdRA = sd(RA)
  )

mean_RA$CO2 = as.character(mean_RA$CO2)
mean_RA$CO2 = as.numeric(mean_RA$CO2)

write.table(mean_RA, "mean_RA.csv", sep=",", quote=F, col.names=T, row.names=F)


#############################################################################################################################
# lineplot - by treatment - roots - 1

mean_RA_subset = mean_RA %>% dplyr::filter(family %in% c("Flavobacteriaceae",
                                                         "Pseudomonadaceae"))

mean_RA_subset$treatment<-factor(mean_RA_subset$treatment,levels=c("SC_m_symbiont",
                                                     "SC_p_symbiont",
                                                     "B_A_SC"))

custom_labels <- c("SC_m_symbiont" = "SynCom", "SC_p_symbiont" = "SynCom + M. loti", "B_A_SC" = "SynCom + M. loti + AMF")

mean_RA_subset$CO2<-factor(mean_RA_subset$CO2,levels=c("200",
                                         "400",
                                         "800"))

custom_labels2 <- c("200" = "200 (ppm)", "400" = "400 (ppm)", "800" = "800 (ppm)")


mean_RA_subset$family<-factor(mean_RA_subset$family,levels=c("Flavobacteriaceae",
                                               "Pseudomonadaceae"))


p <- ggplot(mean_RA_subset, aes(x=CO2, y=meanRA, color=family, group=family)) +
  geom_point(size=3) +  # Use geom_point for circles
  geom_line(linewidth=0.5, alpha=0.5) +  # Use geom_line for thin lines
  geom_errorbar(aes(ymin = meanRA - sdRA, ymax = meanRA + sdRA), linewidth = 0.2, alpha=0.4, width=0.2) +  # Add error bars
  facet_wrap(~treatment, scales = "free_x", labeller = labeller(treatment = custom_labels)) +
  scale_color_manual(values=c("#D7BAFF", 
                              "#FF9AA2")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
  theme(panel.border = element_rect(colour="grey")) +
  theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
  ggtitle("Microbial profile composition - Roots") +
  ylab("Mean of relative abundance") +
  xlab("CO2 (ppm)") +
  scale_x_discrete(labels = custom_labels) +
  theme(plot.title=element_text(hjust=0.5, size=20, face="bold")) +
  theme(strip.text = element_text(size=9)) +
  theme(axis.title.x = element_text(size=14, angle=360),
        axis.text.x = element_text(size=12, angle=360, vjust=0.5)) +
  theme(axis.title.y = element_text(size=14, angle=90),
        axis.text.y = element_text(size=12, angle=360)) +
  theme(legend.position="none") 

ggsave(paste(figures.dir, "SC_composition_roots-lineplot-error-bar-1.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)

#############################################################################################################################
# lineplot - by treatment - roots - 2

mean_RA_subset = mean_RA %>% dplyr::filter(family %in% c("Xanthomonadaceae",
                                                         "Comamonadaceae",
                                                         "Oxalobacteraceae",
                                                         "Microbacteriaceae",
                                                         "Alcaligenaceae",
                                                         "Hyphomicrobiaceae",
                                                         "Mycobacteriaceae"))

mean_RA_subset$treatment<-factor(mean_RA_subset$treatment,levels=c("SC_m_symbiont",
                                                                   "SC_p_symbiont",
                                                                   "B_A_SC"))

custom_labels <- c("SC_m_symbiont" = "SynCom", "SC_p_symbiont" = "SynCom + M. loti", "B_A_SC" = "SynCom + M. loti + AMF")

mean_RA_subset$CO2<-factor(mean_RA_subset$CO2,levels=c("200",
                                                       "400",
                                                       "800"))

custom_labels2 <- c("200" = "200 (ppm)", "400" = "400 (ppm)", "800" = "800 (ppm)")


mean_RA_subset$family<-factor(mean_RA_subset$family,levels=c("Xanthomonadaceae",
                                                             "Comamonadaceae",
                                                             "Oxalobacteraceae",
                                                             "Microbacteriaceae",
                                                             "Alcaligenaceae",
                                                             "Hyphomicrobiaceae",
                                                             "Mycobacteriaceae"))

p <- ggplot(mean_RA_subset, aes(x=CO2, y=meanRA, color=family, group=family)) +
  geom_point(size=3) +  # Use geom_point for circles
  geom_line(linewidth=0.5, alpha=0.5) +  # Use geom_line for thin lines
  geom_errorbar(aes(ymin = meanRA - sdRA, ymax = meanRA + sdRA), linewidth = 0.2, alpha=0.4, width=0.2) +
  facet_wrap(~treatment, scales = "free_x", labeller = labeller(treatment = custom_labels)) +
  scale_color_manual(values=c("#7F8C8D", 
    "#FFDAC1", 
    "#BAFFC9", 
    "#F39C12", 
    "#BDC3C7", 
    "#D35400", 
    "#8E44AD")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
  theme(panel.border = element_rect(colour="grey")) +
  theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
  ggtitle("Microbial profile composition - Roots") +
  ylab("Mean of relative abundance") +
  xlab("CO2 (ppm)") +
  scale_x_discrete(labels = custom_labels) +
  theme(plot.title=element_text(hjust=0.5, size=20, face="bold")) +
  theme(strip.text = element_text(size=9)) +
  theme(axis.title.x = element_text(size=14, angle=360),
        axis.text.x = element_text(size=12, angle=360, vjust=0.5)) +
  theme(axis.title.y = element_text(size=14, angle=90),
        axis.text.y = element_text(size=12, angle=360)) +
  theme(legend.position="none") 

ggsave(paste(figures.dir, "SC_composition_roots-lineplot-error-bar-2.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)

#############################################################################################################################
# lineplot - by treatment - roots - 3

mean_RA_subset = mean_RA %>% dplyr::filter(family %in% c("Caulobacteraceae",
                                                         "Rhizobiaceae",
                                                         "Bradyrhizobiaceae",
                                                         "Intrasporangiaceae",
                                                         "Streptomycetaceae",
                                                         "Bacillaceae"))

mean_RA_subset$treatment<-factor(mean_RA_subset$treatment,levels=c("SC_m_symbiont",
                                                                   "SC_p_symbiont",
                                                                   "B_A_SC"))

custom_labels <- c("SC_m_symbiont" = "SynCom", "SC_p_symbiont" = "SynCom + M. loti", "B_A_SC" = "SynCom + M. loti + AMF")

mean_RA_subset$CO2<-factor(mean_RA_subset$CO2,levels=c("200",
                                                       "400",
                                                       "800"))

custom_labels2 <- c("200" = "200 (ppm)", "400" = "400 (ppm)", "800" = "800 (ppm)")


mean_RA_subset$family<-factor(mean_RA_subset$family,levels=c("Caulobacteraceae",
                                                             "Rhizobiaceae",
                                                             "Bradyrhizobiaceae",
                                                             "Intrasporangiaceae",
                                                             "Streptomycetaceae",
                                                             "Bacillaceae"))

p <- ggplot(mean_RA_subset, aes(x=CO2, y=meanRA, color=family, group=family)) +
  geom_point(size=3) +  # Use geom_point for circles
  geom_line(linewidth=0.5, alpha=0.5) +  # Use geom_line for thin lines
  geom_errorbar(aes(ymin = meanRA - sdRA, ymax = meanRA + sdRA), linewidth = 0.2, alpha=0.4, width=0.2) +
  facet_wrap(~treatment, scales = "free_x", labeller = labeller(treatment = custom_labels)) +
  scale_color_manual(values=c("#2980B9", 
                              "#BAE1FF", 
                              "#FFFFBA", 
                              "#2C3E50", 
                              "#27AE60", 
                              "#F1C40F")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
  theme(panel.border = element_rect(colour="grey")) +
  theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
  ggtitle("Microbial profile composition - Roots") +
  ylab("Mean of relative abundance") +
  xlab("CO2 (ppm)") +
  scale_x_discrete(labels = custom_labels) +
  theme(plot.title=element_text(hjust=0.5, size=20, face="bold")) +
  theme(strip.text = element_text(size=9)) +
  theme(axis.title.x = element_text(size=14, angle=360),
        axis.text.x = element_text(size=12, angle=360, vjust=0.5)) +
  theme(axis.title.y = element_text(size=14, angle=90),
        axis.text.y = element_text(size=12, angle=360)) +
  theme(legend.position="none") 

ggsave(paste(figures.dir, "SC_composition_roots-lineplot-error-bar-3.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)

#################################################################################################################################
#line plots for rhizo

# subset only the data containing a syncom treatment
asv_table_subset = asv_table %>% dplyr::filter(treatment %in% c("SC_m_symbiont", "SC_p_symbiont", "B_A_SC"))
asv_table_subset = asv_table_subset %>% dplyr::filter(compartment %in% c("rhizo"))

# convert the CO2 concentration to a character
asv_table_subset$CO2 = as.character(asv_table_subset$CO2)


# get the mean per group (per treatment, per CO2, per strain)
mean_RA = asv_table_subset %>% 
  dplyr::group_by(sample, treatment, compartment, CO2, strain_ID, family) %>% 
  dplyr::summarise(
    meanRA = mean(RA),
    sdRA = sd(RA)
  )

mean_RA$CO2 = as.character(mean_RA$CO2)
mean_RA$CO2 = as.numeric(mean_RA$CO2)

write.table(mean_RA, "mean_RA.csv", sep=",", quote=F, col.names=T, row.names=F)


#############################################################################################################################
# lineplot - by treatment - rhizo - 1

mean_RA_subset = mean_RA %>% dplyr::filter(family %in% c("Flavobacteriaceae",
                                                         "Pseudomonadaceae",
                                                         "Xanthomonadaceae"))

mean_RA_subset$treatment<-factor(mean_RA_subset$treatment,levels=c("SC_m_symbiont",
                                                                   "SC_p_symbiont",
                                                                   "B_A_SC"))

custom_labels <- c("SC_m_symbiont" = "SynCom", "SC_p_symbiont" = "SynCom + M. loti", "B_A_SC" = "SynCom + M. loti + AMF")

mean_RA_subset$CO2<-factor(mean_RA_subset$CO2,levels=c("200",
                                                       "400",
                                                       "800"))

custom_labels2 <- c("200" = "200 (ppm)", "400" = "400 (ppm)", "800" = "800 (ppm)")


mean_RA_subset$family<-factor(mean_RA_subset$family,levels=c("Flavobacteriaceae",
                                                             "Pseudomonadaceae",
                                                             "Xanthomonadaceae"))


p <- ggplot(mean_RA_subset, aes(x=CO2, y=meanRA, color=family, group=family)) +
  geom_point(size=3) +  # Use geom_point for circles
  geom_line(linewidth=0.5, alpha=0.5) +  # Use geom_line for thin lines
  geom_errorbar(aes(ymin = meanRA - sdRA, ymax = meanRA + sdRA), linewidth = 0.2, alpha=0.4, width=0.2) +
  facet_wrap(~treatment, scales = "free_x", labeller = labeller(treatment = custom_labels)) +
  scale_color_manual(values=c("#D7BAFF", 
                              "#FF9AA2",
                              "#7F8C8D")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
  theme(panel.border = element_rect(colour="grey")) +
  theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
  ggtitle("Microbial profile composition - Rhizosphere") +
  ylab("Mean of relative abundance") +
  xlab("CO2 (ppm)") +
  scale_x_discrete(labels = custom_labels) +
  theme(plot.title=element_text(hjust=0.5, size=20, face="bold")) +
  theme(strip.text = element_text(size=9)) +
  theme(axis.title.x = element_text(size=14, angle=360),
        axis.text.x = element_text(size=12, angle=360, vjust=0.5)) +
  theme(axis.title.y = element_text(size=14, angle=90),
        axis.text.y = element_text(size=12, angle=360)) +
  theme(legend.position="none") 

ggsave(paste(figures.dir, "SC_composition_rhizo-lineplot-error-bar-1.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)

#############################################################################################################################
# lineplot - by treatment - rhizo - 2

mean_RA_subset = mean_RA %>% dplyr::filter(family %in% c("Comamonadaceae",
                                                         "Oxalobacteraceae",
                                                         "Alcaligenaceae",
                                                         "Caulobacteraceae"))

mean_RA_subset$treatment<-factor(mean_RA_subset$treatment,levels=c("SC_m_symbiont",
                                                                   "SC_p_symbiont",
                                                                   "B_A_SC"))

custom_labels <- c("SC_m_symbiont" = "SynCom", "SC_p_symbiont" = "SynCom + M. loti", "B_A_SC" = "SynCom + M. loti + AMF")

mean_RA_subset$CO2<-factor(mean_RA_subset$CO2,levels=c("200",
                                                       "400",
                                                       "800"))

custom_labels2 <- c("200" = "200 (ppm)", "400" = "400 (ppm)", "800" = "800 (ppm)")


mean_RA_subset$family<-factor(mean_RA_subset$family,levels=c("Comamonadaceae",
                                                             "Oxalobacteraceae",
                                                             "Alcaligenaceae",
                                                             "Caulobacteraceae"))


p <- ggplot(mean_RA_subset, aes(x=CO2, y=meanRA, color=family, group=family)) +
  geom_point(size=3) +  # Use geom_point for circles
  geom_line(linewidth=0.5, alpha=0.5) +  # Use geom_line for thin lines
  geom_errorbar(aes(ymin = meanRA - sdRA, ymax = meanRA + sdRA), linewidth = 0.2, alpha=0.4, width=0.2) +
  facet_wrap(~treatment, scales = "free_x", labeller = labeller(treatment = custom_labels)) +
  scale_color_manual(values=c("#FFDAC1", 
                              "#BAFFC9",
                              "#BDC3C7", 
                              "#2980B9")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
  theme(panel.border = element_rect(colour="grey")) +
  theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
  ggtitle("Microbial profile composition - Rhizosphere") +
  ylab("Mean of relative abundance") +
  xlab("CO2 (ppm)") +
  scale_x_discrete(labels = custom_labels) +
  theme(plot.title=element_text(hjust=0.5, size=20, face="bold")) +
  theme(strip.text = element_text(size=9)) +
  theme(axis.title.x = element_text(size=14, angle=360),
        axis.text.x = element_text(size=12, angle=360, vjust=0.5)) +
  theme(axis.title.y = element_text(size=14, angle=90),
        axis.text.y = element_text(size=12, angle=360)) +
  theme(legend.position="none") 

ggsave(paste(figures.dir, "SC_composition_rhizo-lineplot-error-bar-2.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)

#############################################################################################################################
# lineplot - by treatment - rhizo - 3

mean_RA_subset = mean_RA %>% dplyr::filter(family %in% c("Microbacteriaceae",
                                                         "Hyphomicrobiaceae",
                                                         "Rhizobiaceae",
                                                         "Bradyrhizobiaceae",
                                                         "Mycobacteriaceae",
                                                         "Intrasporangiaceae",
                                                         "Streptomycetaceae",
                                                         "Bacillaceae"))

mean_RA_subset$treatment<-factor(mean_RA_subset$treatment,levels=c("SC_m_symbiont",
                                                                   "SC_p_symbiont",
                                                                   "B_A_SC"))

custom_labels <- c("SC_m_symbiont" = "SynCom", "SC_p_symbiont" = "SynCom + M. loti", "B_A_SC" = "SynCom + M. loti + AMF")

mean_RA_subset$CO2<-factor(mean_RA_subset$CO2,levels=c("200",
                                                       "400",
                                                       "800"))

custom_labels2 <- c("200" = "200 (ppm)", "400" = "400 (ppm)", "800" = "800 (ppm)")


mean_RA_subset$family<-factor(mean_RA_subset$family,levels=c("Microbacteriaceae",
                                                             "Hyphomicrobiaceae",
                                                             "Rhizobiaceae",
                                                             "Bradyrhizobiaceae",
                                                             "Mycobacteriaceae",
                                                             "Intrasporangiaceae",
                                                             "Streptomycetaceae",
                                                             "Bacillaceae"))


p <- ggplot(mean_RA_subset, aes(x=CO2, y=meanRA, color=family, group=family)) +
  geom_point(size=3) +  # Use geom_point for circles
  geom_line(linewidth=0.5, alpha=0.5) +  # Use geom_line for thin lines
  geom_errorbar(aes(ymin = meanRA - sdRA, ymax = meanRA + sdRA), linewidth = 0.2, alpha=0.4, width=0.2) +
  facet_wrap(~treatment, scales = "free_x", labeller = labeller(treatment = custom_labels)) +
  scale_color_manual(values=c("#F39C12", 
                              "#D35400", 
                              "#BAE1FF",
                              "#FFFFBA",
                              "#8E44AD",
                              "#2C3E50",
                              "#27AE60",
                              "#F1C40F")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
  theme(panel.border = element_rect(colour="grey")) +
  theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
  ggtitle("Microbial profile composition - Rhizosphere") +
  ylab("Mean of relative abundance") +
  xlab("CO2 (ppm)") +
  scale_x_discrete(labels = custom_labels) +
  theme(plot.title=element_text(hjust=0.5, size=20, face="bold")) +
  theme(strip.text = element_text(size=9)) +
  theme(axis.title.x = element_text(size=14, angle=360),
        axis.text.x = element_text(size=12, angle=360, vjust=0.5)) +
  theme(axis.title.y = element_text(size=14, angle=90),
        axis.text.y = element_text(size=12, angle=360)) +
  theme(legend.position="none") 

ggsave(paste(figures.dir, "SC_composition_rhizo-lineplot-error-bar-3.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)

