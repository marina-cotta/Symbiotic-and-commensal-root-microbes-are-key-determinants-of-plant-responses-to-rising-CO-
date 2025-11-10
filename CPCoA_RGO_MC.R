#
# originally by Ruben Garrido-Oter
# garridoo@mpipz.mpg.de

### subset samples of interest

idx <- T &
       design$compartment %in% c("roots") &
       design$CO2 %in% 200 &
       # design$replicate %in% c("A") &
       # design$treatment %in% c("SC_m_symbiont") &
       # design$treatment %in% c("SC_p_symbiont") &
       # design$treatment %in% c("B_A_SC") &
       # design$treatment %in% c("SC_p_symbiont", "B_A_SC") &
       # !is.na(design$absolute_abundance) &
       T

design_subset <- design[idx, ]
asv_table_subset <- asv_table_norm[, idx]

### CPCoA analysis

bray_curtis <- vegdist(t(asv_table_subset), method="bray")

colors <- data.frame(group=c("SC_m_symbiont", "SC_p_symbiont", "B_A_SC"),
                     color=c("#0000FF", "#FF69B4", "#32CD32"))

shapes <- data.frame(group=c("SC_m_symbiont", "SC_p_symbiont", "B_A_SC"),
                     shape=c(19, 19, 19))

sqrt_transform <- T



capscale.gen <- capscale(bray_curtis ~ treatment + Condition(replicate), data=design_subset, add=F, sqrt.dist=sqrt_transform)

# ANOVA-like permutation analysis

perm_anova.gen <- anova.cca(capscale.gen)
print(perm_anova.gen)
                                                    
# generate variability tables and calculate confidence intervals for the variance

var_tbl.gen <- variability_table(capscale.gen)

eig <- capscale.gen$CCA$eig

variance <- capscale.gen$CCA$tot.chi / capscale.gen$tot.chi

variance <- var_tbl.gen["constrained", "proportion"]
p.val <- perm_anova.gen[1, 4]

ci <- cca_ci(capscale.gen, permutations=5000)

print(variance)
print(ci)

# With the values in variance, p.val and ci we can make a barplot figure.
# The figure caption should read something like: Bar heights represent the fraction of variance explained
# by the specified factor (from the constrained ordination analysis), and error bars indicate the 95%
# confidence intervals obtained using a permutation approach.

points_cpcoa <- capscale.gen$CCA$wa[, 1:2]
colnames(points_cpcoa) <- c("x", "y")

points_cpcoa <- cbind(points_cpcoa, design_subset[match(rownames(points_cpcoa), design_subset$SampleID), ])

colors_cpcoa <- colors[colors$group %in% points_cpcoa$treatment, ]
points_cpcoa$treatment <- factor(points_cpcoa$treatment, levels=colors$group)

shapes_cpcoa <- shapes[shapes$group %in% points_cpcoa$treatment, ]
points_cpcoa$treatment <- factor(points_cpcoa$treatment, levels=shapes$group)

# calculate centroids per condition and joining segments

points_cpcoa$treatment_compartment <- paste(points_cpcoa$treatment, points_cpcoa$compartment)

centroids <- aggregate(cbind(points_cpcoa$x, points_cpcoa$y) ~ treatment_compartment, data=points_cpcoa, FUN=mean)
segments <- merge(points_cpcoa, setNames(centroids, c('treatment_compartment','seg_x','seg_y')), by='treatment_compartment', sort=FALSE)

# set caption order

points_cpcoa$treatment<-factor(points_cpcoa$treatment,levels=c("SC_m_symbiont",
                                                   "SC_p_symbiont",
                                                   "B_A_SC"))
# set caption labels

custom_labels <- c("SC_m_symbiont" = "Bacterial SynCom",
                   "SC_p_symbiont" = "SynCom + Rhizobia",
                   "B_A_SC" = "SynCom + Rhizobia + AMF")




# plot CPCo 1 and 2

p <- ggplot(points_cpcoa, aes(x=x, y=y, color=treatment, shape=compartment)) +
     geom_point(alpha=pcoa_alpha, size=pcoa_size) +
     geom_segment(data=segments, mapping=aes(xend=seg_x, yend=seg_y), alpha=segment_alpha, size=0.5) +
     scale_colour_manual(values=as.character(colors$color), labels=custom_labels) +
     scale_shape_manual(values=shapes_cpcoa$shape) +
     labs(x=paste("CPCoA 1 (", format(100 * eig[1] / sum(eig), digits=4), "%)", sep=""),
          y=paste("CPCoA 2 (", format(100 * eig[2] / sum(eig), digits=4), "%)", sep="")) +
     ggtitle(paste(format(100 * variance, digits=3), " % of variance; P=", format(p.val, digits=2), sep="")) +
     ggtitle(bquote("CPCoA - 200 ppm - roots " ~ .(format(100 * variance, digits = 3)) ~ "% of variance;" ~ italic(P) ~ "=" ~ .(format(p.val, digits = 2)))) +
     main_theme +
  theme(legend.position = "top", legend.box = "vertical") +
  theme(legend.text = element_text(size = 10)) +
  theme(legend.title = element_text(size = 10)) +
  theme(legend.key.height = unit(0, "cm")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(paste(figures.dir, "CPCoA-200-roots.pdf", sep=""), p,  width=pcoa_width, height=pcoa_height)


