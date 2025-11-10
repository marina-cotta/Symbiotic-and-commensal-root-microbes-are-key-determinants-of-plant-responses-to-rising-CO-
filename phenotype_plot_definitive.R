library("ggplot2")
library("multcompView")
library("PMCMRplus") # for non-parametric tests
library("scales") 
library("reshape")
library("MASS")
library("dplyr")


list.files()


getwd()
colnames(input_data)
class(input_data$replicate)

########## import and format data ############

input_data <- read.table("phenotype_data.txt",sep="\t", header=TRUE)

# idx <- input_data$final_day %in%
#   c("TRUE")
# input_data <- input_data[idx, ]

#SET ORDER FOR TREATMENTS IN THE PLOT
input_data$treatment<-factor(input_data$treatment,levels=c("axenic",
                                                           "AMF",
                                                           "symbiont",
                                                           "SC_m_symbiont",
                                                           "SC_p_symbiont",
                                                           "B_A_SC"))

#SET COLORS FOR TREATMENTS
colors <- data.frame(group=c("axenic",
                             "AMF",
                             "symbiont",
                             "SC_m_symbiont",
                             "SC_p_symbiont",
                             "B_A_SC"),
                     
                     
                     color=
                       c("grey30", 
                         "#FF4500", 
                         "#800080", 
                         "#0000FF", 
                         "#FF69B4", 
                         "#32CD32")) 


#SET ORDER FOR FACETS
input_data$CO2<-factor(input_data$CO2,levels=c("200",
                                               "400",
                                               "800"))


# custom labes for titles

custom_labels <- c("200" = "200 (ppm)", 
                   "400" = "400 (ppm)", 
                   "800" = "800 (ppm)")

custom_labels_2 <- c("axenic" = "Axenic",
                     "AMF" = "AMF",
                     "symbiont" = "M. loti",
                     "SC_m_symbiont" = "SC",
                     "SC_p_symbiont" = "SC + M",
                     "B_A_SC" = "SC + M + A")



# blot 


columns_to_plot <- c("shoot_weight", "root_weight", "root_shoot", "shoot_p_root", "chlorophyll")
columns_to_plot <- c("shoot_length")
columns_to_plot <- c("normalized_flux")


# Loop over each column
for (column in columns_to_plot) {
  # Create the plot
  p <- ggplot(data=input_data, aes_string(x="treatment", y=column)) +
    geom_boxplot(size=0.5, outlier.shape = NA) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
    geom_jitter(aes_string(colour = "treatment", shape="replicate"), width = 0.20, height = 0, size=1.5, alpha=0.6) +
    scale_colour_manual(values=as.character(colors$color)) +
    facet_wrap(~factor(CO2, levels=c('200','400',"800"))) +
    facet_wrap(~CO2, labeller = labeller(CO2 = custom_labels)) +
    theme(panel.border = element_rect(colour="grey")) +
    theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
    ggtitle(column) + 
    ylab(column) +
    theme(plot.title=element_text(hjust=0.5, size=14, face="bold")) +
    theme(strip.text = element_text(size=16)) +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_text(size=14, angle=45, vjust=1, hjust=1)) + # Adjust vjust and hjust
    theme(axis.title.y = element_text(size=14, angle=90),
          axis.text.y = element_text(size=14, angle=360)) +
    theme(legend.position = "bottom", legend.box = "horizontal") +
    guides(color = guide_legend(nrow = 2)) +
    theme(legend.text = element_text(size = 10)) +
    scale_y_continuous(expand = c(0,0)) +
    scale_x_discrete(labels = custom_labels_2) + 
    geom_hline(yintercept = 0, color = "black", linetype = "dashed")
    
    # Save the plot
    ggsave(plot = p, width = 10, height = 5, dpi = 300, filename = paste0(column, "_EC.pdf"))
}


#plots for nodules

idx <- input_data$nodules %in%
  c("TRUE")
input_data <- input_data[idx, ]



#SET ORDER FOR TREATMENTS IN THE PLOT
input_data$treatment<-factor(input_data$treatment,levels=c("symbiont",
                                                           "SC_p_symbiont",
                                                           "B_A_SC"))

#SET COLORS FOR TREATMENTS
colors <- data.frame(group=c("symbiont",
                             "SC_p_symbiont",
                             "B_A_SC"),
                     
                     
                     color=
                       c("#800080", 
                         "#FF69B4", 
                         "#32CD32")) 


#SET ORDER FOR FACETS
input_data$CO2<-factor(input_data$CO2,levels=c("200",
                                               "400",
                                               "800"))


# custom labes for titles

custom_labels <- c("200" = "200 ppm", 
                   "400" = "400 ppm", 
                   "800" = "800 ppm")

custom_labels_2 <- c("symbiont" = "M. loti",
                     "SC_p_symbiont" = "SC + M",
                     "B_A_SC" = "SC + M + A")


# blot nod number

columns_to_plot <- c("nod_number", "nod_weight")

# Loop over each column
for (column in columns_to_plot) {
  # Create the plot
  p <- ggplot(data=input_data, aes_string(x="treatment", y=column)) +
    geom_boxplot(size=0.5, outlier.shape = NA) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
    geom_jitter(aes_string(colour = "treatment", shape="replicate"), width = 0.20, height = 0, size=1.5, alpha=0.6) +
    scale_colour_manual(values=as.character(colors$color)) +
    facet_wrap(~factor(CO2, levels=c('200','400',"800"))) +
    facet_wrap(~CO2, labeller = labeller(CO2 = custom_labels)) +
    theme(panel.border = element_rect(colour="grey")) +
    theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
    ggtitle(column) + 
    ylab(column) +
    theme(plot.title=element_text(hjust=0.5, size=14, face="bold")) +
    theme(strip.text = element_text(size=16)) +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_text(size=14, angle=45, vjust=1, hjust=1)) + # Adjust vjust and hjust
    theme(axis.title.y = element_text(size=14, angle=90),
          axis.text.y = element_text(size=14, angle=360)) +
    theme(legend.position = "bottom", legend.box = "horizontal") +
    guides(color = guide_legend(nrow = 2)) +
    theme(legend.text = element_text(size = 10)) +
    scale_y_continuous(expand = c(0,0)) +
    scale_x_discrete(labels = custom_labels_2)  # Use custom_labels_2 for x-axis
  #geom_hline(yintercept = 0, color = "red", linetype = "dashed")
  
  # Save the plot
  ggsave(plot = p, width = 10, height = 5, dpi = 300, filename = paste0(column, "_EC.pdf"))
}



#plots for absolute abundance



input_data <- read.table("absolute_abundance.txt",sep="\t", header=TRUE)

input_data <- na.omit(input_data)

input_data$treatment<-factor(input_data$treatment,levels=c("symbiont",
                                                           "SC_m_symbiont",
                                                           "SC_p_symbiont",
                                                           "B_A_SC"))

#SET COLORS FOR TREATMENTS
colors <- data.frame(group=c("symbiont",
                             "SC_m_symbiont",
                             "SC_p_symbiont",
                             "B_A_SC"),
                     
                     
                     color=
                       c("#800080", 
                                 "#0000FF", 
                                 "#FF69B4", 
                                 "#32CD32")) 
                                 

#SET ORDER FOR FACETS
input_data$CO2<-factor(input_data$CO2,levels=c("200",
                                               "400",
                                               "800"))


# custom labes for titles

custom_labels <- c("200" = "200 ppm", 
                   "400" = "400 ppm", 
                   "800" = "800 ppm")

custom_labels_2 <- c("symbiont" = "M. loti",
                     "SC_m_symbiont" = "SC",
                     "SC_p_symbiont" = "SC + M",
                     "B_A_SC" = "SC + M + A")



columns_to_plot <- c("quantification")

#plot per CO2
# Loop over each column
for (column in columns_to_plot) {
  # Create the plot
  p <- ggplot(data=input_data, aes_string(x="treatment", y=column)) +
    geom_boxplot(size=0.5, outlier.shape = NA) +
    theme_bw() +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
    geom_jitter(aes_string(colour = "treatment", shape="replicate"), width = 0.20, height = 0, size=1.5, alpha=0.6) +
    scale_colour_manual(values=as.character(colors$color)) +
    facet_wrap(~factor(CO2, levels=c('200','400',"800"))) +
    facet_wrap(~CO2, labeller = labeller(CO2 = custom_labels)) +
    theme(panel.border = element_rect(colour="grey")) +
    theme(strip.background = element_rect(fill = "grey", colour = "grey")) +
    ggtitle(column) + 
    ylab(column) +
    theme(plot.title=element_text(hjust=0.5, size=14, face="bold")) +
    theme(strip.text = element_text(size=16)) +
    theme(axis.title.x = element_blank(),
          axis.text.x = element_text(size=14, angle=45, vjust=1, hjust=1)) + # Adjust vjust and hjust
    theme(axis.title.y = element_text(size=14, angle=90),
          axis.text.y = element_text(size=14, angle=360)) +
    theme(legend.position = "bottom", legend.box = "horizontal") +
    guides(color = guide_legend(nrow = 2)) +
    theme(legend.text = element_text(size = 10)) +
    scale_y_continuous(expand = c(0,0)) +
    scale_x_discrete(labels = custom_labels_2)  # Use custom_labels_2 for x-axis
  #geom_hline(yintercept = 0, color = "red", linetype = "dashed")
  
  # Save the plot
  ggsave(plot = p, width = 10, height = 5, dpi = 300, filename = paste0(column, "_perCO2_EC.pdf"))
}



#plots for AMF colonization



input_data <- read.table("amf_colonization.txt",sep="\t", header=TRUE)

input_data$treatment<-factor(input_data$treatment,levels=c("AMF",
                                                           "B_A_SC"))

#SET COLORS FOR TREATMENTS
colors <- c(AMF = "#FF4500", B_A_SC = "#32CD32")
color_values <- as.character(colors)


#SET ORDER FOR FACETS
input_data$CO2<-factor(input_data$CO2,levels=c("200",
                                               "400",
                                               "800"))


# custom labes for titles

custom_labels <- c("200" = "200 ppm", 
                   "400" = "400 ppm", 
                   "800" = "800 ppm")

custom_labels_2 <- c("AMF" = "AMF",
                     "B_A_SC" = "SC + M + A")



columns_to_plot <- c("quantification")

#plot per CO2
# Loop over each column
for (column in columns_to_plot) {
  p <- ggplot(input_data, aes(x = treatment, y = .data[[column]])) +
    geom_boxplot(size = 0.5, outlier.shape = NA) +
    geom_jitter(aes(colour = treatment, shape = replicate),
                width = 0.20, height = 0, size = 1.5, alpha = 0.6) +
    scale_colour_manual(values = color_values) +
    facet_wrap(vars(CO2), labeller = labeller(CO2 = custom_labels)) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "grey"),
      strip.background = element_rect(fill = "grey", colour = "grey"),
      strip.text = element_text(size = 16),
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title.x = element_blank(),
      axis.text.x = element_text(size = 14, angle = 45, vjust = 1, hjust = 1),
      axis.title.y = element_text(size = 14),
      axis.text.y = element_text(size = 14),
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.text = element_text(size = 10)
    ) +
    guides(color = guide_legend(nrow = 2)) +
    #scale_y_continuous(expand = c(0, 0)) +
    scale_x_discrete(labels = custom_labels_2) +
    ggtitle(column) +
    ylab(column)  # Use custom_labels_2 for x-axis
  #geom_hline(yintercept = 0, color = "red", linetype = "dashed")
  
  # Save the plot
  ggsave(plot = p, width = 10, height = 5, dpi = 300, filename = paste0(column, "amf-colonization_EC.pdf"))
}


