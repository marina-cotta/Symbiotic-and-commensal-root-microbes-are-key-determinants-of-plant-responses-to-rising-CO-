library(dplyr)
library(tidyr)
library(tidyverse)
library(ggplot2)
library(ggpattern)


# avg table for general phenotype

input_data <- read.table("phenotype_data_EC.txt",sep="\t", header=TRUE)


average_table <- input_data %>%
  group_by(SAMPLE, treatment, CO2) %>%
  summarize(
    shoot_weight_avg = mean(shoot_weight, na.rm = TRUE),
    root_weight_avg = mean(root_weight, na.rm = TRUE),
    nod_number_avg = mean(nod_number, na.rm = TRUE),
    nod_weight_avg = mean(nod_weight, na.rm = TRUE),
    root_shoot_avg = mean(root_shoot, na.rm = TRUE),
    shoot_p_root_avg = mean(shoot_p_root, na.rm = TRUE),
    chlorophyll_avg = mean(chlorophyll, na.rm = TRUE)
  )


# avg table for shoot length

input_data <- read.table("phenotype_data_EC_shoot.txt",sep="\t", header=TRUE)

average_table_shoot <- input_data %>%
  group_by(SAMPLE, treatment, CO2) %>%
  summarize(
    shoot_length_avg = mean(shoot_length, na.rm = TRUE))

# avg table for CO2 normalized flux

input_data <- read.table("co2_normalized.txt",sep="\t", header=TRUE)

input_data$slopeuMolperh <- as.numeric(input_data$slopeuMolperh)

average_table_co2 <- input_data %>%
  group_by(SAMPLE, treatment, CO2) %>%
  summarize(
    normalized_flux_avg = mean(slopeuMolperh, na.rm = TRUE))


write.table(average_table_co2, file = "avg_table_co2.txt", sep = "\t", row.names = FALSE, quote = FALSE)

average_table_co2$normalized_flux_avg <- average_table_co2$normalized_flux_avg * -1

# avg table for bacterial load

input_data <- read.table("absolute_abundance.txt",sep="\t", header=TRUE)

average_table_abs_abd <- input_data %>%
  group_by(SAMPLE, treatment, CO2) %>%
  summarize(
    absolute_abundance_avg = mean(quantification, na.rm = TRUE))



# left join tables

avg_table = average_table %>% left_join(average_table_shoot) %>% left_join(average_table_co2) %>% left_join(average_table_abs_abd)


# extracting ppm information from the SAMLE column
avg_table$co2 = sapply(str_split(avg_table$SAMPLE, '_'), FUN = function(x) {return(x[length(x)])})

# extracting the condtion/treatment informatino from the sample column
avg_table$treatment = sapply(str_split(avg_table$SAMPLE, '_'), FUN = function(x) paste0(x[1:length(x)-1], collapse="_"))

# subsetting 400 ppm data
# using the pipe operator "%>%"
ppm400 = avg_table %>% filter(co2 == "400")
colnames(ppm400) = paste0("ppm400_", colnames(ppm400))


# subset everything that is not our reference (400 ppm)
avg_table = avg_table %>% filter(!co2 == "400")


# merge data together
?left_join
avg_table = avg_table %>% left_join(ppm400, by=c("treatment" = "ppm400_treatment"))



# now we can calculate fold changes 
#800 to 200
#shoot_weight
avg_table$shoot_weight_avg_fold_change = log2(avg_table$shoot_weight_avg / avg_table$ppm400_shoot_weight_avg)
#root_weight
avg_table$root_weight_avg_fold_change = log2(avg_table$root_weight_avg / avg_table$ppm400_root_weight_avg)
#nod_number
avg_table$nod_number_avg_fold_change = log2(avg_table$nod_number_avg / avg_table$ppm400_nod_number_avg)
#nod_weight
avg_table$nod_weight_avg_fold_change = log2(avg_table$nod_weight_avg / avg_table$ppm400_nod_weight_avg)
#root_shoot
avg_table$root_shoot_avg_fold_change = log2(avg_table$root_shoot_avg / avg_table$ppm400_root_shoot_avg)
#shoot_p_root
avg_table$shoot_p_root_avg_fold_change = log2(avg_table$shoot_p_root_avg / avg_table$ppm400_shoot_p_root_avg)
#chlorophyll
avg_table$chlorophyll_avg_fold_change = log2(avg_table$chlorophyll_avg / avg_table$ppm400_chlorophyll_avg)
#shoot_length
avg_table$shoot_length_avg_fold_change = log2(avg_table$shoot_length_avg / avg_table$ppm400_shoot_length_avg)
#normalized_flux
avg_table$normalized_flux_avg_fold_change = log2(avg_table$normalized_flux_avg / avg_table$ppm400_normalized_flux_avg)
#absolute_abundance
avg_table$absolute_abundance_avg_fold_change = log2(avg_table$absolute_abundance_avg / avg_table$ppm400_absolute_abundance_avg)

#400 to 200

#shoot_weight
avg_table$shoot_weight_avg_fold_change_2 = log2(avg_table$ppm400_shoot_weight_avg / avg_table$shoot_weight_avg)
#root_weight
avg_table$root_weight_avg_fold_change_2 = log2(avg_table$ppm400_root_weight_avg / avg_table$root_weight_avg)
#nod_number
avg_table$nod_number_avg_fold_change_2 = log2(avg_table$ppm400_nod_number_avg / avg_table$nod_number_avg)
#nod_weight
avg_table$nod_weight_avg_fold_change_2 = log2(avg_table$ppm400_nod_weight_avg / avg_table$nod_weight_avg)
#root_shoot
avg_table$root_shoot_avg_fold_change_2 = log2(avg_table$ppm400_root_shoot_avg / avg_table$root_shoot_avg)
#shoot_p_root
avg_table$shoot_p_root_avg_fold_change_2 = log2(avg_table$ppm400_shoot_p_root_avg / avg_table$shoot_p_root_avg)
#chlorophyll
avg_table$chlorophyll_avg_fold_change_2 = log2(avg_table$ppm400_chlorophyll_avg / avg_table$chlorophyll_avg)
#shoot_length
avg_table$shoot_length_avg_fold_change_2 = log2(avg_table$ppm400_shoot_length_avg / avg_table$shoot_length_avg)
#normalized_flux
avg_table$normalized_flux_avg_fold_change_2 = log2(avg_table$ppm400_normalized_flux_avg / avg_table$normalized_flux_avg)
#absolute_abundance
avg_table$absolute_abundance_avg_fold_change_2 = log2(avg_table$ppm400_absolute_abundance_avg / avg_table$absolute_abundance_avg)


#make foldchange table

write.table(avg_table, file = "avg_table.txt", sep = "\t", row.names = FALSE, quote = FALSE)



foldchange_table <- avg_table %>% select("SAMPLE", "treatment", "CO2", "shoot_weight_avg_fold_change", "root_weight_avg_fold_change", "nod_number_avg_fold_change", 
                                         "nod_weight_avg_fold_change", "root_shoot_avg_fold_change", "shoot_p_root_avg_fold_change", 
                                         "chlorophyll_avg_fold_change", "shoot_length_avg_fold_change", 
                                         "normalized_flux_avg_fold_change", "absolute_abundance_avg_fold_change")

#get the average 

columns_to_average <- c("shoot_weight_avg_fold_change", "root_weight_avg_fold_change", 
                        "nod_number_avg_fold_change", "nod_weight_avg_fold_change", 
                        "root_shoot_avg_fold_change", "shoot_p_root_avg_fold_change", 
                        "chlorophyll_avg_fold_change", "shoot_length_avg_fold_change", 
                        "normalized_flux_avg_fold_change", "absolute_abundance_avg_fold_change")

# Calculate the row-wise average for the specified columns
foldchange_table <- read.table("foldchange_table.txt",sep="\t", header=TRUE)
foldchange_table$average_fold_change <- rowMeans(foldchange_table[, columns_to_average], na.rm = TRUE)

#write.table(foldchange_table, file = "log2foldchange_table.txt", sep = "\t", row.names = FALSE, quote = FALSE)



#SET ORDER FOR TREATMENTS IN THE PLOT
#SET ORDER FOR TREATMENTS IN THE PLOT
foldchange_table$treatment<-factor(foldchange_table$treatment,levels=c("axenic",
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
foldchange_table$CO2 <- as.character(foldchange_table$CO2)
foldchange_table$CO2<-factor(foldchange_table$CO2,levels=c("200",
                                               "800"))


p <- ggplot(foldchange_table, aes(x = treatment, y = average_fold_change, fill = treatment, pattern = CO2, width = 0.4)) + 
  geom_bar_pattern(stat = "identity", colour = "black", linewidth = 0.5, position = position_dodge(preserve = "single"),
                   pattern_colour = "black",
                   pattern_density = 0.2,
                   pattern_spacing = 0.025,
                   pattern_key_scale_factor = 0.2) +
  scale_fill_manual(values = c("grey30", 
                               "#FF4500", 
                               "#800080", 
                               "#0000FF", 
                               "#FF69B4", 
                               "#32CD32")) +
  scale_pattern_manual(values = c("200" = "none", "800" = "regular_polygon")) +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_blank()) +
  ggtitle("Treatment contribution on CO2 impact") + 
  ylab("log2 (fold change)") +
  theme(plot.title=element_text(hjust=0.5, size=14, face="bold")) +
  theme(strip.text = element_text(face="bold", size=12)) +
  theme(axis.title.x = element_blank(),
        axis.text.x = element_blank()) +
  theme(axis.title.y = element_text(size=14, angle=90),
        axis.text.y = element_text(size=12, angle=360)) +
  theme(legend.position = "bottom") +
  theme(legend.text = element_text(size = 10)) +
  scale_y_continuous(
    limits = c(0, 2.5), 
    breaks = seq(0, 2.5, 0.25), 
    expand = c(0, 0),
    labels = scales::number_format()
  ) 
  



ggsave(plot = p, width = 4, height = 4, dpi = 300, filename = "treatment_contribution_log2foldchange.pdf")







