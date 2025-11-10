library(dplyr)
library(tidyr)
library(tidyverse)
library(fmsb)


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

average_table_co2 <- input_data %>%
  group_by(SAMPLE, treatment, CO2) %>%
  summarize(
    normalized_flux_avg = mean(normalized_flux, na.rm = TRUE))

average_table_co2$normalized_flux_avg <- average_table_co2$normalized_flux_avg * -1

# avg table for bacterial load

input_data <- read.table("absolute_abundance.txt",sep="\t", header=TRUE)

average_table_abs_abd <- input_data %>%
  group_by(SAMPLE, treatment, CO2) %>%
  summarize(
    absolute_abundance_avg = mean(quantification, na.rm = TRUE))



# left join tables

avg_table = average_table %>% left_join(average_table_shoot) %>% left_join(average_table_co2) %>% left_join(average_table_abs_abd)

#write table

write.table(avg_table, "avg_table.csv", sep=",", quote=F, col.names=T, row.names=F)

#min max normalization

min_max_normalize <- function(x) {
  return((x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))
}

# Columns to normalize
columns_to_normalize <- c("shoot_weight_avg", "root_weight_avg", "nod_number_avg", 
                          "nod_weight_avg", "root_shoot_avg", "shoot_p_root_avg", 
                          "chlorophyll_avg", "shoot_length_avg", 
                          "normalized_flux_avg", "absolute_abundance_avg")

# Create a new DataFrame with normalized data
normalized_avg_table <- avg_table

# Apply normalization
normalized_avg_table[columns_to_normalize] <- lapply(avg_table[columns_to_normalize], min_max_normalize)

# subset for treatment

normalized_avg_table_subset = normalized_avg_table %>% dplyr::filter(treatment %in% c("symbiont"))

# Set the row names
normalized_avg_table_subset <- as.data.frame(normalized_avg_table_subset)

normalized_avg_table_subset <- normalized_avg_table_subset[, !(names(normalized_avg_table_subset) %in% c("SAMPLE", "treatment"))]

rownames(normalized_avg_table_subset) <- normalized_avg_table_subset[, 1]

normalized_avg_table_subset <- normalized_avg_table_subset[, -1]

normalized_avg_table_subset <- normalized_avg_table_subset[, c("shoot_weight_avg", "shoot_length_avg", "chlorophyll_avg", "normalized_flux_avg", "nod_number_avg", "nod_weight_avg", "absolute_abundance_avg", "shoot_p_root_avg", "root_shoot_avg", "root_weight_avg" )]

normalized_avg_table_subset <- rbind(rep(1,10) , rep(0,10) , normalized_avg_table_subset)

custom_labels <- c("shoot_weight_avg" = "SW", 
                   "shoot_length_avg" = "SL", 
                   "chlorophyll_avg"= "CC", 
                   "normalized_flux_avg" = "CO2", 
                   "nod_number_avg" = "NN", 
                   "nod_weight_avg" = "WN", 
                   "absolute_abundance_avg" = "BAB", 
                   "shoot_p_root_avg" = "TPW", 
                   "root_shoot_avg" = "R-S R ", 
                   "root_weight_avg" = "RW")

colors_border <- adjustcolor(c("#800080"), alpha.f = 1)

colors_in <- c(
  adjustcolor("#800080", alpha.f = 0.9),
  adjustcolor("#800080", alpha.f = 0.4),
  adjustcolor("#800080", alpha.f = 0.2)
)

# Open PDF device
pdf("symbiont_spider.pdf", width = 10, height = 6)

# Extract the column names from your data
column_names <- colnames(normalized_avg_table_subset)

# Map the column names to custom labels
vlabels <- custom_labels[column_names]

radarchart(normalized_avg_table_subset, axistype=1, 
           # Custom polygon
           pcol=colors_border, pfcol=colors_in, plwd=2.5, plty=1,
           # Custom the grid
           cglcol="grey", cglty=1, axislabcol="black", caxislabels=seq(0,1,0.25), cglwd=0.8,
           # Custom labels
           vlcex=1.2, calcex=0.8, vlabels=vlabels
)
title(main="M. loti", cex.main=2)
legend(x=1.1, y=1.3, legend = paste(rownames(normalized_avg_table_subset[-c(1,2),])), 
       title = "CO2 (ppm)", # Add your legend title here
       bty = "n", pch=20, col=colors_in, text.col = "black", cex=1.2, pt.cex=3)

# Close the PDF device
dev.off()


"grey30"
"#FF4500" 
"#800080"
"#0000FF" 
"#FF69B4"
"#32CD32" 

"axenic" = "Axenic",
"AMF" = "AMF",
"symbiont" = "M. loti",
"SC_m_symbiont" = "SynCom",
"SC_p_symbiont" = "SynCom + M. loti",
"B_A_SC" = "SynCom + M. loti + AMF"
