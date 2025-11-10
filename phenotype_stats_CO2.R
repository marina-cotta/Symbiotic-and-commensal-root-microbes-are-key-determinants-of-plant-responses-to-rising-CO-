library("multcompView")
library("reshape2")


########## import and format data ############

input_data <- read.table("amf_colonization.txt",sep="\t", header=TRUE)

input_data = input_data[input_data$quantification < 10, ]

input_data <- na.omit(input_data)

#create unique values
unique_CO2_values <- unique(input_data$CO2)
columns <- c("shoot_weight", "root_weight", "root_shoot", "shoot_p_root", "chlorophyll")
columns <- c("shoot_length")
columns <- c("normalized_flux")
columns <- c("quantification")

# Loop over each unique CO2 value
for (co2_value in unique_CO2_values) {
  # Subset the data for the current CO2 value
  idx <- input_data$CO2 %in% c(co2_value)
  input_data_subset <- input_data[idx, ]
  
  # Loop over each column
  for (column in columns) {
    # Fit linear regression
    fit1 <- lm(as.formula(paste(column, "~ SAMPLE")), data=input_data_subset)
    hist(residuals(fit1))
    qq <- qqnorm(residuals(fit1))
    s.p.value <- shapiro.test(residuals(fit1))$p.value # Test for normality of residuals
    print(base::paste("p-value for normality of ", column, ": ", s.p.value))
    
    normality_p_value <- s.p.value
    normality_p_value <- as.data.frame(normality_p_value)
    write.table(normality_p_value, paste0(co2_value, "_", column, "_normality_p_value.csv"), sep=",", quote=F, col.names=F, row.names=F)
    
    if(s.p.value < 0.05) {
      # If the data are NOT normally distributed
      print(paste("The data for", column, "is NOT normally distributed"))
      
      kruskal.test(as.formula(paste(column, "~ SAMPLE")), data = input_data_subset)
      wilcox <- pairwise.wilcox.test(input_data_subset[[column]], input_data_subset$SAMPLE,
                                     p.adjust.method = "BH")
      wilcox$p.value
      a <- melt(wilcox$p.value)
      a.cc <- na.omit(a)
      a.pvals <- a.cc[,3]
      names(a.pvals) <- paste(a.cc[, 1], a.cc[, 2], sep="-")
      a.pvals
      multcompLetters(a.pvals)
      
      # Write table with p-values
      pvals <- as.data.frame(a.pvals)
      write.table(pvals, paste0(co2_value, "_", column, "_kk_pvals.csv"), sep=",", quote=F, col.names=F, row.names=T)
      
      # Write table with letters
      test <- multcompLetters(a.pvals)
      test2 <- as.data.frame(test$Letters)
      write.table(test2, paste0(co2_value, "_", column, "_kk_letters.csv"), sep=",", quote=F, col.names=F, row.names=T)
      
    } else {
      # If the data are normally distributed
      print(paste("The data for", column, "is normally distributed"))
      
      attach(input_data_subset)
      aov.result <- aov(as.formula(paste(column, "~ SAMPLE"))) 
      summary(aov.result)
      tukey <- TukeyHSD(aov.result)
      detach(input_data_subset)
      tukey$SAMPLE
      
      # Write table with p-values
      p_vals_anova <- as.data.frame(tukey$SAMPLE)
      p_vals_anova <- as.data.frame(p_vals_anova)
      p_vals_anova_2 <- p_vals_anova[c("p adj")]
      write.table(p_vals_anova_2, paste0(co2_value, "_", column, "_anova_pvals.csv"), sep=",", quote=F, col.names=F, row.names=T)
      
      # Make groups based on a given p-value threshold
      treatment_groups <- multcompLetters(tukey$SAMPLE[,"p adj"], threshold = 0.05, reversed = TRUE)
      treatment_groups$Letters
      write.table(treatment_groups$Letters, paste0(co2_value, "_", column, "_anova_letters.csv"), sep=",", quote=F, col.names=F, row.names=T)
    }
  }
}



#stats for nodules

idx <- input_data$nodules %in%
  c("TRUE")
input_data <- input_data[idx, ]


#create unique values
unique_CO2_values <- unique(input_data$CO2)
columns <- c("nod_number", "nod_weight", "nod_norm")

# Loop over each unique CO2 value
for (co2_value in unique_CO2_values) {
  # Subset the data for the current CO2 value
  idx <- input_data$CO2 %in% c(co2_value)
  input_data_subset <- input_data[idx, ]
  
  # Loop over each column
  for (column in columns) {
    # Fit linear regression
    fit1 <- lm(as.formula(paste(column, "~ SAMPLE")), data=input_data_subset)
    hist(residuals(fit1))
    qq <- qqnorm(residuals(fit1))
    s.p.value <- shapiro.test(residuals(fit1))$p.value # Test for normality of residuals
    print(base::paste("p-value for normality of ", column, ": ", s.p.value))
    
    normality_p_value <- s.p.value
    normality_p_value <- as.data.frame(normality_p_value)
    write.table(normality_p_value, paste0(co2_value, "_", column, "_normality_p_value.csv"), sep=",", quote=F, col.names=F, row.names=F)
    
    if(s.p.value < 0.05) {
      # If the data are NOT normally distributed
      print(paste("The data for", column, "is NOT normally distributed"))
      
      kruskal.test(as.formula(paste(column, "~ SAMPLE")), data = input_data_subset)
      wilcox <- pairwise.wilcox.test(input_data_subset[[column]], input_data_subset$SAMPLE,
                                     p.adjust.method = "BH")
      wilcox$p.value
      a <- melt(wilcox$p.value)
      a.cc <- na.omit(a)
      a.pvals <- a.cc[,3]
      names(a.pvals) <- paste(a.cc[, 1], a.cc[, 2], sep="-")
      a.pvals
      multcompLetters(a.pvals)
      
      # Write table with p-values
      pvals <- as.data.frame(a.pvals)
      write.table(pvals, paste0(co2_value, "_", column, "_kk_pvals.csv"), sep=",", quote=F, col.names=F, row.names=T)
      
      # Write table with letters
      test <- multcompLetters(a.pvals)
      test2 <- as.data.frame(test$Letters)
      write.table(test2, paste0(co2_value, "_", column, "_kk_letters.csv"), sep=",", quote=F, col.names=F, row.names=T)
      
    } else {
      # If the data are normally distributed
      print(paste("The data for", column, "is normally distributed"))
      
      attach(input_data_subset)
      aov.result <- aov(as.formula(paste(column, "~ SAMPLE"))) 
      summary(aov.result)
      tukey <- TukeyHSD(aov.result)
      detach(input_data_subset)
      tukey$SAMPLE
      
      # Write table with p-values
      p_vals_anova <- as.data.frame(tukey$SAMPLE)
      p_vals_anova <- as.data.frame(p_vals_anova)
      p_vals_anova_2 <- p_vals_anova[c("p adj")]
      write.table(p_vals_anova_2, paste0(co2_value, "_", column, "_anova_pvals.csv"), sep=",", quote=F, col.names=F, row.names=T)
      
      # Make groups based on a given p-value threshold
      treatment_groups <- multcompLetters(tukey$SAMPLE[,"p adj"], threshold = 0.05, reversed = TRUE)
      treatment_groups$Letters
      write.table(treatment_groups$Letters, paste0(co2_value, "_", column, "_anova_letters.csv"), sep=",", quote=F, col.names=F, row.names=T)
    }
  }
}
