# Not sure what number script yet, still finalizing and will update later

# Purpose: Run Fisher's exact test on ML features

# Load ML ready dataset
library(data.table)
ml_data <- fread("/pl/active/jravilab/BRaVE/cyano_fishers/cyano_mlReady_data.csv")
# This ML ready data was generated from Evan's basic_ML.R script

# Load necessary libraries
library(dplyr)

# Initialize a results data frame to store Fisher's test results
results <- data.frame(
  Gene = character(),
  P_Value = numeric(),
  Odds_Ratio = numeric(),
  stringsAsFactors = FALSE
)

# Loop through each gene column (excluding Genome and Ecotype)
for (gene in colnames(ml_data)[2:(ncol(ml_data) - 1)]) {
  # Create a contingency table for the gene and Ecotype
  contingency_table <- table(ml_data[[gene]], ml_data$Ecotype)
  
  # Perform Fisher's exact test
  fisher_test <- fisher.test(contingency_table)
  
  # Store the results
  results <- rbind(results, data.frame(
    Gene = gene,
    P_Value = fisher_test$p.value,
    Odds_Ratio = fisher_test$estimate
  ))
}

# Adjust p-values for multiple testing using the Benjamini-Hochberg method
results$Adjusted_P_Value <- p.adjust(results$P_Value, method = "BH")

# Filter for significant results (e.g., adjusted p-value < 0.05)
significant_results <- results %>% filter(Adjusted_P_Value < 0.05)

# View the significant results
print(significant_results)

# Since it looks like the rownames are messed up, fix it with Gene column
# Set the Gene column as row names
rownames(results) <- results$Gene

# Remove the Gene column from the data frame
results <- results[, -1]

# View the updated results table
print(results)

# Save the updated results table to a CSV file
write.csv(results, "/pl/active/jravilab/BRaVE/cyano_fishers/fisher_test_results.csv", row.names = TRUE)
