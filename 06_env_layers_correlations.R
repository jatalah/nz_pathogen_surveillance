library(raster)
library(corrplot)

# Extract cell values from all layers
layer_vals <- getValues(climate_layers)

# Remove rows with any NA values (optional but recommended)
layer_vals_clean <- na.omit(layer_vals)

# Compute correlation matrix
cor_matrix <- cor(layer_vals_clean)

# View as a nicely formatted table or plot
print(round(cor_matrix, 2))
corrplot(cor_matrix, method = "circle", type = "upper", tl.cex = 0.8)

# Identify pairs with high correlation
high_corr_pairs <- which(abs(cor_matrix) > 0.7 & abs(cor_matrix) < 1, arr.ind = TRUE)

# Extract names and correlation values
high_corr_df <- data.frame(
  var1 = rownames(cor_matrix)[high_corr_pairs[,1]],
  var2 = colnames(cor_matrix)[high_corr_pairs[,2]],
  correlation = cor_matrix[high_corr_pairs]
)

# Remove duplicates (e.g. var1 vs var2 and var2 vs var1)
high_corr_df <- high_corr_df[!duplicated(t(apply(high_corr_df[1:2], 1, sort))), ]

# View
print(high_corr_df)
