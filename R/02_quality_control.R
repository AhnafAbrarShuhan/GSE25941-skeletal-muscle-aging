#This tells us how variable the probes are across the 36 samples
probe_var <- apply(exprs(eset_log2), 1, var)

summary(probe_var)

quantile(probe_var,
         probs = c(0, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 1))

top_var <- order(probe_var, decreasing = TRUE)[1:5000]

length(top_var) # top_var gives row numbers for genes

exprs_pca <- exprs(eset_log2)[top_var, ]

dim(exprs_pca)

pca <- prcomp(
  t(exprs_pca),
  center = TRUE,
  scale. = FALSE
)
summary(pca)

pca_df <- data.frame(
  Sample = rownames(pca$x), # pca$x The PC coordinates for each of 36 samples
                            # Sample = rownames(pca$x): Pulls the sample IDs
                            # (like GSM637513) from the row names of pca$x,
                            # which is the matrix holding the principal
                            # component scores for every sample.
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  Age = pheno[rownames(pca$x), "age:ch1"],
  Sex = pheno[rownames(pca$x), "gender:ch1"]
)

head(pca_df)



# Figure 1: PCA
p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Age, shape = Sex)) +
  geom_point(size = 3) +
  labs(
    title = "PCA of Skeletal Muscle Expression",
    x = paste0("PC1 (", round(summary(pca)$importance[2,1] * 100, 1), "%)"), #*
    y = paste0("PC2 (", round(summary(pca)$importance[2,2] * 100, 1), "%)")
  ) +
  theme_classic()

print(p_pca)


#*   summary(pca)$importance Calling summary(pca) creates a summary table
#    (importance) where rows are metrics and columns are PCs (PC1, PC2, PC3, ...):
#    Row 1: Standard deviationRow 2: Proportion of Variance (stored as a decimal
#    between 0 and 1, e.g., 0.1842)Row 3: Cumulative Proportion[2, 1]Grabs row 2
#    (Proportion of Variance) and column 1 (PC1). For the y-axis line right
#    below it, [2, 2] grabs row 2, column 2 (PC2).* 100 and round(..., 1)Converts
#    the decimal proportion into a percentage and rounds it to 1 decimal place
#    (e.g., 0.1842 * 100 $\rightarrow$ 18.42 $\rightarrow$ 18.4).paste0("PC1
#    (", ..., "%)")Glues those pieces together with no extra spaces
#    (paste0 is like paste(..., sep = "")) to produce the final label string: "PC1 (18.4%)".

table(pca_df$Age, pca_df$Sex)
