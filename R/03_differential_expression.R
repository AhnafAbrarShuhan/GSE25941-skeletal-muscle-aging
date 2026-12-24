pheno$Age <- factor(
  pheno$`age:ch1`,
  levels = c("Young", "Old")
)

pheno$Sex <- factor(
  pheno$`gender:ch1`,
  levels = c("Female", "Male")
)


table(pheno$Age)
table(pheno$Sex)
table(pheno$Age, pheno$Sex)

design <- model.matrix(~ Age + Sex, data = pheno)

design


fit <- lmFit(exprs(eset_log2), design)
fit <- eBayes(fit, trend = TRUE)
results <- topTable(
  fit,
  coef = "AgeOld",
  number = Inf,
  adjust.method = "BH"
)
head(results)
dim(results)

sum(results$adj.P.Val < 0.05)
sum(results$adj.P.Val < 0.05 & results$logFC > 0)
sum(results$adj.P.Val < 0.05 & results$logFC < 0)


hist(
  results$logFC,
  breaks = 100,
  main = "Distribution of Age-Associated Effect Sizes",
  xlab = "log2 Fold Change (Old vs Young)"
)
summary(results$logFC)
quantile(
  abs(results$logFC),
  probs = c(0.5, 0.9, 0.95, 0.99, 1)
)


# a significant-probe table

sig_fdr <- results[results$adj.P.Val < 0.05, ]

dim(sig_fdr)

# At least 1.41-fold difference
sum(abs(sig_fdr$logFC) >= 0.5)

# At least 2-fold difference
sum(abs(sig_fdr$logFC) >= 1)

# Higher in Old, at least 2-fold
sum(sig_fdr$logFC >= 1)

# Lower in Old, at least 2-fold
sum(sig_fdr$logFC <= -1)




# volcano plot

volcano_df <- results

volcano_df$negLog10FDR <-
  -log10(volcano_df$adj.P.Val)


volcano_df$Category <- "Not significant"

sig <- volcano_df$adj.P.Val < 0.05

volcano_df$Category[
  sig
] <- "Significant, smaller effect"

volcano_df$Category[
  sig & volcano_df$logFC >= 1
] <- "Higher in Old"

volcano_df$Category[
  sig & volcano_df$logFC <= -1
] <- "Lower in Old"



# Figure 2: Volcano plot
p_volcano <- ggplot(volcano_df,
                    aes(x = logFC,
                        y = negLog10FDR,
                        color = Category)) +

  geom_point(alpha = 0.6, size = 1) +

  geom_vline(
    xintercept = c(-1, 1),
    linetype = "dashed"
  ) +

  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +

  labs(
    title = "Differential Expression: Old vs Young",
    x = "log2 Fold Change (Old vs Young)",
    y = "-log10 Adjusted P-value",
    color = "Expression category"
  ) +

  theme_classic()
print(p_volcano)
