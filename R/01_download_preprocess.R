# Project: Human Skeletal Muscle Aging
# GEO dataset: GSE25941
# Comparison: Young vs Old
# Platform: GPL570



gse <- getGEO("GSE25941", GSEMatrix = TRUE, getGPL = FALSE, destdir = data_dir)
class(gse)
length(gse)
eset <- gse[[1]]
# GSM637546: labelled male, but XIST and Y-gene expression indicate female
eset <- eset[, colnames(eset) != "GSM637546"]
class(eset)
dim(exprs(eset))
head(pData(eset))
head(fData(eset))
head(exprs(eset))
summary(exprs(eset)[,1])
pheno <- pData(eset)
table(pheno$`age:ch1`)
table(pheno$`gender:ch1`)
table(pheno$`age:ch1`, pheno$`gender:ch1`)




hist(exprs(eset)[,1],
     main = "Expression distribution - Sample 1",
     xlab = "Expression intensity")


hist(log2(exprs(eset)[,1]),
     main = "Log2
     -transformed expression distribution
     - Sample 1",
     xlab = "log2(Expression)")


boxplot(exprs(eset),
        main = "Expression distribution across all samples",
        xlab = "Samples",
        ylab = "Expression intensity",
        las = 2)

boxplot(log2(exprs(eset)),
        main = "Log2 expression distribution across all samples",
        xlab = "Samples",
        ylab = "log2(Expression)",
        las = 2)


# Low-expression filter (on the values BEFORE log2):
# keep probe sets with a mean MAS 5 signal of at least 500 in either age group
expr_raw <- exprs(eset)
age_group <- pheno$`age:ch1`
stopifnot(all(age_group %in% c("Young", "Old")))

keep <- rowMeans(expr_raw[, age_group == "Young"]) >= 500 |
        rowMeans(expr_raw[, age_group == "Old"]) >= 500
table(keep)   # TRUE = probe sets kept

# Filtered copy of the ExpressionSet, then log2 transformation
eset_log2 <- eset[keep, ]
exprs(eset_log2) <- log2(expr_raw[keep, ])
dim(eset_log2)

# Check for a shift between age groups after filtering
boxplot(exprs(eset_log2),
        col = ifelse(age_group == "Old", "salmon", "turquoise"),
        main = "Filtered log2 expression (salmon = Old)",
        ylab = "log2(Expression)",
        las = 2)
tapply(apply(exprs(eset_log2), 2, median), age_group, summary)

# METADATA
pheno <- pData(eset_log2)

# Save the filtered log2 boxplot
png(file.path(figure_dir, "Supp_Boxplot.png"), width = 2400, height = 1400, res = 250)
boxplot(exprs(eset_log2),
        col = ifelse(age_group == "Old", "salmon", "turquoise"),
        las = 2, cex.axis = 0.6, ylab = "log2 expression")
dev.off()
