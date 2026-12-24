
#============================================
# Introducing GSEA
#============================================



#============================================
# 1. Preparing gene-level expression data
#============================================


# Using the FILTERED log2 expression matrix from script 01

expr_mat <- Biobase::exprs(eset_log2)

stopifnot(all(is.finite(expr_mat)))

dim(expr_mat)


# Matching probes to Entrez IDs

probe_idx <- match(
  rownames(expr_mat),
  gpl_annot$ID
)

# Checking probe matching

if (anyNA(probe_idx)) {
  stop("Some expression probes could not be matched to GPL570.")
}

# Extracting Entrez Gene IDs from GPL570 annotation table, 
# converting them into character strings, 
# Removing unnecessary whitespace, and storing them in probe_entrez
probe_entrez <- trimws(
  as.character(gpl_annot$ENTREZ_GENE_ID[probe_idx])
)


# Keeping only probes with one Entrez ID

keep <- !is.na(probe_entrez) &
  probe_entrez != "" &
  !grepl("///", probe_entrez, fixed = TRUE)


# Collapsing probes to genes
# This creates the collapsed gene-level expression matrix

expr_gene <- limma::avereps(
  expr_mat[keep, , drop = FALSE],
  ID = probe_entrez[keep]
)

dim(expr_gene)

head(rownames(expr_gene))


# Checking gene IDs

anyDuplicated(rownames(expr_gene))


# Checking sample alignment

if (!all(rownames(design) %in% colnames(expr_gene))) {
  stop("Some samples in design are missing from expr_gene.")
}

expr_gene <- expr_gene[
  ,
  rownames(design),
  drop = FALSE
]

identical(
  colnames(expr_gene),
  rownames(design)
)


#============================================
# 2. Refitting limma at gene level
#============================================

fit_gene <- lmFit(expr_gene, design)

fit_gene <- eBayes(fit_gene, trend = TRUE)


gene_results <- topTable(
  fit_gene,
  coef = "AgeOld",
  number = Inf
)

dim(gene_results)


#============================================
# 3. Preparing the ranked gene list
#============================================

gene_rank <- fit_gene$t[, "AgeOld"]

names(gene_rank) <- rownames(expr_gene)

# Removing any non-finite statistics

gene_rank <- gene_rank[
  is.finite(gene_rank) &
    !is.na(names(gene_rank))
]

# Ranking from highest to lowest

gene_rank <- sort(
  gene_rank,
  decreasing = TRUE
)


# Checking ranked gene list

length(gene_rank)

head(gene_rank, 10)

tail(gene_rank, 10)

anyDuplicated(names(gene_rank))

sum(duplicated(unname(gene_rank)))


# Positive statistic = higher in Old
# Negative statistic = higher in Young


#============================================
# 4. GSEA for GO Biological Process
#============================================

set.seed(12345)

gsea_go <- gseGO(
  geneList = gene_rank,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  minGSSize = 10,
  maxGSSize = 500,
  eps = 0,
  pvalueCutoff = 0.05,
  pAdjustMethod = "BH",
  verbose = FALSE,
  seed = TRUE
)


# Converting results into a data frame

gsea_go_df <- as.data.frame(gsea_go)

if (nrow(gsea_go_df) == 0) {
  stop("No GO GSEA terms were returned. Check gene IDs and parameters.")
}





dim(gsea_go_df)


# Inspecting the top 15 pathways

head(
  gsea_go_df[
    order(gsea_go_df$p.adjust),
    c(
      "ID",
      "Description",
      "setSize",
      "enrichmentScore",
      "NES",
      "pvalue",
      "p.adjust",
      "core_enrichment"
    )
  ],
  15
)


#============================================
# 5. Reducing redundant GO terms
#============================================

# Preserving the original GSEA object
# Creating a simplified version for visualization

gsea_go_simple <- simplify(
  gsea_go,
  cutoff = 0.7,
  by = "p.adjust",
  select_fun = min,
  measure = "Wang"
)

gsea_go_simple_df <- as.data.frame(gsea_go_simple)


dim(gsea_go_simple_df)



#============================================
# Figure 5: GO GSEA dot plot
#============================================

# Selecting the 20 most significant non-redundant terms

gsea_plot_df <- gsea_go_simple_df[
  order(gsea_go_simple_df$p.adjust),
]

gsea_plot_df <- head(gsea_plot_df, 20)


# Counting leading-edge genes

gsea_plot_df$LeadingEdgeCount <- vapply(
  strsplit(
    as.character(gsea_plot_df$core_enrichment),
    "/",
    fixed = TRUE
  ),
  length,
  integer(1)
)


# Transforming adjusted P-values

gsea_plot_df$negLog10FDR <- -log10(
  pmax(
    gsea_plot_df$p.adjust,
    .Machine$double.xmin
  )
)


# Preparing pathway labels

gsea_plot_df$TermLabel <- make.unique(
  as.character(gsea_plot_df$Description)
)

gsea_plot_df$TermLabel <- factor(
  gsea_plot_df$TermLabel,
  levels = rev(gsea_plot_df$TermLabel)
)


# Creating the improved GSEA plot
# X-axis = NES (direction of enrichment)
# Dot size = leading-edge gene count
# Colour = -log10 adjusted P-value

p_gsea_dot <- ggplot(
  gsea_plot_df,
  aes(
    x = NES,
    y = TermLabel,
    size = LeadingEdgeCount,
    color = negLog10FDR
  )
) +

  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "grey40"
  ) +

  geom_point(alpha = 0.85) +

  scale_color_gradient(
    low = "steelblue",
    high = "firebrick",
    name = "-log10 FDR"
  ) +

  scale_size_area(
    max_size = 9,
    name = "Leading-edge genes"
  ) +

  labs(
    title = "GO GSEA: Biological Processes Associated with Skeletal Muscle Aging",
    x = "Normalized Enrichment Score (NES)",
    y = "Biological Process"
  ) +

  theme_classic() +

  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.y = element_text(size = 9)
  )


print(p_gsea_dot)




#============================================
# 6. Counting pathways enriched in each direction
#============================================

# All returned GO terms

sum(gsea_go_df$NES > 0, na.rm = TRUE)

sum(gsea_go_df$NES < 0, na.rm = TRUE)


# Extracting the positively enriched pathways

gsea_old_terms <- gsea_go_df[
  gsea_go_df$NES > 0,
]

gsea_old_terms <- gsea_old_terms[
  order(gsea_old_terms$p.adjust),
]


head(
  gsea_old_terms[, c(
    "Description",
    "setSize",
    "NES",
    "p.adjust"
  )],
  15
)


# Extracting the negatively enriched pathways

gsea_young_terms <- gsea_go_df[
  gsea_go_df$NES < 0,
]

gsea_young_terms <- gsea_young_terms[
  order(gsea_young_terms$p.adjust),
]


head(
  gsea_young_terms[, c(
    "Description",
    "setSize",
    "NES",
    "p.adjust"
  )],
  15
)


#============================================
# 7. Figure 8: OXPHOS GSEA running enrichment curve
#============================================
s <- gsea_go_simple_df[order(gsea_go_simple_df$p.adjust), ]
show_terms <- c(head(s$ID[s$NES < 0], 2),   # higher in young
                head(s$ID[s$NES > 0], 2))   # higher in old
s[s$ID %in% show_terms, c("Description", "NES", "p.adjust")]


g <- gseaplot2(gsea_go, geneSetID = show_terms,
               title = "GSEA: top biological processes")
g[[1]] <- g[[1]] + theme(legend.position = "top",
                         legend.direction = "vertical")
p_oxphos <- ggplotify::as.ggplot(g)
print(p_oxphos)


#============================================
# 8. Counting statistically significant GSEA terms
#============================================

# Retaining pathways with FDR < 0.05

gsea_go_sig <- gsea_go_df[
  gsea_go_df$p.adjust < 0.05,
]

dim(gsea_go_sig)


# Counting significant terms in each direction

sum(gsea_go_sig$NES > 0, na.rm = TRUE)

sum(gsea_go_sig$NES < 0, na.rm = TRUE)


# Inspecting the strongest Old-associated terms

gsea_old_sig <- gsea_go_sig[
  gsea_go_sig$NES > 0,
]

gsea_old_sig <- gsea_old_sig[
  order(gsea_old_sig$p.adjust),
]


head(
  gsea_old_sig[, c(
    "Description",
    "NES",
    "p.adjust",
    "core_enrichment"
  )],
  10
)


# Inspecting the strongest Young-associated terms

gsea_young_sig <- gsea_go_sig[
  gsea_go_sig$NES < 0,
]

gsea_young_sig <- gsea_young_sig[
  order(gsea_young_sig$p.adjust),
]


head(
  gsea_young_sig[, c(
    "Description",
    "NES",
    "p.adjust",
    "core_enrichment"
  )],
  10
)
# Rank of specific go terms
pos <- gsea_go_df[gsea_go_df$NES > 0, ]
pos <- pos[order(pos$p.adjust), ]
pos$rank <- seq_len(nrow(pos))
pos[pos$ID %in% c("GO:0000398", "GO:0002694"),
    c("rank", "Description", "p.adjust")]

#============================================
# 9. Investigating leading-edge genes
#============================================

# Investigating whether these genes are associated with
# immune-cell recruitment, cytokine signaling,
# splicing or mitochondrial energy production.


# Selecting GO terms for investigation

target_go_terms <- c(
  Immune = "GO:0002694",
  Splicing = "GO:0000398",
  Oxidative_Phosphorylation = "GO:0006119"
)


# Checking whether these GO terms are in the GSEA results

target_term_check <- data.frame(
  Term = names(target_go_terms),
  ID = unname(target_go_terms),
  Found = unname(target_go_terms) %in% gsea_go_df$ID,
  NES = NA_real_,
  p.adjust = NA_real_
)


for (i in seq_along(target_go_terms)) {

  term_id <- target_go_terms[i]

  term_row <- which(gsea_go_df$ID == term_id)

  if (length(term_row) == 1L) {

    target_term_check$NES[i] <- gsea_go_df$NES[term_row]

    target_term_check$p.adjust[i] <-
      gsea_go_df$p.adjust[term_row]

  }

}


target_term_check


#============================================
# 10. Extracting leading-edge genes
#============================================

get_core_genes <- function(go_id) {

  core <- gsea_go_df$core_enrichment[
    gsea_go_df$ID == go_id
  ]

  if (length(core) != 1L) {

    warning(
      "GO term not found exactly once: ",
      go_id
    )

    return(character(0))

  }

  if (is.na(core) || !nzchar(core)) {

    warning(
      "No leading-edge genes available for: ",
      go_id
    )

    return(character(0))

  }

  # Warning if the term is not FDR significant

  term_fdr <- gsea_go_df$p.adjust[
    gsea_go_df$ID == go_id
  ]

  if (term_fdr >= 0.05) {

    warning(
      "This GO term is not significant at FDR < 0.05: ",
      go_id
    )

  }

  ids <- strsplit(
    core,
    "/",
    fixed = TRUE
  )[[1]]

  unique(ids)

}


# Extracting the three leading-edge gene sets

immune_core <- get_core_genes("GO:0002694")

splicing_core <- get_core_genes("GO:0000398")

oxphos_core <- get_core_genes("GO:0006119")


# Counting leading-edge genes

length(immune_core)

length(splicing_core)

length(oxphos_core)


#============================================
# 11. Converting Entrez IDs into gene symbols
#============================================

# Creating a helper function to handle empty gene lists

convert_to_symbols <- function(ids) {

  ids <- unique(as.character(ids))

  if (length(ids) == 0) {

    return(
      data.frame(
        ENTREZID = character(0),
        SYMBOL = character(0)
      )
    )

  }

  bitr(
    ids,
    fromType = "ENTREZID",
    toType = "SYMBOL",
    OrgDb = org.Hs.eg.db
  )

}


# Converting each gene set

immune_symbols <- convert_to_symbols(immune_core)

splicing_symbols <- convert_to_symbols(splicing_core)

oxphos_symbols <- convert_to_symbols(oxphos_core)


# Inspecting gene symbols

head(immune_symbols, 20)

head(splicing_symbols, 20)

head(oxphos_symbols, 20)





#============================================
# 12. Identifying genes shared between pathways
#============================================

# Comparing Entrez IDs first (more reliable)

# Overlap between immune and splicing genes

intersect(
  immune_core,
  splicing_core
)


# Overlap between immune and oxidative phosphorylation

intersect(
  immune_core,
  oxphos_core
)


# Overlap between splicing and oxidative phosphorylation

intersect(
  splicing_core,
  oxphos_core
)


# Counting shared Entrez IDs

length(intersect(
  immune_core,
  splicing_core
))

length(intersect(
  immune_core,
  oxphos_core
))

length(intersect(
  splicing_core,
  oxphos_core
))


# Comparing gene symbols

intersect(
  immune_symbols$SYMBOL,
  splicing_symbols$SYMBOL
)

intersect(
  immune_symbols$SYMBOL,
  oxphos_symbols$SYMBOL
)

intersect(
  splicing_symbols$SYMBOL,
  oxphos_symbols$SYMBOL
)


#============================================
# 13. Extracting differential-expression statistics
#============================================

dim(gene_results)

colnames(gene_results)

head(rownames(gene_results), 10)

head(gene_results, 5)


# Adding Entrez IDs to gene-level results

gene_results$ENTREZID <- rownames(gene_results)

gene_results$ENTREZID <- as.character(
  gene_results$ENTREZID
)

head(gene_results)


#============================================
# 14. Checking leading-edge gene coverage
#============================================

c(
  Immune = sum(
    immune_core %in% gene_results$ENTREZID
  ),

  Splicing = sum(
    splicing_core %in% gene_results$ENTREZID
  ),

  Oxidative_Phosphorylation = sum(
    oxphos_core %in% gene_results$ENTREZID
  )
)


#============================================
# 15. Extracting differential-expression
#     statistics for leading-edge genes
#============================================

# Defining the direction of expression

classify_direction <- function(logFC) {

  ifelse(
    logFC > 0,
    "Higher in Old",

    ifelse(
      logFC < 0,
      "Higher in Young",
      "No difference"
    )
  )

}


# Creating a helper function for leading-edge DEG tables

extract_core_deg <- function(core_ids, gene_results) {

  if (length(core_ids) == 0) {

    return(
      gene_results[0, , drop = FALSE]
    )

  }

  deg <- gene_results[
    gene_results$ENTREZID %in% core_ids,
    ,
    drop = FALSE
  ]

  deg <- deg[
    order(deg$adj.P.Val),
    ,
    drop = FALSE
  ]

  deg$Direction <- classify_direction(deg$logFC)

  deg

}


# Immune genes

immune_deg <- extract_core_deg(
  immune_core,
  gene_results
)





# Oxidative phosphorylation genes

oxphos_deg <- extract_core_deg(
  oxphos_core,
  gene_results
)



# Splicing genes

splicing_deg <- extract_core_deg(
  splicing_core,
  gene_results
)




#============================================
# 16. Checking direction of leading-edge genes
#============================================


# Immune genes

table(
  immune_deg$Direction
)


# Oxidative phosphorylation genes

table(
  oxphos_deg$Direction
)


# Splicing genes

table(
  splicing_deg$Direction
)


#============================================
# 17. Counting individually significant
#     leading-edge genes
#============================================

# Immune genes

sum(
  immune_deg$adj.P.Val < 0.05,
  na.rm = TRUE
)


# Oxidative phosphorylation genes

sum(
  oxphos_deg$adj.P.Val < 0.05,
  na.rm = TRUE
)


# Splicing genes

sum(
  splicing_deg$adj.P.Val < 0.05,
  na.rm = TRUE
)


# Figure 9 Heatmap
top_ids <- head(gene_results$ENTREZID[order(gene_results$adj.P.Val)], 30)
z <- t(scale(t(expr_gene[top_ids, ])))

sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = top_ids,
                             column = "SYMBOL", keytype = "ENTREZID")
rownames(z) <- make.unique(unname(ifelse(is.na(sym), top_ids, sym)))

heat_df <- as.data.frame(as.table(z))
names(heat_df) <- c("Gene", "Sample", "Z")
heat_df$Age <- pheno[as.character(heat_df$Sample), "Age"]

p_heat <- ggplot(heat_df, aes(Sample, Gene, fill = Z)) +
  geom_tile() +
  facet_grid(~ Age, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick") +
  labs(title = "Top 30 age-associated genes", fill = "Row z-score") +
  theme_minimal() +
  theme(axis.text.x = element_blank())


