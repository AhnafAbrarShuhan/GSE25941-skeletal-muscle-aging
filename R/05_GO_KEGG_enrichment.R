#===========================================================
# Gene Ontology (GO) enrichment analysis
#===========================================================



# analyzing genes higher in Old
go_old <- enrichGO(
  gene = old_gene_ids,
  universe = universe_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)

# analyzing genes higher in Young
go_young <- enrichGO(
  gene = young_gene_ids,
  universe = universe_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)

go_old_df <- as.data.frame(go_old)

go_young_df <- as.data.frame(go_young)


dim(go_old_df)

dim(go_young_df)

head(go_old_df, 10)
head(go_young_df, 10)



go_old_check <- enrichGO(
  gene = old_gene_ids,
  universe = universe_entrez,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500,
  readable = TRUE
)

go_old_check_df <- as.data.frame(go_old_check)
dim(go_old_check_df)



head(
  go_old_check_df[
    order(go_old_check_df$p.adjust),
  ],
  10
)
min(go_old_check_df$p.adjust, na.rm = TRUE)


dotplot(
  go_young,
  showCategory = 15,
  title = "GO Biological Process - Higher in Young"
)

# semantic similarity
go_young_simple <- simplify(
  go_young,
  cutoff = 0.7,
  by = "p.adjust",
  select_fun = min,
  measure = "Wang"
)
go_young_simple_df <- as.data.frame(
  go_young_simple
)
dim(go_young_simple_df)
head(
  go_young_simple_df[, c(
    "Description",
    "GeneRatio",
    "Count",
    "p.adjust"
  )],
  15
)


# Figure 3: Simplified Young GO dot plot
p_go_young <- dotplot(
  go_young_simple,
  showCategory = 18,
  title = "GO Biological Process (simplified) - Higher in Young"
)
print(p_go_young)


# Figure 4 old GO dot plot

p_go_old <- NULL
if (nrow(go_old_df) > 0) {
  p_go_old <- dotplot(go_old, showCategory = 15,
                      title = "GO Biological Process - Higher in Old")
  print(p_go_old)
} else {
  message("No significant GO terms for the older list: Figure 4 skipped.")
}



# investigating the genes behind these pathways

# 1. The four GO terms to look at
ids <- c("GO:0015980", "GO:0006119", "GO:0007005", "GO:0006090")

# 2. Taking them from the FULL table, not the simplified one
selected_go <- go_young_df[
  go_young_df$ID %in% ids,
  c("ID", "Description", "GeneRatio", "Count", "p.adjust", "geneID")
]

selected_go 

# 3. Counting how often each gene appears in these terms
gene_lists <- strsplit(selected_go$geneID, "/")
names(gene_lists) <- selected_go$Description

all_go_genes <- unlist(gene_lists)
gene_frequency <- sort(table(all_go_genes), decreasing = TRUE)
head(gene_frequency, 20)



#================================================
# Performing KEGG enrichment
#================================================

# running KEGG for genes higher in Young
kegg_young <- enrichKEGG(
  gene = young_gene_ids,
  organism = "hsa",
  keyType = "ncbi-geneid",
  universe = universe_entrez,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  minGSSize = 10,
  maxGSSize = 500
)

# running KEGG for genes higher in Old
kegg_old <- enrichKEGG(
  gene = old_gene_ids,
  organism = "hsa",  # "hsa" represents Homo sapiens
  keyType = "ncbi-geneid",
  universe = universe_entrez,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2,
  minGSSize = 10,
  maxGSSize = 500
)

kegg_young_df <- as.data.frame(kegg_young)




kegg_old_df <- as.data.frame(kegg_old)

dim(kegg_young_df)

dim(kegg_old_df)

head(kegg_young_df, 10)

head(kegg_old_df, 10)


# Investigating Old-associated KEGG pathways

kegg_old_check <- enrichKEGG(
  gene = old_gene_ids,
  organism = "hsa",
  keyType = "ncbi-geneid",
  universe = universe_entrez,
  pAdjustMethod = "BH",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  minGSSize = 10,
  maxGSSize = 500
)

kegg_old_check_df <- as.data.frame(kegg_old_check)


dim(kegg_old_check_df)
head(
  kegg_old_check_df[
    order(kegg_old_check_df$p.adjust),
  ],
  10
)
min(kegg_old_check_df$p.adjust, na.rm = TRUE)

# Visualizing KEGG enrichment

# Figure 5: Young KEGG dot plot
p_kegg_young <- dotplot(
  kegg_young,
  showCategory = 15,
  title = "KEGG Pathway Enrichment - Higher in Young"
)

print(p_kegg_young)

# Figure 6: Old KEGG dot plot

p_kegg_old <- NULL
if (nrow(kegg_old_df) > 0) {
  p_kegg_old <- dotplot(kegg_old, showCategory = 15,
                        title = "KEGG Pathway Enrichment - Higher in Old")
  print(p_kegg_old)
} else {
  message("No significant KEGG terms for the older list: Figure 6 skipped.")
}
