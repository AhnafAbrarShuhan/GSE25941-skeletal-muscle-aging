# ============================================================
# EXPORT RESULTS
# ============================================================


# ============================================================
# SECTION: EXPORTING FINAL RESULTS
# ============================================================


# 1. Differential expression
# ------------------------------------------------------------

write.csv(
  annotated_results,
  file.path(table_dir, "All_Probe_Level_DE_Results.csv"),
  row.names = FALSE
)

write.csv(
  top_sig,
  file.path(table_dir, "Significant_DE_Probe_Level.csv"),
  row.names = FALSE
)


# 2. GO and KEGG over-representation analysis
# ------------------------------------------------------------

write.csv(
  go_young_df,
  file.path(table_dir, "GO_Young_Enrichment.csv"),
  row.names = FALSE
)


write.csv(
  kegg_young_df,
  file.path(table_dir, "KEGG_Young_Enrichment.csv"),
  row.names = FALSE
)


write.csv(go_old_df,
          file.path(table_dir, "GO_Old_Enrichment.csv"),
          row.names = FALSE)

write.csv(kegg_old_df,
          file.path(table_dir, "KEGG_Old_Enrichment.csv"),
          row.names = FALSE)



# 3. Gene Set Enrichment Analysis
# ------------------------------------------------------------

write.csv(
  gsea_go_df,
  file.path(table_dir, "GO_GSEA_Results.csv"),
  row.names = FALSE
)

write.csv(
  gsea_go_simple_df,
  file.path(table_dir, "GO_GSEA_Simplified.csv"),
  row.names = FALSE
)


# 4. Leading-edge gene annotations
# ------------------------------------------------------------

write.csv(
  immune_symbols,
  file.path(table_dir, "Immune_Leading_Edge_Symbols.csv"),
  row.names = FALSE
)

write.csv(
  splicing_symbols,
  file.path(table_dir, "Splicing_Leading_Edge_Symbols.csv"),
  row.names = FALSE
)

write.csv(
  oxphos_symbols,
  file.path(table_dir, "OXPHOS_Leading_Edge_Symbols.csv"),
  row.names = FALSE
)
#============================================
# 4. Saving the complete gene-level results
#============================================

gene_results$SYMBOL <- mapIds(org.Hs.eg.db, keys = gene_results$ENTREZID,
                              column = "SYMBOL", keytype = "ENTREZID")

write.csv(
  gene_results,
  file.path(table_dir, "Gene_Level_Limma_Results.csv"),
  row.names = FALSE
)




ggsave(file.path(figure_dir, "Figure_1_PCA.png"), plot = p_pca, width = 7,
       height = 5, dpi = 300)

ggsave(file.path(figure_dir, "Figure_2_Volcano.png"), plot = p_volcano,
       width = 7, height = 5, dpi = 300)

ggsave(file.path(figure_dir, "Figure_3_GO_Young.png"), plot = p_go_young,
       width = 8, height = 8, dpi = 300)


if (!is.null(p_go_old)) {
  ggsave(file.path(figure_dir, "Figure_4_GO_Old.png"), plot = p_go_old,
         width = 8, height = 4, dpi = 300)
} else {
  unlink(file.path(figure_dir, "Figure_4_GO_Old.png"))  # remove the figure from the old run
}

ggsave(file.path(figure_dir, "Figure_5_KEGG_Young.png"), plot = p_kegg_young,
       width = 8, height = 6, dpi = 300)

if (!is.null(p_kegg_old)) {
  ggsave(file.path(figure_dir, "Figure_6_KEGG_Old.png"), plot = p_kegg_old,
         width = 8, height = 4, dpi = 300)
} else {
  unlink(file.path(figure_dir, "Figure_6_KEGG_Old.png"))  # remove the figure from the old run
}

ggsave(file.path(figure_dir, "Figure_7_GSEA_Dotplot.png"), plot = p_gsea_dot,
       width = 8, height = 7, dpi = 300)

# Save Figure 8 directly to PNG
ggsave(
  filename = file.path(figure_dir, "Figure_8_GSEA_top_biological_processes.png"),
  plot = p_oxphos,
  width = 8,
  height = 7,
  dpi = 300
)

# Figure 9 Heatmap
ggsave(file.path(figure_dir, "Figure_9_Heatmap.png"), p_heat,
       width = 8, height = 7, dpi = 300)



writeLines(
  capture.output(sessionInfo()),
  "sessionInfo.txt"
)



message("All project results exported successfully.")
