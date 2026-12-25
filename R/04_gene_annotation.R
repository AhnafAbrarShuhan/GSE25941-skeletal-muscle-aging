# Downloading the platform annotation

gpl570 <- getGEO("GPL570", destdir = data_dir)
gpl_annot <- Table(gpl570)
dim(gpl_annot)
colnames(gpl_annot)
head(gpl_annot)

# Check whether our probe IDs match
#with the platform annotation's ID column.
sum(rownames(results) %in% gpl_annot$ID)


annotated_results <- merge(
  results,
  gpl_annot[, c(
    "ID",
    "Gene Symbol",
    "Gene Title",
    "ENTREZ_GENE_ID"
  )],
  by.x = "row.names",
  by.y = "ID"
)
dim(annotated_results)

head(annotated_results)

top_genes <- annotated_results[
  order(annotated_results$adj.P.Val),
]

head(top_genes[, c(
  "Row.names",
  "Gene Symbol",
  "Gene Title",
  "logFC",
  "adj.P.Val"
)], 20)

# a table of significant probes
sig_genes <- annotated_results[
  annotated_results$adj.P.Val < 0.05,
]

dim(sig_genes)
# missing gene symbols Checking
sum(
  is.na(sig_genes$`Gene Symbol`) |
    sig_genes$`Gene Symbol` == ""
)
# Separating genes increasing and decreasing with age
higher_old <- sig_genes[
  sig_genes$logFC > 0,
]

lower_old <- sig_genes[
  sig_genes$logFC < 0,
]

nrow(higher_old)
nrow(lower_old)

# inspecting the strongest genes in each direction
# Higher expression in Old
head(
  higher_old[
    order(higher_old$adj.P.Val),
    c("Gene Symbol", "Gene Title",
      "logFC", "adj.P.Val")
  ],
  15
)
# Higher expression in Young
head(
  lower_old[
    order(lower_old$adj.P.Val),
    c("Gene Symbol", "Gene Title",
      "logFC", "adj.P.Val")
  ],
  15
)


# the higher-in-Old group
# Remove missing and empty gene symbols

higher_old_annotated <- higher_old[
  !is.na(higher_old$`Gene Symbol`) &
    higher_old$`Gene Symbol` != "",
]

# Count unique gene symbols

length(unique(higher_old_annotated$`Gene Symbol`))

#the lower-in-Old group
lower_old_annotated <- lower_old[
  !is.na(lower_old$`Gene Symbol`) &
    lower_old$`Gene Symbol` != "",
]

length(unique(lower_old_annotated$`Gene Symbol`))

# inspecting the multiple-symbol annotations
# Count significant probe sets with multiple gene symbols

sum(grepl("///", sig_genes$`Gene Symbol`), na.rm = TRUE)


# Display the first 10 significant probe sets with multiple symbols

multi_symbol <- sig_genes[
  !is.na(sig_genes$`Gene Symbol`) &
    grepl(
      "///",
      sig_genes$`Gene Symbol`,
      fixed = TRUE
    ),
]

head(
  multi_symbol[, c("Row.names", "Gene Symbol", "ENTREZ_GENE_ID")],
  10
)

# creating a clean, interpretable table of your most significant
# differentially expressed probe sets.


top_sig <- sig_genes[
  order(sig_genes$adj.P.Val),
]

top_sig <- top_sig[, c(
  "Row.names",
  "Gene Symbol",
  "Gene Title",
  "logFC",
  "AveExpr",
  "P.Value",
  "adj.P.Val"
)]

head(top_sig, 25)

head(top_sig[top_sig$logFC > 0, ], 10)

head(top_sig[top_sig$logFC < 0, ], 10)


# quantify how many repeated gene symbols occur among significant results
symbol_counts <- table(sig_genes$`Gene Symbol`)

symbol_counts <- sort(
  symbol_counts,
  decreasing = TRUE
)

head(symbol_counts, 20)

# inspecting Entrez IDs
entrez <- trimws(
  as.character(sig_genes$ENTREZ_GENE_ID)
)

missing_entrez <- is.na(entrez) | entrez == ""

multi_entrez <- !missing_entrez &
  grepl("///", entrez, fixed = TRUE)

single_entrez <- !missing_entrez & !multi_entrez

c(
  Missing = sum(missing_entrez),
  Multiple_IDs = sum(multi_entrez),
  Single_ID = sum(single_entrez)
)

# obtain unique Entrez IDs
# Extract Entrez IDs
entrez_id <- trimws(
  as.character(sig_genes$ENTREZ_GENE_ID)
)

# Keep only probes with one Entrez ID
valid_single <- !is.na(entrez_id) &
  entrez_id != "" &
  !grepl("///", entrez_id, fixed = TRUE)

sig_single <- sig_genes[valid_single, ]

# Extract unique Entrez IDs
unique_entrez <- unique(
  trimws(as.character(sig_single$ENTREZ_GENE_ID))
)

length(unique_entrez)
sum(duplicated(sig_single$ENTREZ_GENE_ID))




ids <- unique(sig_single$ENTREZ_GENE_ID)

direction_check <- data.frame(
  Entrez_ID = ids,

  n_probes = vapply(
    ids,
    function(id) sum(sig_single$ENTREZ_GENE_ID == id),
    integer(1)
  ),

  higher_in_old = vapply(
    ids,
    function(id) any(
      sig_single$logFC[sig_single$ENTREZ_GENE_ID == id] > 0
    ),
    logical(1)
  ),

  higher_in_young = vapply(
    ids,
    function(id) any(
      sig_single$logFC[sig_single$ENTREZ_GENE_ID == id] < 0
    ),
    logical(1)
  )
)

sum(
  direction_check$higher_in_old &
    direction_check$higher_in_young
)
table(
  direction_check$higher_in_old,
  direction_check$higher_in_young
)


# Identifying the conflicting genes
conflicting_ids <- direction_check$Entrez_ID[
  direction_check$higher_in_old &
    direction_check$higher_in_young
]

conflicting_probes <- sig_single[
  sig_single$ENTREZ_GENE_ID %in% conflicting_ids,
  c(
    "Row.names",
    "Gene Symbol",
    "ENTREZ_GENE_ID",
    "logFC",
    "adj.P.Val"
  )
]

conflicting_probes[
  order(conflicting_probes$ENTREZ_GENE_ID),
]


#creating two lists, excluding the three conflicting IDs.

# Genes with higher expression in Old
old_gene_ids <- direction_check$Entrez_ID[
  direction_check$higher_in_old &
    !direction_check$higher_in_young
]
# Genes with higher expression in Young:
young_gene_ids <- direction_check$Entrez_ID[
  direction_check$higher_in_young &
    !direction_check$higher_in_old
]

length(old_gene_ids)

length(young_gene_ids)

length(intersect(old_gene_ids, young_gene_ids))


# Extracting annotation for all tested probes

# Extract probe IDs from limma results
probe_ids <- rownames(results)

# Match probe IDs with GPL570 annotation
idx <- match(probe_ids, gpl_annot$ID)

sum(!is.na(idx))

bg_annot <- gpl_annot[idx[!is.na(idx)], ]
dim(bg_annot)

# preparing the background gene universe
bg_entrez <- trimws(
  as.character(bg_annot$ENTREZ_GENE_ID)
)

valid_bg <- !is.na(bg_entrez) &
  bg_entrez != "" &
  !grepl("///", bg_entrez, fixed = TRUE)

universe_entrez <- unique(
  bg_entrez[valid_bg]
)

length(universe_entrez)

# Verify our significant genes belong to this universe
sum(old_gene_ids %in% universe_entrez)

sum(young_gene_ids %in% universe_entrez)

# Gene-level gene lists for over-representation analysis
# (these replace the probe-set-based lists created above)
id <- trimws(as.character(gpl_annot$ENTREZ_GENE_ID[match(rownames(eset_log2), gpl_annot$ID)]))
ok <- !is.na(id) & id != "" & !grepl("///", id, fixed = TRUE)
m  <- avereps(exprs(eset_log2)[ok, ], ID = id[ok])
tt <- topTable(eBayes(lmFit(m[, rownames(design)], design), trend = TRUE),
               coef = "AgeOld", number = Inf)
old_gene_ids   <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC > 0]
young_gene_ids <- rownames(tt)[tt$adj.P.Val < 0.05 & tt$logFC < 0]
length(old_gene_ids)
length(young_gene_ids)
