library(TCGAbiolinks)
library(edgeR)
library(SummarizedExperiment)
library(ggplot2)

data_KIRC_matched <- readRDS("data/data_KIRC_matched.rds")

assayNames(data_KIRC_matched)
dim(assay(data_KIRC_matched, "unstranded"))
table(data_KIRC_matched$sample_type)

# 1. VERIFY PAIRED DESIGN
# Patient identifiers
patient_id <- substr(
  data_KIRC_matched$barcode,
  1, 12
)

# Patient-condition combinations
pair_table <- table(
  patient_id,
  data_KIRC_matched$sample_type
)

# Verify that each patient has one sample per condition
n_paired <- sum(
  pair_table[, "Primary Tumor"] == 1 &
    pair_table[, "Solid Tissue Normal"] == 1
)

message("Number of paired patients: ", n_paired)
stopifnot(n_paired == 72)

# 2. PREPARE EXPRESSION MATRIX

# Extract raw counts
counts <- assay(data_KIRC_matched, "unstranded")

# Prepare metadata
meta <- as.data.frame(colData(data_KIRC_matched))

# Match metadata to expression matrix columns
meta <- meta[
  match(colnames(counts), meta$barcode),
  ,
  drop = FALSE
]

# Check sample correspondence
stopifnot(
  !anyNA(meta$barcode),
  identical(as.character(meta$barcode),
            colnames(counts))
)

# 3. DEFINE PATIENT AND CONDITION

# Patient identifier
meta$patient <- factor(
  substr(meta$barcode, 1, 12)
)

# Define experimental condition
meta$condition <- factor(
  ifelse(
    meta$sample_type == "Primary Tumor",
    "Tumor",
    "Normal"
  ),
  levels = c("Normal", "Tumor")
)

# Check pairing
pair_check <- table(meta$patient, meta$condition)
stopifnot(all(pair_check == 1))


# 4. DIFFERENTIAL EXPRESSION ANALYSIS
# Paired design using edgeR
# Create design matrix
design <- model.matrix(
  ~ patient + condition,
  data = meta
)

# Create edgeR object
y <- DGEList(counts = counts)

# Filter low-expression genes
keep <- filterByExpr(
  y,
  design = design
)

y <- y[keep, , keep.lib.sizes = FALSE]

message("Genes retained after filtering: ", nrow(y))

# Normalize counts using TMM
y <- calcNormFactors(y)

# Estimate dispersion
y <- estimateDisp(
  y,
  design,
  robust = TRUE
)

# Fit quasi-likelihood model
fit <- glmQLFit(
  y,
  design,
  robust = TRUE
)

# Test Tumor versus Normal
qlf <- glmQLFTest(
  fit,
  coef = "conditionTumor"
)

# Extract all results
all_genes <- topTags(
  qlf,
  n = Inf
)$table


# define thresholds
fdr_thresh <- 1e-25
fc_thresh  <- log2(2)

#DEGs
DEGs_results <- all_genes[!is.na(all_genes$FDR) & all_genes$FDR <= fdr_thresh & abs(all_genes$logFC) >= fc_thresh, ]

# Verify the number of genes
n_genes <- nrow(DEGs_results)
message("Number of DEGs: ", n_genes)

# Save the results (rds and csv)
saveRDS(all_genes, file = "data/all_genes_KIRC.rds")
saveRDS(DEGs_results, file = "data/DEGs_KIRC_results.rds")
write.csv(DEGs_results, file = "data/DEGs_KIRC_results.csv", row.names = TRUE)

# 4. volcano plot
volcano_data <- all_genes

# Classification of genes
volcano_data$status <- "Not Significant"
volcano_data$status[volcano_data$FDR <= fdr_thresh & volcano_data$logFC >= fc_thresh]  <- "Up-regulated"
volcano_data$status[volcano_data$FDR <= fdr_thresh & volcano_data$logFC <= -fc_thresh] <- "Down-regulated"

# to avoid infinite values
volcano_data$neg_log10_FDR <- -log10(pmax(volcano_data$FDR, 1e-300))

# to count how many genes are up/down regulated or not significant
table(volcano_data$status)

p_volcano <- ggplot(volcano_data, aes(x = logFC, y = neg_log10_FDR, color = status)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(
    "Down-regulated" = "#2b83ba",
    "Not Significant" = "grey75",
    "Up-regulated" = "#d7191c"
  )) +
  geom_vline(xintercept = c(-fc_thresh, fc_thresh), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(fdr_thresh), linetype = "dashed", color = "black") +
  labs(
    title = "Volcano Plot - TCGA-KIRC (Tumor vs Normal)",
    x = "log2(Fold Change)",
    y = "-log10(FDR)",
    color = "Expression"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

print(p_volcano)

# save the volcano plot in png 
if (!dir.exists("plots")) dir.create("plots")
ggsave("plots/volcano_plot_KIRC.png", plot = p_volcano, width = 8, height = 6, dpi = 300)