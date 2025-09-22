library(AnnotationHub)
library(GenomicFeatures)
library (txdbmaker)
library(biomaRt)
library(limma)
library(GEOquery)
library(ggplot2)
library(DESeq2)
library(sva)
library(pheatmap)
library(GenomicRanges)
library(reshape2)
library(IRanges)

gtffile <- "/app/data/Homo_sapiens.GRCh38.114.gtf.gz"
txdb <- txdbmaker::makeTxDbFromGFF(file = gtffile, format = "gtf")
all_genes <- genes(txdb)

ensembl_mart <- useEnsembl(biomart = "ENSEMBL_MART_ENSEMBL")
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
gene_info <- getBM(
  attributes = c('ensembl_gene_id', 'external_gene_name', 'transcript_biotype'),
  filters = 'ensembl_gene_id',
  values = mcols(all_genes)$gene_id,
  mart = ensembl
)
gene_info$new_name <- paste(gene_info$ensembl_gene_id, gene_info$external_gene_name, sep = ":")

mcols(all_genes)$external_gene_name<-gene_info$external_gene_name[match(mcols(all_genes)$gene_id, gene_info$ensembl_gene_id)]
mcols(all_genes)$transcript_biotype <- gene_info$transcript_biotype[match(mcols(all_genes)$gene_id, gene_info$ensembl_gene_id)]
unique(all_genes$transcript_biotype) 

coding_genes <- all_genes[which(mcols(all_genes)$transcript_biotype == "protein_coding")]
non_coding_genes <- all_genes[which(mcols(all_genes)$transcript_biotype != "protein_coding")]
valid_genes <- !is.na(mcols(all_genes)$transcript_biotype)
all_genes <- all_genes[valid_genes]
CG_ensemblID <- names(coding_genes)
CG_geneSymbol <- coding_genes$ external_gene_name 
CG_names<- paste(CG_ensemblID, CG_geneSymbol, sep = ":")
names(coding_genes) <- CG_names 
names(non_coding_genes) <- names(non_coding_genes)
genomic_ranges_object <- c(coding_genes, non_coding_genes)

gse_data_1 <- read.table("/app/data/GSE244485_raw_counts.tsv",
                         header = TRUE,
                         row.names = 1,
                         sep = "\t")
gse_data_2 <- read.table("/app/data/GSE244486_raw_counts.tsv",
                         header = TRUE,
                         row.names = 1,
                         sep = "\t")
colnames(gse_data_1) <- paste0("GSE244485_", colnames(gse_data_1))
colnames(gse_data_2) <- paste0("GSE244486_", colnames(gse_data_2))
merged_counts <- cbind(gse_data_1, gse_data_2)

merged_coldata <- data.frame(
  row.names = colnames(merged_counts),
  dataset = c(rep("GSE244485", ncol(gse_data_1)),
              rep("GSE244486", ncol(gse_data_2)))
)

log_counts <- log2(merged_counts + 1)

pca <- prcomp(t(log_counts), scale. = TRUE)
pca_df <- data.frame(pca$x, dataset = merged_coldata$dataset)

ggplot(pca_df, aes(x = PC1, y = PC2, color = dataset)) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(title = "PCA dei due dataset GEO",
       x = paste0("PC1 (", round(100*summary(pca)$importance[2,1], 1), "%)"),
       y = paste0("PC2 (", round(100*summary(pca)$importance[2,2], 1), "%)"))

conditions_gse244486 <- c(rep("mock", 6), rep("bystander", 6), rep("infected", 6))
conditions_gse244485 <- c(rep("mock", 6), rep("bystander", 6), rep("infected", 6))
merged_counts <- round(merged_counts)
merged_coldata$condition <- c(conditions_gse244486, conditions_gse244485)
merged_coldata$condition <- as.factor(merged_coldata$condition)
merged_coldata$condition <- relevel(merged_coldata$condition, ref = "mock")

combat_corrected_data <- ComBat_seq(
  counts = as.matrix(merged_counts), 
  batch = merged_coldata$dataset, 
  group = merged_coldata$condition
)
combat_corrected_data <- round(combat_corrected_data)

dds_combat <- DESeqDataSetFromMatrix(
  countData = combat_corrected_data,
  colData = merged_coldata,
  design = ~ condition
)
dds_combat <- DESeq(dds_combat)

res_mock_vs_infected_combat <- results(dds_combat, contrast = c("condition", "infected", "mock"))
res_mock_vs_bystander_combat <- results(dds_combat, contrast = c("condition", "bystander", "mock"))

de_genes_infected_combat <- subset(res_mock_vs_infected_combat, padj < 0.05 & abs(log2FoldChange) > 1)
de_genes_bystander_combat <- subset(res_mock_vs_bystander_combat, padj < 0.05 & abs(log2FoldChange) >1) 

dds_deseq <- DESeqDataSetFromMatrix(
  countData = merged_counts,
  colData = merged_coldata,
  design = ~ dataset + condition
)
dds_deseq <- DESeq(dds_deseq)

res_mock_vs_infected_deseq <- results(dds_deseq, contrast = c("condition", "infected", "mock"))
res_mock_vs_bystander_deseq <- results(dds_deseq, contrast = c("condition", "bystander", "mock"))

de_genes_infected_deseq <- subset(res_mock_vs_infected_deseq, padj < 0.05 & abs(log2FoldChange) > 1)
de_genes_bystander_deseq <- subset(res_mock_vs_bystander_deseq, padj < 0.05 & abs(log2FoldChange) > 1)

print(paste("Limma/ComBat found", nrow(de_genes_infected_combat), "significant genes."))
print(paste("DESeq2 found", nrow(de_genes_infected_deseq), "significant genes."))

print(paste("Limma/ComBat found", nrow(de_genes_bystander_combat), "significant genes."))
print(paste("DESeq2 found", nrow(de_genes_bystander_deseq), "significant genes."))

common_genes_infected <- intersect(rownames(de_genes_infected_combat), rownames(de_genes_infected_deseq))
common_genes_bystander <- intersect(rownames(de_genes_bystander_combat), rownames(de_genes_bystander_deseq))

vsd_deseq <- vst(dds_deseq, blind = FALSE)
mat_vst_deseq <- assay(vsd_deseq)
vsd_combat <- vst(dds_combat, blind = FALSE)
mat_vst_combat <- assay(vsd_combat)

DEinfected_combat <- setdiff(rownames(de_genes_infected_combat), rownames(de_genes_infected_deseq))
DEinfected_deseq <- setdiff(rownames(de_genes_infected_deseq), rownames(de_genes_infected_combat))
DEbystander_combat <- setdiff(rownames(de_genes_bystander_combat), rownames(de_genes_bystander_deseq))
DEbystander_deseq <- setdiff(rownames(de_genes_bystander_deseq), rownames(de_genes_bystander_combat))
DEgenes <- union(DEinfected_combat, union(DEinfected_deseq, union(DEbystander_combat, DEbystander_deseq)))

mat_DEgenes_deseq <- mat_vst_deseq[DEgenes, ]
mat_DEgenes_combat <- mat_vst_combat[DEgenes, ]
annotation_col <- merged_coldata[, c("dataset", "condition")]
pheatmap(
  mat_DEgenes_deseq,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  annotation_col = annotation_col,
  main = "Heatmap DE genes (VST dai raw counts, batch modellato)"
)

pheatmap(
  mat_DEgenes_combat,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  annotation_col = annotation_col,
  main = "Heatmap DE genes (ComBat_seq batch-corrected)"
)

all_common_genes <- union(common_genes_infected, common_genes_bystander)
all_common_genes <- sub("\\..*", "", all_common_genes)
vsd <- vst(dds_deseq, blind = FALSE)
mat_vst <- assay(vsd)
genes_to_plot <- intersect(all_common_genes, rownames(mat_vst))

mat_common_genes <- mat_vst[genes_to_plot, ]
annotation_col <- merged_coldata[, c("dataset", "condition")]  

pheatmap(
    mat_common_genes,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_rownames = FALSE,
    annotation_col = annotation_col,
    main = "Heatmap dei geni DE in comune tra i due metodi"
  )

DEgenes_clean <- sub("\\..*", "", all_common_genes)
gr_names <- names(genomic_ranges_object)
gr_ensembl <- sub(":.*", "", gr_names)
id_map <- setNames(gr_names, gr_ensembl)
DEgenes_mapped <- id_map[DEgenes_clean]
DEgenes_mapped <- na.omit(DEgenes_mapped)
DEgenomic_ranges <- genomic_ranges_object[names(genomic_ranges_object) %in% DEgenes_mapped]
print(colnames(mcols(DEgenomic_ranges)))

DEcoding_genes <- DEgenomic_ranges[mcols(DEgenomic_ranges)$transcript_biotype == "protein_coding"]
DEnoncoding_genes <- DEgenomic_ranges[mcols(DEgenomic_ranges)$transcript_biotype != "protein_coding"]
DEcoding_extended <- flank(DEcoding_genes, width = 5000, both = TRUE)
nearby_pairs <- findOverlaps(DEnoncoding_genes, DEcoding_extended, ignore.strand = TRUE)

NCstrands <- as.character(strand(DEnoncoding_genes[queryHits(nearby_pairs)]))
Cstrands <- as.character(strand(DEcoding_genes[subjectHits(nearby_pairs)]))
opposite <- NCstrands != Cstrands
nearby_pairs <- nearby_pairs[opposite]

nearby_pairs_df <- data.frame(
  noncoding_gene = names(DEnoncoding_genes[queryHits(nearby_pairs)]),
  coding_gene = names(DEcoding_genes[subjectHits(nearby_pairs)])
)
dds_genes <- sub("\\..*", "", rownames(dds_deseq))
nearby_pairs_df$noncoding_clean <- sub(":.*", "", nearby_pairs_df$noncoding_gene)
nearby_pairs_df$coding_clean <- sub(":.*", "", nearby_pairs_df$coding_gene)
table(nearby_pairs_df$noncoding_clean %in% dds_genes)
table(nearby_pairs_df$coding_clean %in% dds_genes)

nearby_pairs_df$noncoding_clean <- sub(":.*", "", nearby_pairs_df$noncoding_gene)
nearby_pairs_df$coding_clean <- sub(":.*", "", nearby_pairs_df$coding_gene)

dds_genes <- sub("\\..*", "", rownames(dds_deseq))
valid_pairs <- nearby_pairs_df[
  nearby_pairs_df$noncoding_clean %in% dds_genes &
  nearby_pairs_df$coding_clean %in% dds_genes, ]

valid_pairs$pair_id <- paste0("Pair_", 1:nrow(valid_pairs))

toplot_allgenes <- unique(c(valid_pairs$noncoding_clean, valid_pairs$coding_clean))
expr <- counts(dds_deseq, normalized = TRUE)
rownames(expr) <- sub("\\..*", "", rownames(expr)) 
expr <- expr[toplot_allgenes, , drop = FALSE]  
colnames(expr) <- colnames(merged_counts)    

plotting_data <- melt(expr)
colnames(plotting_data) <- c("Gene_ID", "Sample", "Expression")

plotting_data$Condition <- merged_coldata$condition[match(plotting_data$Sample, rownames(merged_coldata))]
plotting_data$Dataset   <- merged_coldata$dataset[match(plotting_data$Sample, rownames(merged_coldata))]

plotting_data$Pair_ID   <- ""
plotting_data$Gene_Type <- ""

for(i in 1:nrow(valid_pairs)){
  pair_nc <- valid_pairs$noncoding_clean[i]
  pair_c  <- valid_pairs$coding_clean[i]

  plotting_data$Pair_ID[plotting_data$Gene_ID %in% c(pair_nc, pair_c)] <- valid_pairs$pair_id[i]
 
  plotting_data$Gene_Type[plotting_data$Gene_ID == pair_nc] <- "Non-coding"
  plotting_data$Gene_Type[plotting_data$Gene_ID == pair_c]  <- "Coding"
}

plotting_data <- plotting_data[plotting_data$Pair_ID != "", ]

first_pairs <- paste0("Pair_", 19:26)
plotting_subset <- plotting_data[plotting_data$Pair_ID %in% first_pairs, ]

ggplot(plotting_subset, aes(x = Condition, y = log2(Expression + 1), fill = Gene_Type)) +
  geom_violin(trim = FALSE, width = 0.8, position = position_dodge(width = 0.9)) +
  geom_boxplot(width = 0.1, fill = "white", alpha = 0.5, position = position_dodge(width = 0.9)) +
  facet_wrap(~ Pair_ID, scales = "free_y", ncol = 4) +
  labs(
    title = "Expression of DE gene pairs ±5kb (first 8 pairs)",
    x = "Condition",
    y = "log2(Expression + 1)"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))