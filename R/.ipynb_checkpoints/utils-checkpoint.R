#' @title Annotate Genes from GTF File
#' @description This function loads genomic data from a GTF file, creates a TxDb
#'   object, and uses Ensembl BioMart to map Ensembl IDs to gene names and
#'   biotypes.
#' @param gtffile The path to the GTF file.
#' @return A GenomicRanges object containing annotated genes.
#' @export
annotate_genes_from_gtf <- function(gtffile) {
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

  mcols(all_genes)$external_gene_name <- gene_info$external_gene_name[match(mcols(all_genes)$gene_id, gene_info$ensembl_gene_id)]
  mcols(all_genes)$transcript_biotype <- gene_info$transcript_biotype[match(mcols(all_genes)$gene_id, gene_info$ensembl_gene_id)]

  valid_genes <- !is.na(mcols(all_genes)$transcript_biotype)
  all_genes <- all_genes[valid_genes]
  
  return(all_genes)
}

#' @title Process Genomic Ranges Object
#' @description This function filters a GenomicRanges object into coding and non-coding
#'   genes, renames the genes to include both Ensembl IDs and gene symbols, and
#'   merges them into a single object for downstream analysis.
#' @param all_genes A GenomicRanges object with gene annotations.
#' @return A merged GenomicRanges object with processed gene names.
#' @export
process_genomic_ranges <- function(all_genes) {
  coding_genes <- all_genes[which(mcols(all_genes)$transcript_biotype == "protein_coding")]
  non_coding_genes <- all_genes[which(mcols(all_genes)$transcript_biotype != "protein_coding")]

  CG_ensemblID <- names(coding_genes)
  CG_geneSymbol <- coding_genes$external_gene_name
  CG_names <- paste(CG_ensemblID, CG_geneSymbol, sep = ":")
  names(coding_genes) <- CG_names

  genomic_ranges_object <- c(coding_genes, non_coding_genes)
  return(genomic_ranges_object)
}

#' @title Load and Merge Datasets
#' @description This function loads two specified TSV files, renames their columns to
#'   include a dataset identifier, and merges them into a single count matrix.
#' @param file1 The file path for the first TSV file.
#' @param file2 The file path for the second TSV file.
#' @return A merged count matrix with renamed column headers.
#' @export
load_and_merge_datasets <- function(file1, file2) {
  gse_data_1 <- read.table(file1, header = TRUE, row.names = 1, sep = "\t")
  gse_data_2 <- read.table(file2, header = TRUE, row.names = 1, sep = "\t")

  colnames(gse_data_1) <- paste0("GSE244485_", colnames(gse_data_1))
  colnames(gse_data_2) <- paste0("GSE244486_", colnames(gse_data_2))

  merged_counts <- cbind(gse_data_1, gse_data_2)
  return(merged_counts)
}

#' @title Prepare Sample Metadata
#' @description This function creates a metadata data frame (coldata) with experimental
#'   conditions and dataset information for a merged count matrix.
#' @param gse_data_1 A count data frame for the first dataset.
#' @param gse_data_2 A count data frame for the second dataset.
#' @param merged_counts The merged count matrix.
#' @return A data frame with sample metadata.
#' @export
prepare_metadata <- function(gse_data_1, gse_data_2, merged_counts) {
  merged_coldata <- data.frame(
    row.names = colnames(merged_counts),
    dataset = c(rep("GSE244485", ncol(gse_data_1)),
                rep("GSE244486", ncol(gse_data_2)))
  )
  
  conditions_gse244486 <- c(rep("mock", 6), rep("bystander", 6), rep("infected", 6))
  conditions_gse244485 <- c(rep("mock", 6), rep("bystander", 6), rep("infected", 6))
  
  merged_coldata$condition <- c(conditions_gse244486, conditions_gse244485)
  merged_coldata$condition <- as.factor(merged_coldata$condition)
  merged_coldata$condition <- relevel(merged_coldata$condition, ref = "mock")
  
  return(merged_coldata)
}

#' @title Perform and Plot PCA for Batch Effect
#' @description This function takes a merged count matrix and metadata, performs a Principal
#'   Component Analysis (PCA), and generates a plot to visualize for batch effects.
#' @param count_matrix The merged count matrix.
#' @param coldata A data frame with sample metadata, including a 'dataset' column.
#' @return A ggplot object representing the PCA plot.
#' @export
perform_pca_and_plot <- function(count_matrix, coldata) {
  log_counts <- log2(count_matrix + 1)
  pca <- prcomp(t(log_counts), scale. = TRUE)
  pca_df <- data.frame(pca$x, dataset = coldata$dataset)

  ggplot(pca_df, aes(x = PC1, y = PC2, color = dataset)) +
    geom_point(size = 3) +
    theme_minimal() +
    labs(
      title = "PCA of two GEO Datasets",
      x = paste0("PC1 (", round(100*summary(pca)$importance[2,1], 1), "%)"),
      y = paste0("PC2 (", round(100*summary(pca)$importance[2,2], 1), "%)")
    )
}

#' @title Perform Differential Expression Analysis with DESeq2
#' @description This function performs differential expression analysis on RNA-seq count
#'   data using the DESeq2 package, with or without batch effect correction.
#' @param count_matrix A count matrix.
#' @param coldata A data frame with sample metadata.
#' @param design The design model formula for DESeq2.
#' @return A DESeqDataSet object.
#' @export
run_deseq_analysis <- function(count_matrix, coldata, design) {
  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = coldata,
    design = design
  )
  dds <- DESeq(dds)
  return(dds)
}

#' @title Get Differentially Expressed Genes
#' @description This function filters a DESeq2 results object to identify significant
#'   differentially expressed genes based on p-adjusted value and log2 fold change.
#' @param deseq_results A DESeqResults object.
#' @param padj_threshold The p-adjusted value threshold (default: 0.05).
#' @param lfc_threshold The absolute log2 fold change threshold (default: 1).
#' @return A data frame of significant genes.
#' @export
get_de_genes <- function(deseq_results, padj_threshold = 0.05, lfc_threshold = 1) {
  de_genes <- subset(deseq_results, padj < padj_threshold & abs(log2FoldChange) > lfc_threshold)
  return(de_genes)
}

#' @title Compare Differentially Expressed Gene Sets
#' @description This function compares two sets of differentially expressed genes and
#'   returns a summary of common and unique genes.
#' @param de_set1 The first set of differentially expressed genes.
#' @param de_set2 The second set of differentially expressed genes.
#' @return A list containing the number of common and unique genes.
#' @export
compare_de_gene_sets <- function(de_set1, de_set2) {
  common_genes <- intersect(rownames(de_set1), rownames(de_set2))
  
  results_list <- list(
    common_genes = common_genes,
    common_count = length(common_genes),
    set1_count = nrow(de_set1),
    set2_count = nrow(de_set2)
  )
  return(results_list)
}

#' @title Apply Batch Effect Correction with ComBat-seq
#' @description This function uses ComBat-seq to correct the batch effect on a count matrix.
#' @param counts The count matrix.
#' @param batch A vector specifying the batch group for each sample.
#' @param group A vector specifying the experimental group for each sample.
#' @return A matrix of corrected counts.
#' @export
run_combat_correction <- function(counts, batch, group) {
  combat_corrected_data <- ComBat_seq(
    counts = as.matrix(counts),
    batch = batch,
    group = group
  )
  return(round(combat_corrected_data))
}

#' @title Find All Unique DE Genes
#' @description This function takes two pairs of DE gene sets (e.g., infected and bystander from two methods)
#' and returns a single vector containing the union of all unique genes.
#' @param infected_combat DE genes from the infected vs mock comparison using ComBat.
#' @param infected_deseq DE genes from the infected vs mock comparison using DESeq2 on raw data.
#' @param bystander_combat DE genes from the bystander vs mock comparison using ComBat.
#' @param bystander_deseq DE genes from the bystander vs mock comparison using DESeq2 on raw data.
#' @return A character vector of unique DE genes.
#' @export
find_all_unique_de_genes <- function(infected_combat, infected_deseq, bystander_combat, bystander_deseq) {
  DEinfected_combat_unique <- setdiff(rownames(infected_combat), rownames(infected_deseq))
  DEinfected_deseq_unique <- setdiff(rownames(infected_deseq), rownames(infected_combat))
  DEbystander_combat_unique <- setdiff(rownames(bystander_combat), rownames(bystander_deseq))
  DEbystander_deseq_unique <- setdiff(rownames(bystander_deseq), rownames(bystander_combat))
  
  DEgenes <- union(DEinfected_combat_unique, union(DEinfected_deseq_unique, union(DEbystander_combat_unique, DEbystander_deseq_unique)))
  return(DEgenes)
}

#' @title Plot Heatmap of DE Genes
#' @description This function generates a heatmap for differentially expressed genes
#'   using the `pheatmap` package.
#' @param mat The matrix of expression values to be plotted.
#' @param coldata The data frame with column annotations.
#' @param title The title for the heatmap.
#' @param show_row_names A logical value indicating whether to show row names.
#' @return A `pheatmap` object.
#' @export
plot_heatmap <- function(mat, coldata, title, show_row_names = FALSE) {
  pheatmap::pheatmap(
    mat,
    scale = "row",
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    show_rownames = show_row_names,
    annotation_col = coldata,
    main = title
  )
}

#' @title Subset Genomic Ranges for DE Genes
#' @description This function filters a GenomicRanges object to include only
#'   the differentially expressed genes.
#' @param de_genes A character vector of differentially expressed genes.
#' @param genomic_ranges_object The full GenomicRanges object.
#' @return A subsetted GenomicRanges object.
#' @export
subset_de_genomic_ranges <- function(de_genes, genomic_ranges_object) {
  DEgenes_clean <- sub("\\..*", "", de_genes)
  gr_names <- names(genomic_ranges_object)
  gr_ensembl <- sub(":.*", "", gr_names)
  id_map <- setNames(gr_names, gr_ensembl)
  DEgenes_mapped <- id_map[DEgenes_clean]
  DEgenes_mapped <- na.omit(DEgenes_mapped)
  DEgenomic_ranges <- genomic_ranges_object[names(genomic_ranges_object) %in% DEgenes_mapped]
  return(DEgenomic_ranges)
}

#' @title Find Overlapping Gene Pairs
#' @description This function identifies coding and non-coding gene pairs in genomic
#'   proximity (within ±5kb) and filters for opposite strand orientation.
#' @param de_genomic_ranges A GenomicRanges object subsetted with DE genes.
#' @return A data frame with the identified nearby gene pairs.
#' @export
find_overlapping_pairs <- function(de_genomic_ranges) {
  DEcoding_genes <- de_genomic_ranges[mcols(de_genomic_ranges)$transcript_biotype == "protein_coding"]
  DEnoncoding_genes <- de_genomic_ranges[mcols(de_genomic_ranges)$transcript_biotype != "protein_coding"]
  DEcoding_extended <- GenomicRanges::flank(DEcoding_genes, width = 5000, both = TRUE)
  nearby_pairs <- GenomicRanges::findOverlaps(DEnoncoding_genes, DEcoding_extended, ignore.strand = TRUE)
  
  NCstrands <- as.character(GenomicRanges::strand(DEnoncoding_genes[S4Vectors::queryHits(nearby_pairs)]))
  Cstrands <- as.character(GenomicRanges::strand(DEcoding_genes[S4Vectors::subjectHits(nearby_pairs)]))
  if (!all(NCstrands == "*") & !all(Cstrands == "*")) {
    opposite <- NCstrands != Cstrands
    nearby_pairs <- nearby_pairs[opposite]
  }
  
  nearby_pairs_df <- data.frame(
    noncoding_gene = names(DEnoncoding_genes[S4Vectors::queryHits(nearby_pairs)]),
    coding_gene = names(DEcoding_genes[S4Vectors::subjectHits(nearby_pairs)])
  )
  nearby_pairs_df$pair_id <- paste0("Pair_", 1:nrow(nearby_pairs_df))
  return(nearby_pairs_df)
}

#' @title Prepare Data for Gene Pair Plotting
#' @description This function prepares a data frame for visualization, combining
#'   gene pair information with expression data.
#' @param nearby_pairs_df A data frame of nearby gene pairs.
#' @param corrected_data The batch-corrected expression matrix.
#' @param coldata The data frame with sample metadata.
#' @return A data frame ready for plotting.
#' @export
prepare_plotting_data <- function(nearby_pairs_df, corrected_data, coldata) {
  toplot_allgenes <- unique(c(nearby_pairs_df$noncoding_gene, nearby_pairs_df$coding_gene))
  rownames(corrected_data) <- sub("\\..*", "", rownames(corrected_data))
  toplot_allgenes_clean <- sub(":.*", "", toplot_allgenes)
  expr <- log2(corrected_data[toplot_allgenes_clean, , drop = FALSE] + 1)
  
  plotting_data <- reshape2::melt(expr)
  colnames(plotting_data) <- c("Gene_ID", "Sample", "Expression")
  plotting_data$Condition <- coldata$condition[match(plotting_data$Sample, rownames(coldata))]
  plotting_data$Dataset <- coldata$dataset[match(plotting_data$Sample, rownames(coldata))]
  plotting_data$Pair_ID <- ""
  plotting_data$Gene_Type <- ""

  for (i in 1:nrow(nearby_pairs_df)) {
    pair_nc <- sub(":.*", "", nearby_pairs_df$noncoding_gene[i])
    pair_c <- sub(":.*", "", nearby_pairs_df$coding_gene[i])
    plotting_data$Pair_ID[plotting_data$Gene_ID == pair_nc] <- nearby_pairs_df$pair_id[i]
    plotting_data$Pair_ID[plotting_data$Gene_ID == pair_c] <- nearby_pairs_df$pair_id[i]
    plotting_data$Gene_Type[plotting_data$Gene_ID == pair_nc] <- "Non-coding"
    plotting_data$Gene_Type[plotting_data$Gene_ID == pair_c] <- "Coding"
  }
  
  return(plotting_data[plotting_data$Pair_ID != "", ])
}

#' @title Plot Gene Pair Expression
#' @description This function generates violin plots to visualize the expression of
#'   nearby coding and non-coding gene pairs. The function plots all pairs
#'   contained in the provided data frame.
#' @param plotting_data A data frame prepared for plotting.
#' @return A ggplot object.
#' @export
plot_gene_pair_expression <- function(plotting_data) {
  ggplot(plotting_data, aes(x = Condition, y = Expression, fill = Gene_Type)) +
    geom_violin(trim = FALSE, width = 0.8) +
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.5) +
    facet_wrap(~ Pair_ID, scales = "free_y", ncol = 4) +
    labs(
      title = "Expression of nearby DE genes ±5kb",
      x = "Condition",
      y = "log2(Expression+1)",
      fill = "Gene Type"
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}