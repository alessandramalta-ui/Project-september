# Comparative RNA-Seq Differential Expression and Batch Effect Correction Analysis

This repository contains all code used, outputs (tables, plots, etc.), explanations of the principle steps with some workarounds or solutions attemptedand. 
The main objective of the project is to compare the ability of two different approaches for managing batch effect: pre-correctin batch effect with ComBat-seq or including it directly in the DESeq2 statistical model.

## Project Contents

The Docker container `1162657` with the `programming` image is configured to run the entire analysis. Inside, the container structure is as follows:

- `/data`: This folder contains the raw count files and gene annotation.
  - `GSE244485_raw_counts.tsv`
  - `GSE244486_raw_counts.tsv`
  - `Homo_sapiens.GRCh38.114.gtf.gz`
  - `GSE244485_series_matrix.txt`
  - `GSE244486_series_matrix.txt`
- `Dockerfile`: The Ubuntu image will be build from this file, which containes all the necessary packages.
- `run_analysis.R`: The main R script that runs the entire analysis pipeline.
- `/results`: This folder contains the png images of the principle plot that have been generated.


## Requirements

To run the analysis, you need to have **Docker** installed and running on your system.

## How to Run the Analysis

Follow these simple steps to replicate the entire analysis within the Docker environment:

1.  **Build the Docker Image**
    Open a terminal in the project's root directory and run the following command to build the Docker image. The image will be named `programming`.

    ```bash
    docker build -t programming .
    ```

2. **Run the Analysis**
    Start a container from the `programming` image. The following command will automatically run the `run_analysis.R` script and produce all the outputs.

    ```bash
    docker run --rm -v "$(pwd):/app" programming Rscript /app/run_analysis.R
    ```

## Expected Outputs

Running the script will produce the following outputs:

-   A GenomicRanges object containing coding and noncoding gene locations, including strand information from the latest Homo sapiens GTF (Ensembl Release 114)
-   A PCA plot that visualizes the presence of a batch effect before correction.
-   The number of significant genes found using DESeq2 statistical model on the COMBAT-corrected matrix, or includign the batch effect as a factor. 
-   Two heatmaps that compare the sample clustering before and after ComBat correction, to show the impact of the chosen method.
-   Violin plots showing expression patterns across samples in overlapping pairs of genes.

## Documentation and Reporting

-   **R Markdown file**: A detailed documentation that explains the analysis step-by-step.
-   **Reusable R functions**: The code is organized into functions to improve readability and reproducibility.

---
