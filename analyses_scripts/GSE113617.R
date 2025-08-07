rm(list = ls())

library(GEOquery)
library(DESeq2)
library(org.Hs.eg.db)
library(ReactomePA)
library(msigdbr)
library(clusterProfiler)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)
library(EnhancedVolcano)
library(reactome.db)
library(gplots)
library(edgeR)
library(viridis)


if (file.exists("stored_objects_GSE113617.RData")) {
  load("stored_objects_GSE113617.RData")
} else {
  # now we need to grab the button that we pressed
  if(c_wf$wf_selected== "load_meta_data_only"){
    current_geo_dataset <- "GSE113617"
    print("Loading metadata")
   
    current_geo_dataset.data <- fetch_GEO_data(current_geo_dataset,paste0(default_resources_path))

    #  Get some clinical information/samples information
    current_pheno.data <- colData(current_geo_dataset.data)

  } else if (c_wf$wf_selected == "full_analysis") {
  
    geo_ID <- "GSE113617"
    
    geo_dataset <- getGEO(geo_ID)
    
    colData <- pData(phenoData(geo_dataset[[1]]))
    
    # Print the column names of the clinical information
    print(names(colData))
    
    # Specify the column names you want to keep
    columns_to_keep <- c("geo_accession", "characteristics_ch1.1", "characteristics_ch1.2")
    
    # Subset the clinical information data frame to keep only the specified columns
    colData <- colData[, columns_to_keep]
    
    # Print the subsetted clinical information
    print(colData)
    
    # Rename column for convenience
    colnames(colData) <- c("sample_geo_accession", "molecular_subtype", "disease_state")
    
    colData$molecular_subtype <- as.factor(as.character(colData$molecular_subtype))
    colData$disease_state <- as.factor(as.character(colData$disease_state))
    
    colData$disease_state <- sub("^disease state: ", "", colData$disease_state)
    colData$molecular_subtype <- sub("^molecular subtype: ", "", colData$molecular_subtype)
    
    countsData <- read.delim("/home/giulia/GEO/GSE113617_raw_counts_GRCh38.p13_NCBI.tsv", 
                             row.names = 1, check.names = FALSE)
    
    countsData <- countsData[, !duplicated(t(countsData))]
    
    dds <- DESeqDataSetFromMatrix(countData = countsData,
                                  colData = colData,
                                  design = ~ disease_state) #import data
    keep <- rowSums(counts(dds)) >= 10
    dds <- dds[keep,]
    dds <- DESeq(dds) #we normalize and linear modeling with only one function
    res <- results(dds, contrast = c("disease_state", "HCC", "non-tumor")) #we perform the comparison between the experimental group of samples
    res
    resultsNames(dds)
    resLFC <- lfcShrink(dds, coef="disease_state_non.tumor_vs_HCC", type="apeglm")
    res05 <- results(dds, alpha=0.05)
    
    # create an object to keep colnames to be able to stratify the analysis
    colNames <- colnames(colData)
    
    # Cpm for boxplots
    cpm <- cpm(dds)
    
    # Calculate pairwise distance between samples based on gene expression
    sampleDists <- dist(t(assay(dds)))
    
    # Convert the distance object to a matrix
    sampleDistMatrix <- as.matrix(sampleDists)
    
    # Estrai i dati di conteggio
    counts_matrix <- counts(dds)
    
    # Extract normalized counts
    normalized_counts <- counts(dds, normalized=TRUE)
    
    # Subset colData to include only the desired columns
    selected_colData <- colData(dds)[c("molecular_subtype", "disease_state")]
    
    # Ensure colData has the correct rownames corresponding to the sample names
    rownames(colData) <- colData$sample_geo_accession
    
    # Check if colData and disease_state are correctly defined
    if (!"disease_state" %in% colnames(colData)) {
      stop("The colData dataframe does not contain a 'disease_state' column.")
    }
    
    # Check the unique values in disease_state column
    print("Unique values in disease_state:")
    print(unique(colData$disease_state))
    
    # Define control and case samples based on colData$disease_state
    control <- colData$sample_geo_accession[colData$disease_state == "non-tumor"]
    case <- colData$sample_geo_accession[colData$disease_state == "HCC"]
    
    # # Debugging: Check if the sample names match
    # print("Control samples:")
    # print(control)
    # print("Case samples:")
    # print(case)
    
    # Normalize counts
    normalized_counts <- counts(dds, normalized=TRUE)
    
    # Subset the data to keep only the top 10000 most variable genes
    topVarGenes <- head(order(rowVars(normalized_counts), decreasing=TRUE), 10000)
    data <- normalized_counts[topVarGenes, ]
    
    # # Debugging: Check column names in data
    # print("Data column names:")
    # print(colnames(data))
    
    # Define samples as control or case
    samples <- ifelse(colnames(data) %in% control, "non-tumor", ifelse(colnames(data) %in% case, "HCC", NA))
    
    # # Debugging: Check if all samples are correctly classified
    # print("Samples classified:")
    # print(samples)
    
    # Remove NA samples if there are any
    valid_samples <- !is.na(samples)
    data <- data[, valid_samples]
    samples <- samples[valid_samples]
    
    annotation <- data.frame(SampleType = samples)
    rownames(annotation) <- colnames(data)
    
    # Define annotation colors
    annotation_colors <- list(SampleType = c(`non-tumor` = "green", `HCC` = "red"))
    
    # Define the color scheme for the heatmap
    colorbar <- colorRampPalette(colors = c("blue", "blue1", "blue2", "black", "yellow2", "yellow1", "yellow"))(100)
    
    # Save the objects
    save(dds, res, counts_matrix, sampleDists, sampleDistMatrix, colNames, normalized_counts, control, samples, annotation, annotation_colors, colorbar, cpm, data, selected_colData, file = "stored_objects_GSE113617.RData")
  }
}
