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
#################################################################
set.seed(42)

#################################################################
current_geo_dataset <- "GSE144269"
# now we need to grab the button that we pressed
if(c_wf$wf_selected== "load_meta_data_only"){
  # Check if objects are already stored
  # Load stored objects if they exist
  if (file.exists(paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_NBNC_metaData.RData"))) {
    print("Loading cached metadata")
    load(paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_NBNC_metaData.RData"))
  } else {
    #we clicked on the load meta data button, so we just want to have a look at the meta data available to define the design formula and then run the analysis
    # get supplementary files from GEO
    print("Loading metadata")
   
    if (file.exists(paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_geo_raw_data.RData"))) {
      load(paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_geo_raw_data.RData"))
    } else {
      current_geo_dataset.data <- fetch_GEO_data(current_geo_dataset,paste0(default_resources_path))
    }

    #  Get some clinical information/samples information
    current_pheno.data <- colData(current_geo_dataset.data)
    # Read some additional clinical information for all samples to be put in the meta data
    user_metadata <- paste0(default_resources_path,"/",current_geo_dataset,"/41467_2020_18186_MOESM4_ESM.csv")
    current_clinical.data <- read.csv(user_metadata, header=TRUE, sep="\t")

    # current_clinical.data.filtered <- current_clinical.data %>% filter(HBV == "Yes" & HCV == "No" & HDV== "No")
    #select columns from metadata to create the deseq object
    current_pheno_df <- current_pheno.data %>% as.data.frame() %>% dplyr::select(title,tumor.non.tumor.ch1) %>%
                        dplyr::rename(sample_name = "title") %>%
                        dplyr::rename(tissue = "tumor.non.tumor.ch1") %>%
                        transform(sample_name=sub(".*\\[([^][]+)].*","\\1",sample_name))

    # Now fix the clinical data adding the same sample name
    current_clinical.data <- current_clinical.data %>% transform(Patient.ID=paste0("HDV_",Patient.ID))

    # from pheno data we need to clean the sample name and add the sample id to retrieve the data from the count matrix
    current_pheno_df$patient <- gsub("(HDV_\\d+)\\w_.+","\\1",current_pheno_df$sample_name)
    current_pheno_df$sample_id <- rownames(current_pheno_df)

    #Merge clinical pheno to create the meta data for the deseq object
    complete_metaData <- merge(current_pheno_df,current_clinical.data, by.x="patient",by.y="Patient.ID", all.x=TRUE)
    rownames(complete_metaData) <- complete_metaData$sample_id

    #get only samples for condition we need
    metaData <- complete_metaData %>%
                filter((HBV == "No" & HCV == "No" & HDV== "No") & Cirrhosis != "Yes" )
                # filter((HBV == "No" & HCV == "No" & HDV== "No"))

    # from raw counts (and convert to integer to be used in DESeq2) fixing also rownames to Ensemble gene ids
    current_active_data_matrix <- round(assay(current_geo_dataset.data)[!is.na(rowData(current_geo_dataset.data)$EnsemblGeneID),rownames(metaData)]) %>% as.data.frame()
    current_active_data_matrix$gene_id <- rowData(current_geo_dataset.data)[rownames(current_active_data_matrix),c("EnsemblGeneID")]
    # now remove duplicates and fix the rownames to ensemble genes ids
    current_active_data_matrix <- current_active_data_matrix %>% group_by(gene_id) %>%
                                 filter(n() == 1) %>% ungroup() %>% as.data.frame()

    rownames(current_active_data_matrix) <- current_active_data_matrix$gene_id
    current_active_data_matrix$gene_id <- NULL

    # Create an object to keep colnames to be able to stratify the analysis
    # Create an object to keep colnames to be used to create the design formula
    selected_variables <- colnames(metaData)
    # define the metadata to show
    selected_colData <- metaData

    #save meta data processing locally
    save(metaData,selected_variables,selected_colData,
        file = paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_NBNC_metaData.RData"))

    save(current_geo_dataset.data,
        file = paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_geo_raw_data.RData"))
    
  }

} else if (c_wf$wf_selected == "full_analysis") {
  # Check if objects are already stored
  if (file.exists(paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_NBNC_analyses.RData"))) {
  # Load stored objects if they exist
    print("Loading cached analyses results")
    load(paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_NBNC_analyses.RData"))
  } else {
    # Perform the analysis if objects are not stored
    print("Running full analysis")
    # get supplementary files from GEO
    #avoid downloading data if we already loaded the meta data or run the analyses 
    if (file.exists(paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_geo_raw_data.RData"))) {
      load(paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_geo_raw_data.RData"))
    } else {
      current_geo_dataset.data <- fetch_GEO_data(current_geo_dataset,paste0(default_resources_path))
    }

    #  Get some clinical information/samples information
    current_pheno.data <- colData(current_geo_dataset.data)
    # Read some additional clinical information for all samples to be put in the meta data
    user_metadata <- paste0(default_resources_path,"/",current_geo_dataset,"/41467_2020_18186_MOESM4_ESM.csv")
    current_clinical.data <- read.csv(user_metadata, header=TRUE, sep="\t")

    # current_clinical.data.filtered <- current_clinical.data %>% filter(HBV == "Yes" & HCV == "No" & HDV== "No")
    #select columns from metadata to create the deseq object
    current_pheno_df <- current_pheno.data %>% as.data.frame() %>% dplyr::select(title,tumor.non.tumor.ch1) %>%
                        dplyr::rename(sample_name = "title") %>%
                        dplyr::rename(tissue = "tumor.non.tumor.ch1") %>%
                        transform(sample_name=sub(".*\\[([^][]+)].*","\\1",sample_name))

    # Now fix the clinical data adding the same sample name
    current_clinical.data <- current_clinical.data %>% transform(Patient.ID=paste0("HDV_",Patient.ID))

    # from pheno data we need to clean the sample name and add the sample id to retrieve the data from the count matrix
    current_pheno_df$patient <- gsub("(HDV_\\d+)\\w_.+","\\1",current_pheno_df$sample_name)
    current_pheno_df$sample_id <- rownames(current_pheno_df)

    #Merge clinical pheno to create the meta data for the deseq object
    complete_metaData <- merge(current_pheno_df,current_clinical.data, by.x="patient",by.y="Patient.ID", all.x=TRUE)
    rownames(complete_metaData) <- complete_metaData$sample_id

    #get only samples for condition we need
    metaData <- complete_metaData %>%
                filter((HBV == "No" & HCV == "No" & HDV== "No") & Cirrhosis != "Yes" )
                # filter((HBV == "No" & HCV == "No" & HDV== "No"))

    # from raw counts (and convert to integer to be used in DESeq2) fixing also rownames to Ensemble gene ids
    current_active_data_matrix <- round(assay(current_geo_dataset.data)[!is.na(rowData(current_geo_dataset.data)$EnsemblGeneID),rownames(metaData)]) %>% as.data.frame()
    current_active_data_matrix$gene_id <- rowData(current_geo_dataset.data)[rownames(current_active_data_matrix),c("EnsemblGeneID")]
    # now remove duplicates and fix the rownames to ensemble genes ids
    current_active_data_matrix <- current_active_data_matrix %>% group_by(gene_id) %>%
                                 filter(n() == 1) %>% ungroup() %>% as.data.frame()

    rownames(current_active_data_matrix) <- current_active_data_matrix$gene_id
    current_active_data_matrix$gene_id <- NULL

    # Create an object to keep colnames to be able to stratify the analysis
    # Create an object to keep colnames to be used to create the design formula
    selected_variables <- colnames(metaData)

    #######################################################################################################
    # define design formula
    # check length of the design formula variables selected
   
    all_custom_covariates <- input$custom_design
    current_variable <- all_custom_covariates[length(all_custom_covariates)]

    # if(exists("all_custom_covariates")){
    if(length(all_custom_covariates > 1 )){
      # current_covariate <- c("patient")
      # design_formula <- as.formula(paste0("~",paste(all_custom_covariates, collapse="+"),"+",current_variable))
      design_formula <- as.formula(paste0("~",paste(all_custom_covariates, collapse="+")))
    } else {
      # design_formula <- as.formula(paste0("~ ",current_variable))
      design_formula <- as.formula(paste0("~ ",all_custom_covariates))
    }
    # get variable levels for comparisons and set the reference we defined in the interface
    # input$reference_condition is the reference we want to use for the comparisons
    ref_state <- input$reference_condition
    metaData[,c(current_variable)] <- as.factor(metaData[,c(current_variable)])
    metaData[,c(current_variable)] <- relevel(metaData[,c(current_variable)], ref = ref_state)
    # current_var_levels <- levels(as.factor(metaData[,c(current_variable)]))
    # combos <- as.matrix(expand.grid(current_var_levels,current_var_levels))
    # combos <- subset(combos, combos[,1] != combos[,2])

    #######################################################################################################
    # Create Deseq object
    raw_current_dds <- DESeqDataSetFromMatrix(countData=current_active_data_matrix,
                            colData=metaData,
                            design=design_formula,
                            tidy=FALSE)

    #pre filter the data.
    nrow(raw_current_dds)
    # [1] 26874
    # Apply different filters based on the saples number.
    # We will use a more lenient filter if we have lte 25 samples
    if(length(colnames(raw_current_dds)) <= 30){
      # keep genes with a total count of 10 or higher (LENIENT FILTER - or if n<=30 samples size)
      print("N<=30, applying lenient gene filtering....")
      keep <- rowSums(counts(raw_current_dds)) > 10
      nrow(raw_current_dds[keep,])
    } else {
      # keep genes with at least half of the samples with a count of 10 or higher (STRINGENT FILTER - or if n>30 samples size)
      print("N>30, applying stringent gene filtering....")
      keep <- rowSums(counts(raw_current_dds) >= 10) >= round(length(colnames(raw_current_dds))/2)
      nrow(raw_current_dds[keep,])
    }

    #filter the raw data to create the analysis dataset
    current_dds <- raw_current_dds[keep,]
    nrow(current_dds)
    # [1] 23712

    #######################################################################################################
    #Data normalization for plots
    current_dds.vsd <- vst(current_dds, blind=FALSE)
    # Now perform the standard DE analyses with DEseq
    # Now we’re ready to run DESEQ function!!!
    current_dds <- DESeq(current_dds,parallel=TRUE,BPPARAM=MulticoreParam(10))
    ####################################################################################################
    # define the current contrast, selecting the reference and state2 values. We will use the reference specified.
    # 
    state_2 <- setdiff(levels(colData(current_dds)[,c(current_variable)]) , ref_state)
    current_contrast <- c(current_variable, ref_state, state_2)
    #define out folders
    # current_contrast_out <- paste0(current_out_paths$base_out,"/",current_variable,"_",ref_state,"_vs_",state_2)
    #we perform the comparison between the experimental group of samples
    current_dds.res <- results(current_dds, contrast = current_contrast, alpha =0.05)
    # we set the LFC threshold to 0.6 because we want to see what is significantly DE if we take into account a Null hipothesis of 0.6 instead of 0
    lfcthr <- as.numeric(input$lfcthr)
    current_dds.resLFC06 <- results(current_dds, contrast = current_contrast, lfcThreshold=lfcthr, alpha =0.05)
    # current_dds.resLFC06 <- results(current_dds, contrast = c("Status","T","NT"),lfcThreshold=0.6, alpha =0.05)
    #we also want to apply the log fold change shrink method
    current_dds.shrink_res <- lfcShrink(current_dds,res=current_dds.res, contrast=current_contrast, type="ashr")

    # Add the Gene symbol column, assuming that all the results are with ENSEMBL gene ids 
    current_dds.res_df <- add_column(as.data.frame(current_dds.res),gene_id =row.names(as.data.frame(current_dds.res)),.before =1 )
    # Standard results
    current_dds.res_df <-(merge(current_dds.res_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,8,2,3,4,5,6,7)])
    rownames(current_dds.res_df) <- current_dds.res_df$gene_id

    # LFC06 filtered results
    current_dds.resLFC06_df <- add_column(as.data.frame(current_dds.resLFC06),gene_id =row.names(as.data.frame(current_dds.resLFC06)),.before =1 )
    current_dds.resLFC06_df <-(merge(current_dds.resLFC06_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,8,2,3,4,5,6,7)])
    rownames(current_dds.resLFC06_df) <- current_dds.resLFC06_df$gene_id

    # LFC shrinked results
    current_dds.shrink_res_df <- add_column(as.data.frame(current_dds.shrink_res),gene_id =row.names(as.data.frame(current_dds.shrink_res)),.before =1 )
    current_dds.shrink_res_df <-(merge(current_dds.shrink_res_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,7,2,3,4,5,6)])
    rownames(current_dds.shrink_res_df) <- current_dds.shrink_res_df$gene_id

    # add the gene symbols also to all deseq objects.
    rowData(current_dds.vsd)$ensembl_gene_id <- rownames(rowData(current_dds.vsd))
    rowData(current_dds.vsd)$symbol <- left_join(as.data.frame(rowData(current_dds.vsd)),geneid2symbol_ENSG,by = c("ensembl_gene_id" = "ensembl_gene_id")) %>% dplyr::pull(symbol)

    rowData(current_dds)$ensembl_gene_id <- rownames(rowData(current_dds))
    rowData(current_dds)$symbol <- left_join(as.data.frame(rowData(current_dds)),geneid2symbol_ENSG,by = c("ensembl_gene_id" = "ensembl_gene_id")) %>% dplyr::pull(symbol)
    #is useful for visualization and ranking of genes. It is more useful visualize the MA-plot for the shrunken log2 fold changes, 
    #which remove the noise associated with log2 fold changes from low count genes without requiring arbitrary filtering thresholds.
    counts_matrix <- counts(current_dds)
    
    ##################################################################################################3
    # Calculate pairwise distance between samples based on gene expression
    # we are doing a MIN-MAX NORMALIZATION, just for plotting purposes
    # then calculate the spearman correlation between samples based on normalized VST expression
    # finally calculate the euclidean distance between samples
    # Convert the distance object to a matrix
    sampleDists <- dist(cor(t(apply(assay(current_dds.vsd),1,min_max_norm)),method="spearman"))
    sampleDistMatrix <- as.matrix(sampleDists)
    # sampleDistMatrix <- as.matrix(sampleDists[!rowSums(!is.finite(sampleDists)),])
    # sampleDistMatrix <- as.matrix(sampleDists)
    ##################################################################################################3
    # sampleDists <- dist(t(assay(current_dds)))
    # Subset colData to include only the desired columns
    # selected_colData <- colData(current_dds)[c("sample_geo_accession",current_variable)]
    selected_colData <- colData(current_dds)
    
    # Ensure colData has the correct rownames corresponding to the sample names
    # rownames(colData) <- colData$sample_geo_accession
    
    # Check if colData and tissues_subtype are correctly defined
    # if (!"tissues_subtype" %in% colnames(colData)) {
    #   stop("The colData dataframe does not contain a 'tissues_subtype' column.")
    # }
    
    # # Check the unique values in tissues_subtype column
    # print("Unique values in tissues_subtype:")
    # print(unique(colData$tissues_subtype))
    
    # Define control and case samples based on colData$tissues_subtype
    case <- colData(current_dds)$sample_id[colData(current_dds)[,c(current_variable)] == ref_state]
    control <- colData(current_dds)$sample_id[colData(current_dds)[,c(current_variable)] == state_2]
    
    # Get normalized counts for heatmaps 
    normalized_counts <- assay(current_dds.vsd)
    # normalized_counts <- counts(current_dds.vsd, normalized=TRUE)
    
    # Extract CPM
    # browser()
    cpm <- cpm(current_dds)

    # Subset the data to keep only the top 10000 most variable genes
    topVarGenes <- head(order(rowVars(normalized_counts), decreasing=TRUE), 10000)
    topVarGenes_table <- normalized_counts[topVarGenes, ]
    
    # Debugging: Check column names in data
    print("Data column names:")
    print(colnames(topVarGenes_table))
    
    # Define samples as control or case
    samples <- ifelse(colnames(topVarGenes_table) %in% control, state_2, ifelse(colnames(topVarGenes_table) %in% case, ref_state, NA))
    
    # # Debugging: Check if all samples are correctly classified
    # print("Samples classified:")
    # print(samples)
    
    # Remove NA samples if there are any
    valid_samples <- !is.na(samples)
    topVarGenes_table <- topVarGenes_table[, valid_samples]
    samples <- samples[valid_samples]
    
    annotation <- data.frame(SampleType = samples)
    rownames(annotation) <- colnames(topVarGenes_table)
    
    # Define annotation colors
    annotation_colors <- list(SampleType = c(ref_state = col_pop(ref_state),state_2 = col_pop(state_2)))
    names(annotation_colors$SampleType) <- c(ref_state,state_2)

    # # Define the color scheme for the heatmap
    # colorbar <- colorRampPalette(colors = c("blue", "blue1", "blue2", "black", "yellow2", "yellow1", "yellow"))(100)
    colNames <- colnames(selected_colData)

    # Assuming 'current_dds.shrink_res' is your DESeq2 results object
    # generateVolcanoPlot(current_dds.shrink_res, title = 'Volcano Plot', subtitle = 'DE Analysis (L2FC shrinked)', caption = 'DESeq2 Results')
    generateVolcanoPlot(current_dds.shrink_res_df, title = 'Volcano Plot', subtitle = 'DE Analysis (L2FC shrinked)', caption = 'DESeq2 Results')

    # Save the objects we need to recover analyses results
    save(metaData,selected_variables,current_variable,raw_current_dds,current_dds,current_dds.vsd,
        ref_state, state_2,current_dds.res,current_dds.resLFC06,current_dds.shrink_res,topVarGenes_table,
        current_dds.res_df,current_dds.resLFC06_df,current_dds.shrink_res_df,
        counts_matrix,
        sampleDists,
        sampleDistMatrix,
        colNames,
        normalized_counts,
        control,
        samples,
        annotation,
        annotation_colors,
        # colorbar,
        cpm,
        selected_colData, file = paste0(default_saved_analyses_path,"stored_objects_",current_geo_dataset,"_NBNC_analyses.RData"))
  }
}
