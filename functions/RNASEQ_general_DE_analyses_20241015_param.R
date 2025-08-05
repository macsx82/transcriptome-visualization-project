#########################################################################################################
# Script to analyse the third batch of RNA-data for Coline and Mirjam's project
library("BiocParallel")
library("dplyr")
library("pheatmap")
library("RColorBrewer")
library(ape)
library(ashr)
library(biomaRt)
library(broom)
library(DBI)
library(dendsort)
library(DESeq2)
library(edgeR)
library(ggfortify)
library(ggplot2)
library(ggpubr)
library(ggrepel)
# library(ICGCtoolsR)
library(maftools)
library(MultiAssayExperiment)
library(org.Hs.eg.db)
library(scales)
library(SummarizedExperiment)
library(TCGAbiolinks)
library(tidyverse)
library(viridis)
library(rstatix)
library(sva)
library(furrr)
# library(ComplexHeatmap)
#R script to read and check a couple of thing on geomx dsp data
library(ggalluvial)
library(future)

#########################################################################################################
# Source useful functions and define options
set.seed(42)
#FIRST load the common functions and packages wrapper
source(paste0(Sys.getenv("R_SCRIPTS_HOME"),"/WRAPPERS/general_wrapper_rnaseq_DE_and_others.R"))

#########################################################################################################
# Define input arguuments
# inputfolder <- "/scratch/share/cocca/RNA-SEQ/PROCESSING/VINC/20231122_1538/3.DESeq2"
# base_out <- getwd()
# dataset_name <- strftime(Sys.time(),"%Y%m%d_%H%M")
args <- commandArgs(trailingOnly=TRUE)
# test if there is at least one argument: if not, return an error
if (length(args) < 2) {
    # stop("At least one argument must be supplied (input file path).", call.=FALSE)
    stop("At least 3 argument must be supplied: 
                    - input file path: full file path
                    - metadata file path: complete file path, has to be tab separated and with an header and contain a column called 'condition',
                    - [ log2 fold change threshold (default to 0.6) ]
                    - [ base out path (default to cwd)].", call.=FALSE)
# } else if (length(args)==1) {
#     # default output folder
#     # args[2] = "out.txt"
#     inputFilePath <- args[1]
#     base_out <- getwd()
    #use the current date toi assign the dataset name, if not specified
    # dataset_name <- strftime(Sys.time(),"%Y%m%d_%H%M")
} else if (length(args)==2){
    inputFilePath <- args[1]
    user_metadata <- args[2]
    lfcthr <- 0.6 #set to default values
    base_out <- getwd() #set to default values

} else if (length(args)==3){
    inputFilePath <- args[1]
    user_metadata <- args[2]
    lfcthr <- args[3]
    base_out <- getwd()
    # base_out <- args[2]
    # dataset_name <- strftime(Sys.time(),"%Y%m%d_%H%M")

} else if (length(args)==4){
    inputFilePath <- args[1]
    user_metadata <- args[2]
    lfcthr <- args[3]
    base_out <- args[4]
    # current_date <- strftime(Sys.time(),"%Y%m%d_%H%M")
    # dataset_name <- args[3]
}
#  else if (length(args)==3){
#     inputFilePath <- args[1]
#     user_metadata <- args[2]
#     base_out <- args[3]
#     # current_date <- strftime(Sys.time(),"%Y%m%d_%H%M")
#     # dataset_name <- args[3]
# }
print("###################################")
print(paste0("Parameter inputFilePath: ",inputFilePath))
print(paste0("Parameter user_metadata: ",user_metadata))
print(paste0("Parameter lfcthr: ",lfcthr))
print(paste0("Parameter base_out: ",base_out))
print("###################################")
########################################################################
# base_out <- getwd()
out_folders <- create_standard_out_folders(base_out)
#########################################################################################################
# Get gene info from biomaRt to generate conversion tables
conversion_tables <- biomartConversionTables(base_out)
#genes only
genes <- conversion_tables[[1]]
geneid2symbol_ENSG <- genes[,c("hgnc_symbol","ensembl_gene_id")]
colnames(geneid2symbol_ENSG) <- c("symbol","ensembl_gene_id")
#table to retrieve alias names
genes_alias <- conversion_tables[[2]]
########################################################################
#Now let's start with the comparisons!! 
# lfcthr <- 0.4

# First we load the RSEM counts, extracted from the REVERSE strand
# base_path <- "/scratch/cocca/RNA_SEQ/PROCESSING/CLB_DATA/20240807_1157/2.RSEM/counts"

#we will use the fixed file with removed ribosomal proteins/genes
# raw_data_table <- paste0(base_path,"/all.tsv")
raw_data_table <- inputFilePath
raw_data <- read.table(raw_data_table,header=T, sep="\t")

# we need to do a little cleaning on the header
colnames(raw_data) <- gsub("X\\.scratch1\\.cocca\\.RNA\\.SEQ\\.PROCESSING\\.CLB_DATA\\.20240807_1157\\.2RSEM\\.(.*)\\.[0-9]+genesresults","\\1",colnames(raw_data))

#########################################################################################################
# Load the metadata containing only the samples we actually want to use for teh analyses
# metaData <- read.table("/home/cocca/analyses/RNA-seq/data_analyses/MIRJAM/meta_data/metaData_b3.tsv", header=T,sep="\t")
metaData <- read.table(user_metadata, header=T,sep="\t")
#first we need to sanitize the sample names: they have to contain only . instead of -
rownames(metaData) <- gsub("-",".",metaData$sample_name)
metaData$sample_name <- gsub("-",".",metaData$sample_name)
 
# add batch information
metaData$batch <- 3

#################################################################################################################
# Now select only the samples we need from the count matrix
# Perform all the previous operations only on the new dataset
raw_data_matrix <- raw_data[,c("gene", rownames(metaData))]
all(colnames(raw_data_matrix)[2:length(colnames(raw_data_matrix))] == rownames(metaData))
#################################################
# We need to check and calculate DE genes in different classes, so we could generate some kind of iterative process
# IN THIS CASE WE ARE CONSIDERING ALL AS BIOLOGICAL REPLICATES
#Construct DESEQDataSet Object
raw_current_dds <- DESeqDataSetFromMatrix(countData=raw_data_matrix,
                             colData=metaData,
                             design=~condition,
                             tidy = TRUE
                             )
#sort factor levels
raw_current_dds$condition <- factor(raw_current_dds$condition)

#pre filter the data with a STRINGENT FILTERING 
nrow(raw_current_dds)
# [1] 62703
# keep genes with a total count of 10 or higher (LENIENT FILTER)
keep <- rowSums(counts(raw_current_dds)) >= 10
# keep genes with at least 5 samples with a count of 10 or higher (STRINGENT FILTER)
# keep <- rowSums(counts(raw_current_dds) >= 10) >= 5
raw_current_dds <- raw_current_dds[keep,]
nrow(raw_current_dds)
# nrow(raw_current_dds[keep,])
# [1] 21410

#######################################################################################################
#Data normalization test
vsdata <- vst(raw_current_dds, blind=FALSE)
rld <- rlog(raw_current_dds, blind=FALSE)

raw_current_dds <- estimateSizeFactors(raw_current_dds)
df <- bind_rows(
    as_data_frame(log2(counts(raw_current_dds, normalized=TRUE)[, 1:2]+1)) %>% mutate(transformation = "log2(x + 1)"),
    as_data_frame(assay(vsdata)[, 1:2]) %>% mutate(transformation = "vst"),as_data_frame(assay(rld)[, 1:2]) %>% mutate(transformation = "rlog"))

colnames(df)[1:2] <- c("x", "y")
# lvls <- c("log2(x + 1)", "vst")
lvls <- c("log2(x + 1)", "vst", "rlog")
df$transformation <- factor(df$transformation, levels=lvls)

pl <- ggplot(df, aes(x = x, y = y))
pl <- pl + geom_hex(bins = 80)
pl <- pl + coord_fixed()
pl <- pl + facet_grid( . ~ transformation)
ggsave(filename=paste0(out_folders$plot_out,"/01_Normalization_test.pdf"),plot=pl)
#######################################################################################################
#Data normalization for plots
raw_current_dds.vsd <- vst(raw_current_dds, blind=FALSE)
# Now perform the standard DE analyses with DEseq
# Now we’re ready to run DESEQ function!!!
raw_current_dds <- DESeq(raw_current_dds,parallel=TRUE,BPPARAM=MulticoreParam(10))
# > resultsNames(raw_current_dds)
# resultsNames(raw_current_dds)
# [1] "Intercept"                  "condition_EPZ_vs_DMSO"      "condition_ThiametG_vs_DMSO"
######################################################################################################
# Just for qc purpose, get genes data for our silenced genes
silenced_genes_list <- c('EZH2','OGT','EHMT2',"MYC","CTNNB1","OGA","LGALS3","LGALS12")
silenced_genes <- subset(genes,hgnc_symbol %in% silenced_genes_list)$ensembl_gene_id

silenced_dds <- raw_current_dds[rownames(raw_current_dds) %in% silenced_genes]
silenced_dds.vsd <- raw_current_dds.vsd[rownames(raw_current_dds.vsd) %in% silenced_genes]

# Plot boxplots of the selected genes
#convert to tibble and use the gene symbols
current_norm_counts <- assay(silenced_dds.vsd) %>% data.frame() %>% rownames_to_column(var="gene_id") %>% as_tibble()
current_norm_counts_reshaped <- current_norm_counts %>% gather(colnames(current_norm_counts)[2:length(colnames(current_norm_counts))],key = "samplename", value = "normalized_counts")
# add meta data for plotting
# We need to convert ALL - (dashes) to . (dots) ,since in the previous passage, this happens on the norm counts samples ids
current_metaData <- data.frame(id=gsub("-","\\.",rownames(colData(silenced_dds.vsd))), group=colData(silenced_dds.vsd)[,"condition"])
current_norm_counts_reshaped_meta <- inner_join(current_metaData, current_norm_counts_reshaped, by=c("id" = "samplename"))

# Plot boxplots for all genes
#now add SYMBOLS!!
print("ADDING MISSING GENE SYMBOL FIELD....")
current_norm_counts_reshaped_meta <- merge(subset(genes,hgnc_symbol %in% silenced_genes_list),current_norm_counts_reshaped_meta, by.y="gene_id",by.x="ensembl_gene_id",all.y=TRUE)

# relevel factors
current_norm_counts_reshaped_meta$group <- factor(current_norm_counts_reshaped_meta$group)

pl <- ggboxplot(current_norm_counts_reshaped_meta, x = "hgnc_symbol", y = "normalized_counts", fill="group")
pl <- pl + facet_wrap(.~ hgnc_symbol , ncol=3, scale="free")
pl <- pl + scale_color_viridis(name="Group" , discrete=TRUE)
pl <- pl + scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))
pl <- pl + ggtitle(paste0("Normalized counts for the target genes"))
pl <- pl + ylab("VST Normalized counts")
pl <- pl + theme(axis.text.x=element_text(size = rel(1.8)))
pl <- pl + xlab("")
pl <- pl + theme_bw()
pl <- pl + theme(axis.title= element_text(size=rel(1.8)))
pl <- pl + theme(plot.title= element_text(size=rel(1.8),hjust=0.5, face="bold"))
pl <- pl + theme(axis.text.x = element_text(angle = 45, hjust = 1,size = rel(1.8)))
pl <- pl + theme(axis.text.y=element_text(size = rel(1.8)))
ggsave(filename=paste0(out_folders$plot_out,"/02_BOXPLOT_target_genes.pdf"),plot=pl,dpi=600,width=14, height=14)

######################################################################################################
# Add a PCA plots of all samples
plot_prefix <- paste0(out_folders$plot_out,"/03_ALL_condition")
#test pca with different normalizations with a CUSTOM plotPCA function
source(paste0(base_r_scripts,'/DESeq2plotPCAcustom.R'))
# pca_all <- plotPCA(raw_current_dds.vsd, intgroup="condition", returnData=TRUE,ntop=10000)
pca_all <- plotPCAcustom(raw_current_dds.vsd, intgroup="condition", returnData=TRUE,ntop=10000,nPC=10)

# want to add some labels
# pca_all$replicate <- gsub("Lione\\.HepG2\\..+\\.","",pca_all$name)
pca_all$replicate <- gsub(".[a-z,A-Z,0-9]*\\.([0-9]+)","\\1",pca_all$name)
#and plot 4 PC
pc_comp <- list(c(1,2),c(1,3),c(2,3),c(3,4))
for (pc_couple in pc_comp){
    print(pc_couple)
    pl <- ggplot(pca_all, aes(x=get(paste0("PC",pc_couple[1])),y=get(paste0("PC",pc_couple[2])), color=condition))
    # pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
    pl <- pl + geom_point(size=4, aes(shape=replicate))
    pl <- pl + scale_color_viridis(name="Group" , discrete=TRUE)
    # pl <- pl + stat_ellipse(type="norm", linetype=2)
    pl <- pl + ylab(paste0("PC",pc_couple[2]," (", round(attr(pca_all,'percentVar')[pc_couple[2]]*100,2),"%)"))
    pl <- pl + xlab(paste0("PC",pc_couple[1]," (", round(attr(pca_all,'percentVar')[pc_couple[1]]*100,2),"%)"))
    pl <- pl + theme_bw()
    pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
    pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
    ggsave(filename=paste0(plot_prefix,"_PCA",paste(pc_couple,collapse=""),"_plot_standard.pdf"),plot=pl,width = 7, height = 4)
}


# get results for different conditions comparison, extracting data for all different combinations
# we define the name of the current variable we are using for the comparison
current_variable <- "condition"
current_var_levels <- levels(colData(raw_current_dds)[,current_variable])
combos <- as.matrix(expand.grid(current_var_levels,current_var_levels))
# remove combo with duplicate conditions
combos <- subset(combos, combos[,1] != combos[,2])
design_formula <- as.formula(paste0("~", current_variable))

# go through all combinations
for(i in c(1:nrow(combos))){
    # i=1
    #use only the non duplicated comparisons
    if(combos[i,1] !=combos[i,2]){
        state_1 <- combos[i,1]
        state_2 <- combos[i,2]
        print(paste0("Current contrast: ", current_variable, " => ", state_1," vs ", state_2))
        ####################################################################################################
        # define the current Deseq objects SUBSETTING IT AT THE BEGINNING
        metaData_b3 <- subset(metaData, metaData[,current_variable]==state_1 | metaData[,current_variable] == state_2)
        c_raw_data_matrix <- raw_data[,c(rownames(metaData_b3))]
        all(colnames(c_raw_data_matrix)[1:length(colnames(c_raw_data_matrix))] == rownames(metaData_b3))
        #################################################
        # We need to check and calculate DE genes in different classes, so we could generate some kind of iterative process
        # IN THIS CASE WE ARE CONSIDERING ALL AS BIOLOGICAL REPLICATES
        #Construct DESEQDataSet Object
        current_dds <- DESeqDataSetFromMatrix(countData=c_raw_data_matrix,
                                     colData=metaData_b3,
                                     design=design_formula,
                                     tidy = FALSE
                                     )
        #pre filter the data with a STRINGENT FILTERING in this first analysis
        nrow(current_dds)
        # [1] 62703
        # keep genes with a total count of 10 or higher (LENIENT FILTER)
        keep <- rowSums(counts(current_dds)) >= 10
        # keep genes with at least 5 samples with a count of 10 or higher (STRINGENT FILTER)
        # keep <- rowSums(counts(raw_current_dds) >= 10) >= 5
        nrow(current_dds[keep,])
        current_dds <- current_dds[keep,]
        # [1] 18341

        #######################################################################################################
        #Data normalization for plots
        current_dds.vsd <- vst(current_dds, blind=FALSE)
        # Now perform the standard DE analyses with DEseq
        # Now we’re ready to run DESEQ function!!!
        current_dds <- DESeq(current_dds,parallel=TRUE,BPPARAM=MulticoreParam(10))
        ####################################################################################################
        # define the current contrast
        current_contrast <- c(current_variable, state_1, state_2)
        #define out folders
        current_contrast_out <- paste0(base_out,"/",current_variable,"_",state_1,"_vs_",state_2)
        #create the folder only if it doesnt exist already
        current_contrast_folder <- create_standard_out_folders(current_contrast_out)

        print("Extract results")
        # extract results and write tables
        current_dds.res <- results(current_dds, contrast = current_contrast, alpha =0.05)
        # we set the LFC threshold to 0.6 because we want to see what is significantly DE if we take into account a Null hipothesis of 0.6 instead of 0
        current_dds.resLFC06 <- results(current_dds, contrast = current_contrast, lfcThreshold=0.6, alpha =0.05)
        # current_dds.resLFC06 <- results(current_dds, contrast = c("Status","T","NT"),lfcThreshold=0.6, alpha =0.05)
        #we also want to apply the log fold change shrink method
        current_dds.shrink_res <- lfcShrink(current_dds,res=current_dds.res, contrast=current_contrast, type="ashr")

        #write the tables for each comparison and different LFC threshold testing adding gene symbols
        current_dds.res_df <- add_column(as.data.frame(current_dds.res),gene_id =row.names(as.data.frame(current_dds.res)),.before =1 )
        # add gene symbols
        current_dds.res_df <-(merge(current_dds.res_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,8,2,3,4,5,6,7)])
        rownames(current_dds.res_df) <- current_dds.res_df$gene_id
        
        current_dds.resLFC06_df <- add_column(as.data.frame(current_dds.resLFC06),gene_id =row.names(as.data.frame(current_dds.resLFC06)),.before =1 )
        # add gene symbols
        current_dds.resLFC06_df <-(merge(current_dds.resLFC06_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,8,2,3,4,5,6,7)])
        rownames(current_dds.resLFC06_df) <- current_dds.resLFC06_df$gene_id
        
        current_dds.shrink_res_df <- add_column(as.data.frame(current_dds.shrink_res),gene_id =row.names(as.data.frame(current_dds.shrink_res)),.before =1 )
        # add gene symbols
        current_dds.shrink_res_df <-(merge(current_dds.shrink_res_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,7,2,3,4,5,6)])
        rownames(current_dds.shrink_res_df) <- current_dds.shrink_res_df$gene_id


        write.table(current_dds.res_df, file=paste0(current_contrast_folder$table_out,"/DE_condition_",state_1,"_vs_",state_2,".txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
        write.table(current_dds.resLFC06_df, file=paste0(current_contrast_folder$table_out,"/DE_LFC06_condition_",state_1,"_vs_",state_2,".txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
        write.table(current_dds.shrink_res_df, file=paste0(current_contrast_folder$table_out,"/DE_LFCSHRINK_condition_",state_1,"_vs_",state_2,".txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

        #write the tables for significant genes for each comparison and different LFC threshold testing
        write.table(subset(current_dds.res_df, padj < 0.05), file=paste0(current_contrast_folder$table_out,"/DE_condition_",state_1,"_vs_",state_2,"_sig.txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
        write.table(subset(current_dds.resLFC06_df, padj < 0.05), file=paste0(current_contrast_folder$table_out,"/DE_LFC06_condition_",state_1,"_vs_",state_2,"_sig.txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
        write.table(subset(current_dds.shrink_res_df, padj < 0.05), file=paste0(current_contrast_folder$table_out,"/DE_LFCSHRINK_condition_",state_1,"_vs_",state_2,"_sig.txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

        #add to the selected result set, the proper variables to plot significant values on the box plot
        current_dds.shrink_res_df$.y. <- "normalized_counts"
        # Those are the compared groups from the contrast we used
        current_dds.shrink_res_df$group1 <- state_1
        current_dds.shrink_res_df$group2 <- state_2
        # The number of observation for each group
        current_dds.shrink_res_df$n1 <- nrow(subset(colData(current_dds), get(current_variable) == state_1))
        current_dds.shrink_res_df$n2 <- nrow(subset(colData(current_dds), get(current_variable) == state_2))

        #################################
        # add service plots for the main results, not LFC0.6 corrected
        print("Start service plots")
        ann_colors <- list(group = c(state_1 = "#009E73",state_2 = "#F0E442"))
        names(ann_colors$group) <- c(state_1,state_2)
        plot_prefix <- paste0(current_contrast_folder$plot_out,"/04_condition_",state_1,"_vs_",state_2)
        # service_plots(current_dds.shrink_res,current_dds.vsd,paste0("MIRJAM_condition_",state_1,"_vs_",state_2),current_variable)
        # in the pca dataset, we only want samples of the category we are comparing
        # clean_current_dds.vsd <- current_dds.vsd[, current_dds.vsd[,current_variable] %in% c(state_1,state_2)]
        clean_current_dds.vsd <- current_dds.vsd[, colnames(current_dds.vsd) %in% rownames(subset(colData(current_dds.vsd),get(current_variable) %in% c(state_1,state_2)))]
        # clean_current_dds.vsd <- current_dds.vsd[, colnames(current_dds.vsd) %in% subset(colData(current_dds.vsd),get(current_variable) %in% c(state_1,state_2))$Sample_geo_accession]
        # clean_current_dds.vsd <- subset(current_dds.vsd, colnames(current_dds.vsd) %in% subset(colData(current_dds.vsd),get(current_variable) %in% c(state_1,state_2))$Sample_geo_accession)
        all(colnames(clean_current_dds.vsd) == rownames(colData(clean_current_dds.vsd)))
        # all(colnames(clean_current_dds.vsd) == colData(clean_current_dds.vsd)$Sample_geo_accession)

        service_plots(current_dds.shrink_res_df,clean_current_dds.vsd,plot_prefix,current_variable,ann_colors)
        #################################
        # Plot boxplots and heatmaps for all the combinations only for the significantly DE genes
        # Since we want to get more significant results, we will do two sets of plots.
        # 1) The first for the test without lfch filtering, thus showing if there are significant deviations from the 0 LFCH
        # 2) the second using the 0.6 lfch filtered tests, so we show if there are significant deviations from the 0.6 LFC baseline
        list_DE_res <- data.frame(
        results_DF=c("current_dds.shrink_res_df","current_dds.resLFC06_df"),
        results_name=c("SHRINK_DE_res","LFC06_DE_res")
        )
        for(row_n in 1:nrow(list_DE_res) ){
            # row_n=1
            de_results_name <- list_DE_res[row_n,"results_name"]
            de_results <- list_DE_res[row_n,"results_DF"]
            current_DE_results <- get(de_results)
            print("##############################")
            print(paste("Start list plots for the",de_results_name,"dataset"))
            print("##############################")
            # create the lists for the different plots using the gene id
            # removing all genes without SYMBOL!!
            # de_genes <- subset(current_DE_results,abs(log2FoldChange) > 0.6 & padj <= 0.05)[,c("gene_id","symbol","log2FoldChange")]
            de_genes <- current_DE_results %>% filter(abs(log2FoldChange) > lfcthr & padj <= 0.05 & symbol != "") %>% dplyr::select(c("gene_id","symbol","log2FoldChange"))
            all_genes <- current_DE_results %>% filter(symbol != "") %>% dplyr::select(c("gene_id","symbol"))
            names(de_genes) <- c("ensembl_gene_id","symbol","log2FoldChange")
            names(all_genes) <- c("ensembl_gene_id","symbol")
            # collect all lists we want to use
            # list_subset <- data.frame(
            #         clean_list=c("de_genes","all_genes"),
            #         subset_name=c("ALL_DE_genes","ALL_genes")
            #         )
            list_subset <- data.frame(
                    clean_list=c("all_genes"),
                    subset_name=c("ALL_genes")
                    )
            
            # add one folder layer
            current_DE_results_folder <- create_standard_out_folders(paste0(current_contrast_out,"/",de_results_name))
  
            list_plots("clean_current_dds.vsd",list_subset,current_variable,current_DE_results,current_DE_results_folder$table_out,current_DE_results_folder$plot_out,ann_colors,"ensembl_gene_id",make_boxplots = FALSE)
            # Plot log fold change barplot for all the combinations
            # print("Start LFC barplots")
            # lfc_plots("clean_current_dds.vsd",list_subset,current_variable,current_DE_results,current_contrast_table_out,current_contrast_plots_out,ann_colors,"ensembl_gene_id",make_boxplots = TRUE)
            print("Start volcano plots")
            for(row_n in 1:nrow(list_subset)){
                # row_n=1
                c_r_list_name <- list_subset[row_n,"subset_name"]
                c_r_list <- list_subset[row_n,"clean_list"]
                current_list_plot_name <- paste0(current_DE_results_folder$plot_out,"/05_VOLCANO_condition_",state_1,"_vs_",state_2,"_",c_r_list_name,"_FC_all_lists.pdf")
                # rna_volcano(get(c_r_list)[,c(1,2)],current_DE_results,current_list_plot_name,"ensembl_gene_id","gene_id", all_names=FALSE)
                rna_volcano(get(c_r_list)[,c(1,2)],current_DE_results,current_list_plot_name,"ensembl_gene_id","gene_id", all_names=names(ann_colors$group))
            }
            ##############################################################################################################################
            # Enrichment analyses
            # 1) an enrichment analysis, with GO or KEGG
            # in this case we only want the symbol, and we want this to be done only on DE genes....
            current_list_enrich_table_prefix <- paste0(current_DE_results_folder$table_out,"/ENRICH_condition_",state_1,"_vs_",state_2)
            current_list_enrich_plot_prefix <- paste0(current_DE_results_folder$plot_out,"/06_ENRICH_condition_",state_1,"_vs_",state_2)
            #GO enrichment
            kegg_analysis_tmpjb %<-% kegg_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
            #KEGG enrichment
            go_analysis_tmpjb %<-% go_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
            #MsigDB enrichment
            msig_enrich_analysis_tmpjb %<-% msigdb_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
            
            # 2) a proper GSEA analysis!!
            current_list_gsea_table_prefix <- paste0(current_DE_results_folder$table_out,"/GSEA_condition_",state_1,"_vs_",state_2)
            current_list_gsea_plot_prefix <- paste0(current_DE_results_folder$plot_out,"/07_GSEA_condition_",state_1,"_vs_",state_2)
            go_kegg_gsea(current_DE_results[,c(1,4)],current_list_gsea_table_prefix,current_list_gsea_plot_prefix,generate_plot=TRUE)
            
            # 3) repeat but separately for up and down regulated genes
            #here we have the entrez ids!!!
            # 2) a proper GSEA analysis
            # current_list_gsea_table_prefix <- paste0(current_out_folders$table_out,"/GSEA_condition_",current_contrast_name)
            # current_list_gsea_plot_prefix <- paste0(current_out_folders$plot_out,"/015_GSEA_condition_",current_contrast_name)
            # go_kegg_gsea(de_genes_toptable_PTvT[,c("GeneID","log2FoldChange")],current_list_gsea_table_prefix,current_list_gsea_plot_prefix,generate_plot=TRUE, keytype="ENTREZID")

            # 3) repeat but separately for up and down regulated genes
            for(de_regulation_case in c("UP","DOWN")){
                if(de_regulation_case == "UP"){
                  # de_results_geomx_PTvT_splitted <- de_genes_toptable_PTvT %>% filter(log2FoldChange > 0.4)
                  de_genes_splitted <- de_genes %>% filter(log2FoldChange > 0)
                } else {
                  de_genes_splitted <- de_genes %>% filter(log2FoldChange < 0)
                  # de_results_geomx_PTvT_splitted <- de_genes_toptable_PTvT %>% filter(log2FoldChange < -0.4)
                }
                # 1) an enrichment analysis, with GO or KEGG
                # in this case we only want the symbol, and we want this to be done only on DE genes....
                current_list_enrich_table_prefix_split <- paste0(current_DE_results_folder$table_out,"/ENRICH_condition_",state_1,"_vs_",state_2, "_",de_regulation_case)
                current_list_enrich_plot_prefix_split <- paste0(current_DE_results_folder$plot_out,"/08_ENRICH_condition_",state_1,"_vs_",state_2, "_",de_regulation_case)
            
                #GO enrichment
                all_ont <- c("BP","MF","CC")
                foreach(i=1:length(all_ont) ) %dopar% {
                current_ont <- all_ont[i]
                  print(paste0("launching: ", current_ont ))
                  source(paste0(general_functions,"/GO_KEGG_enrichment_analyses.R"))
                  go_enrich(de_genes_splitted[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix_split,current_list_enrich_plot_prefix_split,n_to_show=20,gene_key="SYMBOL", c_ont=current_ont)
                }
                #KEGG enrichment
                kegg_enrich(de_genes_splitted[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix_split,current_list_enrich_plot_prefix_split,n_to_show=20,gene_key="SYMBOL")

                #MsigDB enrichment
                all_msig <- c("H",paste0("C",seq(1,7)))
                foreach(j=1:length(all_msig) ) %dopar% {
                  current_msig <- all_msig[j]
                  print(paste0("launching: ", current_msig ))
                  source(paste0(general_functions,"/GO_KEGG_enrichment_analyses.R"))
                  msigdb_enrich(de_genes_splitted[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix_split,current_list_enrich_plot_prefix_split,n_to_show=20,gene_key="SYMBOL", c_ont=current_msig)
                }
            }
        }
    }
}

##########################################################################################################################################

 
