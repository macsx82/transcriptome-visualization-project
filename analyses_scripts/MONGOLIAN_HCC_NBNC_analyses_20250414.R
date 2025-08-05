# read RNA MONGOLIAN_HCC_dataset_analyses_20230706 data and perform normalization to extract information for relevant genes

# In this case we want to use dataset coming from GEO, in particular the datasets:
# GSE144269: (Candia et al.) The genomic landscape of Mongolian hepatocellular carcinoma

# but we want the code to be flexible enough to use other dataset also....
library(GEOquery)
#########################################################################################################
# lfcthr <- c_lfcthr
#set input and output folders
# base_out <- getwd()
# get supplementary files from GEO
current_geo_dataset <- "GSE144269"
# base_geo_folder <- "/data/resources/GEO"
###########################################################################################################################################################
# To do only once! need to setup a way to check for file existence
current_geo_dataset.data <- fetch_GEO_data(current_geo_dataset)

# getGEOSuppFiles(current_geo_dataset, makeDirectory=TRUE, baseDir=base_geo_folder)
# untar files
# untar(paste0(base_geo_folder,"/",current_geo_dataset,"/",current_geo_dataset,"_RAW.tar"), exdir=paste(base_geo_folder,current_geo_dataset,"CEL",sep="/"))
###########################################################################################################################################################
#recover the current dataset as ExpressionSet and to map the probes to gene names/ids and get clinical info
# curent_geo_dataset.data <- getGEO(current_geo_dataset, filename=paste0(base_geo_folder,"/",current_geo_dataset,"/",current_geo_dataset,"_series_matrix.txt.gz"))
# to map the probes to gene names/ids
# current_geo_dataset.data <- getGEO(current_geo_dataset,destdir=paste(base_geo_folder,current_geo_dataset,sep="/"),AnnotGPL=TRUE,getGPL=TRUE, GSEMatrix = TRUE)

# current_geo_data_name <- paste0(current_geo,"_df")
# current_geo_data_pheno_name <- paste0(current_geo,"_pheno_df")
# current_geo_data_raw_name <- paste0(current_geo,"_raw_data")
# # current_geo_expression <- getGeneExpressionFromGEO(current_geo_dataset, retrieveGeneSymbols=FALSE, verbose = TRUE)
# # current_geo_supp <- getGEOSuppFiles(current_geo_dataset)

# current_geo_data_raw_file <- paste(base_geo_folder,current_geo_dataset,"GSE144269_RSEM_GeneCounts.txt.gz",sep="/")
# current_geo_dataset_raw.data <- read.table(current_geo_data_raw_file, header=TRUE, sep="\t")


#option 1:

#  Get some clinical information/samples information
current_pheno.data <- colData(current_geo_dataset.data)
# Read some additional clinical information for all samples to be put in the meta data
user_metadata <- "/data/resources/GEO/GSE144269/41467_2020_18186_MOESM4_ESM.csv"
current_clinical.data <- read.csv(user_metadata, header=TRUE, sep="\t")

# current_clinical.data.filtered <- current_clinical.data %>% filter(HBV == "Yes" & HCV == "No" & HDV== "No")
browser()
#select columns from metadata to create the deseq object
current_pheno_df <- current_pheno.data %>% as.data.frame() %>% dplyr::select(title,tumor.non.tumor.ch1) %>%
                    dplyr::rename(sample_name = "title") %>%
                    dplyr::rename(tissue = "tumor.non.tumor.ch1") %>%
                    transform(sample_name=sub(".*\\[([^][]+)].*","\\1",sample_name))

# and fix rownames
# rownames(current_pheno_df) <- current_pheno_df$sample_name

# #fix the count matrix layout
# current_geo_dataset_raw.data[c("ensembl_gene_id","symbol")] <- str_split_fixed(current_geo_dataset_raw.data$entrez_id,"\\|",2)
# current_geo_dataset_raw.data$ensembl_gene_id <- gsub("\\.*","",current_geo_dataset_raw.data$ensembl_gene_id)
# rownames(current_geo_dataset_raw.data) <- current_geo_dataset_raw.data$ensembl_gene_id
# # create a conversion table to be used later
# current_geo_dataset_ens2symbol <- current_geo_dataset_raw.data[c("ensembl_gene_id","symbol")] 
# current_geo_dataset_raw.data$ensembl_gene_id <-NULL
# current_geo_dataset_raw.data$symbol <-NULL
# current_geo_dataset_raw.data$entrez_id <-NULL

# #some sanity check
# # making sure the row names in colData matches to column names in counts_data
# all(colnames(current_geo_dataset_raw.data) %in% rownames(current_pheno_df))
# all(colnames(current_geo_dataset_raw.data) == rownames(current_pheno_df))
# # [1] FALSE
# # Need to sort the count matrix accorting to the pheno data
# current_geo_dataset_raw.data <- current_geo_dataset_raw.data[,c(rownames(current_pheno_df))]
# # they are in the same order now!
# all(colnames(current_geo_dataset_raw.data) == rownames(current_pheno_df))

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

#######################################################################################################
# define design formula
current_variable <- "tissue"

if(exists("all_custom_covariates")){
  # current_covariate <- c("patient")
  design_formula <- as.formula(paste0("~",paste(all_custom_covariates, collapse="+"),"+",current_variable))
} else {
  design_formula <- as.formula(paste0("~ ",current_variable))
}
#get variable levels for comparisons
current_var_levels <- levels(as.factor(metaData[,c(current_variable)]))
combos <- as.matrix(expand.grid(current_var_levels,current_var_levels))
combos <- subset(combos, combos[,1] != combos[,2])
#######################################################################################################
# Create Deseq object

raw_current_dds <- DESeqDataSetFromMatrix(countData=current_active_data_matrix,
                        colData=metaData,
                        design=design_formula,
                        tidy=FALSE)

#pre filter the data.
nrow(raw_current_dds)
# [1] 26874
# keep genes with a total count of 10 or higher
keep <- rowSums(counts(raw_current_dds)) >= 10
# keep genes with at least 5 samples with a count of 10 or higher
# keep <- rowSums(counts(current_dds_hbv_nt) >= 10) >= 5
raw_current_dds <- raw_current_dds[keep,]
nrow(raw_current_dds)
# [1] 23712

#######################################################################################################
#Data normalization test
raw_current_dds.vsd <- vst(raw_current_dds, blind=FALSE)
# vsdata <- vst(raw_current_dds, blind=FALSE)
# rld <- rlog(raw_current_dds, blind=FALSE)

raw_current_dds <- estimateSizeFactors(raw_current_dds)
df <- bind_rows(
    as_data_frame(log2(counts(raw_current_dds, normalized=TRUE)[, 1:2]+1)) %>% mutate(transformation = "log2(x + 1)"),
    as_data_frame(assay(raw_current_dds.vsd)[, 1:2]) %>% mutate(transformation = "vst")
                  # ,as_data_frame(assay(rld)[, 1:2]) %>% mutate(transformation = "rlog")
                  )

colnames(df)[1:2] <- c("x", "y")
lvls <- c("log2(x + 1)", "vst")
# lvls <- c("log2(x + 1)", "vst", "rlog")
df$transformation <- factor(df$transformation, levels=lvls)

pl <- ggplot(df, aes(x = x, y = y))
pl <- pl + geom_hex(bins = 80)
pl <- pl + coord_fixed()
pl <- pl + facet_grid( . ~ transformation)
ggsave(filename=paste0(current_plots_out,"/Normalization_test.pdf"),plot=pl)
#######################################################################################################
# Add a PCA plots of all samples
plot_prefix <- paste0(current_plots_out,"/03_ALL_condition")
#test pca with different normalizations with a CUSTOM plotPCA function
source(paste0(base_r_scripts,'/DESeq2plotPCAcustom.R'))
# pca_all <- plotPCA(raw_current_dds.vsd, intgroup="condition", returnData=TRUE,ntop=10000)
pca_all <- plotPCAcustom(raw_current_dds.vsd, intgroup=c("tissue"), returnData=TRUE,ntop=10000,nPC=10)

# want to add some labels
# pca_all$replicate <- gsub("Lione\\.HepG2\\..+\\.","",pca_all$name)
# pca_all$replicate <- gsub(".[a-z,A-Z,0-9]*\\..*([0-9]+)$","\\1",pca_all$name)
#and plot 4 PC
pc_comp <- list(c(1,2),c(1,3),c(2,3),c(3,4))
for (pc_couple in pc_comp){
    print(pc_couple)
    pl <- ggplot(pca_all, aes(x=get(paste0("PC",pc_couple[1])),y=get(paste0("PC",pc_couple[2])), color=tissue))
    # pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
    # pl <- pl + geom_point(size=4, aes(shape=gender))
    pl <- pl + geom_point(size=4)
    pl <- pl + scale_color_viridis(name="Group" , discrete=TRUE)
    # pl <- pl + stat_ellipse(type="norm", linetype=2)
    pl <- pl + ylab(paste0("PC",pc_couple[2]," (", round(attr(pca_all,'percentVar')[pc_couple[2]]*100,2),"%)"))
    pl <- pl + xlab(paste0("PC",pc_couple[1]," (", round(attr(pca_all,'percentVar')[pc_couple[1]]*100,2),"%)"))
    pl <- pl + theme_bw()
    pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
    pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
    ggsave(filename=paste0(plot_prefix,"_PCA",paste(pc_couple,collapse=""),"_plot_standard.pdf"),plot=pl,width = 7, height = 4)
}

#remove the useless raw_data object, to save some memory
rm(raw_current_dds)
rm(raw_current_dds.vsd)
gc()

# #################################################
#source the standard workflow script for deseq
source(paste0(Sys.getenv("R_SCRIPTS_HOME"),"/RNA-lookup/standard_deseq2_wf.R"))

