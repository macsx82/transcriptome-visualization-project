#infer sex info from microarray data
infer_sex_microarray <- function(platform,eset){
# platform <- "affy_hg_u133_plus_2"
# eset <- current_raw.data
# eset <- current_normalized.data
current_platform_lookup_term <- paste0("with_",platform)
#first, get the Y probe list for the current platform	
library(biomaRt)
library(massiR)
mart <- useMart('ensembl', dataset="hsapiens_gene_ensembl")
filters <- listFilters(mart)
attributes <- listAttributes(mart)
gene.attributes <- getBM(mart=mart, values=TRUE,filters=c(current_platform_lookup_term),
attributes= c(platform, "entrezgene_id", "chromosome_name", "start_position", "end_position", "strand"))

#Remove the probes mapped to multiple genomic regions:
unique.probe <- subset(gene.attributes, subset=!duplicated(gene.attributes[,1]))
#Select the probes that correspond to y chromosome genes:
y.unique <- subset(unique.probe, subset=unique.probe$chromosome_name == "Y")

# Get the probe id's as row.names in the format for massiR analysis:
current_platform_probes <- data.frame(row.names=y.unique[,c(platform)])

#start sex inference with the current expression set object
eset.select.out <- massi_select(eset, current_platform_probes)
eset.results <- massi_cluster(eset.select.out)
# Get the sex for each sample from the massi_cluster results
eset.sample.results <- data.frame(eset.results[[2]])
sexData <- data.frame(eset.sample.results[c("ID", "sex")])
# Extract the order of samples in the ExpressionSet and match with results
eset.names <- colnames(exprs(eset))
# match the sample order in massiR results to the same as the ExpressionSet object
sexData <- sexData[match(eset.names, sexData$ID),]
# create an annotatedDataFrame to add to ExpressionSet
# pData <- new("AnnotatedDataFrame", data = sexData)
# add the annotatedDataFrame to the Expressionset as phenoData
# phenoData(eset) <- pData
#add the information to the current eset in a more simple way
eset[['sex']] <- sexData$sex

return(eset)
}


#infer sex from gene expression data
# infer_sex_RNA <- function(raw_counts,metadata){
infer_sex_RNA <- function(SE_obj){
  # SE_obj<-Boonstra_new_GSE274114
  raw_counts <- assay(SE_obj)
  metadata <- colData(SE_obj)
  # raw_counts <- merged_SE_counts
  # metadata <- merged_SE_meta
  # we will have a count matrix, so we need to lookup the different genes
  colData(SE_obj)$sex <- NA

  #we have different samples (S) and Genes (G) in a matrix S x G.
  # so for each sample in the metadata table, we want to check the sex
  samples_list <- rownames(colData(SE_obj))

  for (sample in samples_list){
    # sample <- samples_list[1]
    # get the count from the matrix
    current_sample_counts <- raw_counts[,c(sample)]
    # names(current_sample_counts) <- c("GENE_ID",sample)
    # We want to check who is male and who is a female, so we check for the read counts of some genes: 
    # ENSG00000184895 -> SRY
    # ENSG00000129864 -> VCY
    # ENSG00000169789 -> PRY
    # ENSG00000183878 -> UTY
    # ENSG00000229807 -> XIST
    # ENSG00000067646 -> ZFY
    # ENSG00000114374 -> USP9Y
    # ENSG00000067048 -> DDX3Y

    # y_genes <- c("ENSG00000183878","ENSG00000184895","ENSG00000129864","ENSG00000169789","ENSG00000067646","ENSG00000114374","ENSG00000067048")
    # y_genes <- c("ENSG00000183878", "ENSG00000229807")
    xist_genes <- c("ENSG00000229807")
    uty_genes <- c("ENSG00000183878")
    PRY_genes <- c("ENSG00000169789")
    SRY_genes <- c("ENSG00000184895")
    VCY_genes <- c("ENSG00000129864")
    ZFY_genes <- c("ENSG00000067646")
    USP9Y_genes <- c("ENSG00000114374")
    DDX3Y_genes <- c("ENSG00000067048")


    # get the Y chromosome related genes counts for this sample
    y_genes_counts <- sum(current_sample_counts[which(names(current_sample_counts) %in% y_genes)])
    xist_genes_counts <- sum(current_sample_counts[which(names(current_sample_counts) %in% xist_genes)])
    uty_genes_counts <- sum(current_sample_counts[which(names(current_sample_counts) %in% uty_genes)])
    # colData(SE_obj)[which(rownames(colData(SE_obj)) == sample),]$sex_xist <- ifelse(xist_genes_counts >= 20, "female","male")
    # colData(SE_obj)[which(rownames(colData(SE_obj)) == sample),]$sex_uty <- ifelse(uty_genes_counts <= 20, "female","male")
    colData(SE_obj)[which(rownames(colData(SE_obj)) == sample),]$sex <- ifelse(uty_genes_counts <= 20, "female","male")
    # colData(SE_obj)[which(rownames(colData(SE_obj)) == sample),]$sex <- ifelse(xist_genes_counts >= 20, "female","male")
    # if(metadata[which(rownames(metadata) == sample),]$group == "BOO"){
    print(paste0(sample,">>>> Y: ",y_genes_counts,"; XIST: ",xist_genes_counts ))
    # print(paste0(sample,">>>> UTY: ",uty_genes_counts,"; XIST: ",xist_genes_counts ))
    # }
  }

  return(SE_obj)
}
