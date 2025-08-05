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
infer_sex_RNA <- function(raw_counts,metadata){
# raw_counts -> 
# metadata -> 
# we will have a count matrix, so we need to lookup the different genes
metadata$sex <- NA

#we have different samples (S) and Genes (G) in a matrix S x G.
# so for each sample in the metadata table, we want to check the sex

# need to initialize this dataframe reading one of the files randomly, since we need only the gene_id
all_samples_counts <- read.table("/data/resources/GEO/GSE135251/GSM3998229_152-Ann-Daly_S3.counts.txt.gz", sep="\t", header=F)
names(all_samples_counts) <- c("GENE_ID","counts")
all_samples_counts$counts <- NULL

base_path_govaere <- "/data/resources/GEO/GSE135251"

for (sample in govaere_clinical$Sample_geo_accession){
    current_description <- subset(govaere_clinical, Sample_geo_accession == sample)$Sample_description
    # read the corresponding file
    current_sample_path <- paste0(base_path_govaere,"/",sample,"_", current_description,".counts.txt.gz")
    current_sample_counts <- read.table(current_sample_path, sep="\t",header=F)
    names(current_sample_counts) <- c("GENE_ID",sample)
    # We want to check who is male and who is a female, so we check for the read counts of some genes: 
    # ENSG00000184895 -> SRY
    # ENSG00000129864 -> VCY
    # ENSG00000169789 -> PRY
    # ENSG00000183878 -> UTY
    current_SRY <- subset(current_sample_counts, GENE_ID == "ENSG00000183878")
    if( current_SRY[,2] == 0){
      #the sample is female,so we will add the female sex
      govaere_clinical[which(govaere_clinical$Sample_geo_accession == sample),]$sex <- "female"
    }else{
      #the sample is male, so we will assign the male sex
      govaere_clinical[which(govaere_clinical$Sample_geo_accession == sample),]$sex <- "male"
    }
    # recursively merge all the dataset together
    all_samples_counts <- merge(current_sample_counts,all_samples_counts, by="GENE_ID")
}

# need to clean a little bit the table
all_samples_counts <- all_samples_counts[(grep("^ENSG",all_samples_counts$GENE_ID)),]
govaere_clinical$sex <- as.factor(govaere_clinical$sex)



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
