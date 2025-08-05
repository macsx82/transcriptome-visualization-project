# Wrapper script to generate conversion tables and objects useful for conversion between genes ids
library(biomaRt)
library(DBI)
library(org.Hs.eg.db)
library(tidyverse)

biomartConversionTables <- function(base_out,getTranscripts=FALSE){
    #########################################################################################################
    # Get gene info from biomaRt
    if(!file.exists(paste0(base_out,'/genes_ENSG.txt'))) {
        # ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
        ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
        normal.chroms <- c(1:22, "X", "Y", "M")

        genes <- getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position","ensembl_gene_id","strand","entrezgene_id"),
                              mart = ensembl)
        #                       filters = c("chromosome_name","chromosome_name"),
        #                       # values = list(normal.chroms),mart = ensembl)
        #########################################################################################################
        # since at 20/03/2025 the filters/values parameters are not working as supposed, weneed to apply the filtering by chromosome name after the extraction
        # of the whole genes table
        genes <- subset(genes,chromosome_name %in% normal.chroms)
        #########################################################################################################
        #add also TSS info
        genes$TSS <- ifelse( genes$strand == "1", genes$start_position, genes$end_position )
        #remove duplicates by ensembl gene ID
        genes <- genes[!duplicated(genes$ensembl_gene_id),]
        #write this table
        write.table(genes, paste0(base_out,'/genes_ENSG.txt'),sep="\t",quote = FALSE, row.names = FALSE, col.names = TRUE)

    }else{
        genes <- read.table(paste0(base_out,'/genes_ENSG.txt'),sep="\t",header=TRUE)
    }
    #########################################################################################################
    # load supporting information
    # load the annotation database
    # use sql to get alias table and gene_info table (contains the symbols)
    # first open the database connection
    if(!file.exists(paste0(base_out,'/alias_ENSG.txt'))){
        dbCon <- org.Hs.eg_dbconn()
        # write your SQL query
        sqlQuery <- 'SELECT * FROM alias, gene_info WHERE alias._id == gene_info._id;'
        # execute the query on the database
        aliasSymbol <- dbGetQuery(dbCon, sqlQuery)
        colnames(aliasSymbol) <- c("A_id","alias_symbol","G_id","gene_name","symbol")

        #create a joint ensemble + alias, adding the alias column to all the ensemble genes
        #> dim(genes_aliasSymbol)
        # [1] 157168     13
        genes_aliasSymbol <- left_join(aliasSymbol,genes,by = c("symbol" = "hgnc_symbol"))
        write.table(genes_aliasSymbol, paste0(base_out,'/alias_ENSG.txt'),sep="\t",quote = TRUE, row.names = FALSE, col.names = TRUE)

    } else{
        genes_aliasSymbol <- read.table(paste0(base_out,'/alias_ENSG.txt'),sep="\t",header=TRUE)
    }
    #########################################################################################################
    # check if we want to get also a trancript/gene table 
    if(getTranscripts==TRUE){
        ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", host="https://useast.ensembl.org")
        normal.chroms <- c(1:22, "X", "Y", "M")

        # genes <- getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position","ensembl_gene_id","hgnc_id","strand","entrezgene_accession"),
        # genes <- getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position","ensembl_gene_id","hgnc_id","strand"),
        # genes <- getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position","ensembl_gene_id","hgnc_id","strand","entrezgene_accession","refseq_mrna"),
        # genes <- getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position","ensembl_gene_id","strand","entrezgene_accession","refseq_mrna"),
        transcripts <- getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position","ensembl_gene_id","strand","entrezgene_id","ensembl_transcript_id"),
                              filters = c("chromosome_name"),
                              values = list(normal.chroms),mart = ensembl)
        #add also TSS info
        transcripts$TSS <- ifelse( transcripts$strand == "1", transcripts$start_position, transcripts$end_position )
        #remove duplicates by ensembl transcript ID
        transcripts <- transcripts[!duplicated(transcripts$ensembl_transcript_id),]
        # We dont want this table to be written
        #write this table
        # write.table(genes, paste0(base_out,'/genes_ENSG.txt'),sep="\t",quote = FALSE, row.names = FALSE, col.names = TRUE)
        return(list(genes,genes_aliasSymbol, transcripts))
    } else {

    return(list(genes,genes_aliasSymbol))
    }
}

#This is a function to use to recover genes ENSG IDs when using alias symbols
#
# TODO:
# - refine the way we get the matching aliases, to maximise the output
# - output the aliases columns we used, to keep track

aliasRecovery <- function(gene_list,base_out){
    ############################################################################################
    #load packages
    # library(biomaRt)
    # library(DBI)
    # library(org.Hs.eg.db)
   
    #########################################################################################################
    # run the conversion table creation function
    conversion_tables <- biomartConversionTables(base_out)
    genes <- conversion_tables[[1]]
    genes_aliasSymbol <- conversion_tables[[2]]
    #########################################################################################################
    # generate conversion for ensembl IDs
    # geneid2symbol_ENSG <- merge(geneid2symbol,genes, by.x='symbol',by.y='hgnc_symbol')[,c("symbol","id_gene","ensembl_gene_id")]
    geneid2symbol_ENSG <- genes[,c("hgnc_symbol","ensembl_gene_id")]
    colnames(geneid2symbol_ENSG) <- c("symbol","ensembl_gene_id")

    #########################################################################################################
    #add ENSG ids to the loaded gene list
    genes_gene_list <- merge(gene_list,geneid2symbol_ENSG, by="symbol", all.x=T)
    # genes_gene_list <- subset(geneid2symbol_ENSG, symbol %in% gene_list)
    #there are a some missing genes, due to the use of an alias instead of the current used symbol
    # need to get them and use the correct name. Get the missing data for each subset, which have a 
    # ensembl_gene_id NA values
    genes_gene_list_na <- genes_gene_list[is.na(genes_gene_list$ensembl_gene_id),]

    # set up the query genes to get the currently used symbols
    # for (missing_genes in c("genes_gene_list_na")) {
    #     # missing_genes <- "genes_gene_list_na"
    #     current_missing <- get(missing_genes)
    queryGeneNames <- unique(genes_gene_list_na$symbol)
    # subset to get the results checking if the alias symbols (column 2) contains my query genes
    # than get the alyas name and the currently used symbol
    # result <- genes_aliasSymbol[which(genes_aliasSymbol[,2] %in% queryGeneNames),c(5,2)]
    #get the ids from xavier conversion list
    # current_merge <- merge(result,geneid2symbol, by.x="alias_symbol", by.y="symbol", all.x=T)
    # assign(paste0(missing_genes,"_alias"), result)
    genes_gene_list_na_alias <- genes_aliasSymbol[which(genes_aliasSymbol[,2] %in% queryGeneNames),c(5,2)]
    # }
    # now,remove all NA from the merged datasets since we need to add back the info from the alias name lookup
    genes_gene_list_clean <-(genes_gene_list[!is.na(genes_gene_list$ensembl_gene_id),])

    #now get the alias fixes, keeping only the alias symbol as SYMBOL and ENSGID. We could also have to remove the genes without ENSG_ID
    #in addition, we also want the ALIAS, with the correct ENSG, in this fixed list
    # genes_gene_list_na_alias_clean <- merge(genes_gene_list_na_alias,geneid2symbol_ENSG,by.x="symbol",all.x=TRUE)[,c(2,3)]
    genes_gene_list_na_alias_clean <- merge(genes_gene_list_na_alias,geneid2symbol_ENSG,by.x="symbol",all.x=TRUE) %>%
                                        pivot_longer(-ensembl_gene_id, values_drop_na = T, names_to = NULL, values_to = 'symbol') %>% as.data.frame()

    # colnames(genes_gene_list_na_alias_clean) <- c("symbol","ensembl_gene_id")
    genes_gene_list_na_alias_clean <- genes_gene_list_na_alias_clean[!is.na(genes_gene_list_na_alias_clean$ensembl_gene_id),]

    #generate a merged list for volcano plots
    all_genes_gene_list <- rbind(genes_gene_list_clean,genes_gene_list_na_alias_clean)

}