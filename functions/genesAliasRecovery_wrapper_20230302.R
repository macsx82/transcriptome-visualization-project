#This is a function to use to recover genes ENSG IDs when using alias symbols
#
# TODO:
# - refine the way we get the matching aliases, to maximise the output
# - output the aliases columns we used, to keep track

aliasRecovery <- function(gene_list,base_out){
    ############################################################################################
    #load packages
    library(biomaRt)
    library(DBI)
    library(org.Hs.eg.db)
   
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
    for (missing_genes in c("genes_gene_list_na")) {
        # missing_genes <- "genes_gene_list_na"
        current_missing <- get(missing_genes)
        queryGeneNames <- unique(current_missing$symbol)
        # subset to get the results checking if the alias symbols (column 2) contains my query genes
        # than get the alyas name and the currently used symbol
        result <- genes_aliasSymbol[which(genes_aliasSymbol[,2] %in% queryGeneNames),c(5,2)]
        #get the ids from xavier conversion list
        # current_merge <- merge(result,geneid2symbol, by.x="alias_symbol", by.y="symbol", all.x=T)
        assign(paste0(missing_genes,"_alias"), result)
    }
    # now,remove all NA from the merged datasets since we need to add back the info from the alias name lookup
    genes_gene_list_clean <-(genes_gene_list[!is.na(genes_gene_list$ensembl_gene_id),])

    #now get the alias fixes, keeping only the alias symbol as SYMBOL and ENSGID. We could also have to remove the genes without ENSG_ID
    genes_gene_list_na_alias_clean <- merge(genes_gene_list_na_alias,geneid2symbol_ENSG,by.x="symbol",all.x=TRUE)[,c(2,3)]
    colnames(genes_gene_list_na_alias_clean) <- c("symbol","ensembl_gene_id")
    genes_gene_list_na_alias_clean <- genes_gene_list_na_alias_clean[!is.na(genes_gene_list_na_alias_clean$ensembl_gene_id),]
    
    #generate a merged list for volcano plots
    all_genes_gene_list <- rbind(genes_gene_list_clean,genes_gene_list_na_alias_clean)

}
