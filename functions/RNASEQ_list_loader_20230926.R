#TODO: this has to become a wapper to load lists and recover and fix gene name aliases, assuming we always have gene symbols
load_list_rna <- function(base_out,list_assigned_name,list_file, list_gene_id_field){
    #define the list assigned name, provide the list file to load, define also if the list content is symbol or ensembl gene id
    if (is.null(list_gene_id_field) || length(list_gene_id_field) != 1L || !list_gene_id_field %in% c("symbol", "ensembl_gene_id")) {
        stop("'list_gene_id_field' argument must be one of: 'symbol','ensembl_gene_id'")
    }
    #load the list and add the header
    current_list_table <- read.table(list_file,sep=" ", header=F)
    colnames(current_list_table) <- c(list_gene_id_field)

    #now, based on the different gene field type, we can generate the joint list with ENSG and SYMBOLS.
    # If we have ensembl gene ids, we just need to retrieve the assigned symbol
    if (list_gene_id_field == 'ensembl_gene_id'){
        # define the merging field to use to add the information from the gene conversion table
        current_match_field <- "ensembl_gene_id"
    } else if (list_gene_id_field == 'symbol'){
        # define the merging field to use to add the information from the gene conversion table
        current_match_field <- "hgnc_symbol"
    }

    # load and create all data for conversion and so on
    #########################################################################################################
    # Get gene info from biomaRt
    # ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl", mirror = "uswest")
    if(!file.exists(paste0(base_out,'/genes_ENSG.txt'))) {
        ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
        normal.chroms <- c(1:22, "X", "Y", "M")

        # genes <- getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position","ensembl_gene_id","hgnc_id","strand","entrezgene_accession"),
        genes <- getBM(c("hgnc_symbol", "chromosome_name", "start_position", "end_position","ensembl_gene_id","hgnc_id"),
                              filters = c("chromosome_name"),
                              values = list(normal.chroms),mart = ensembl)
        #write this table
        write.table(genes, paste0(base_out,"/genes_ENSG.txt"),sep="\t",quote = FALSE, row.names = FALSE, col.names = TRUE)

    }else{
        genes <- read.table(paste0(base_out,"/genes_ENSG.txt"),sep="\t",header=TRUE)
    }

    geneid2symbol_ENSG_original <- genes[,c("hgnc_symbol","ensembl_gene_id")]
    colnames(geneid2symbol_ENSG_original) <- c("symbol","ensembl_gene_id")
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
        genes_aliasSymbol <- left_join(aliasSymbol,genes,by = c("symbol" = "hgnc_symbol"))
        #> dim(genes_aliasSymbol)
        # [1] 150359     10
        write.table(genes_aliasSymbol, paste0(base_out,"/alias_ENSG.txt"),sep="\t",quote = TRUE, row.names = FALSE, col.names = TRUE)

    } else{
        genes_aliasSymbol <- read.table(paste0(base_out,"/alias_ENSG.txt"),sep="\t",header=TRUE)
    }

    #################################################
    # load supporting information
    # this is a particular case in which we need to use an additional conversion table 
    # First add information to the data generated from Xavier
    # get gene symbols mapping with the internal ids used in the old analysis from Xavier
    # place stuff into consistent paths across different hosts
    # to etract information from the old analyses from Xavier we need this conversion table
    # geneid2symbol <- read.table("/home/cocca/analyses/RNA-seq/vinc_pj/LISTS/GeneID2Symbol.txt", header=T, sep="\t")
    geneid2symbol <- read.table(paste0(base_list_folder,"/GeneID2Symbol.txt"), header=T, sep="\t")

    # generate conversion for ensembl IDs
    #we need to get all our genes, also the NA, so we can look for them in the alias table
    geneid2symbol_ENSG2 <- merge(geneid2symbol,genes, by.x='symbol',by.y='hgnc_symbol', all.x=TRUE)[,c("symbol","id_gene","ensembl_gene_id")]
    missing_genes <- subset(geneid2symbol_ENSG2, is.na(ensembl_gene_id))
    #now recover the gene ensembl id using the gene alias, if available
    recovered_genes <- aliasRecovery(data.frame(symbol=missing_genes$symbol), base_out)
    # add back the gene id to merge this table with the initial one
    geneid2symbol_ENSG2_recovered <- merge(geneid2symbol,recovered_genes, by='symbol', all.y=TRUE)[,c("symbol","id_gene","ensembl_gene_id")]

    #need to remove the duplicated symbol results, since I cannot reliably tell which is which
    geneid2symbol_ENSG2_recovered_nodupe <- geneid2symbol_ENSG2_recovered[!(duplicated(geneid2symbol_ENSG2_recovered$symbol) | duplicated(geneid2symbol_ENSG2_recovered$symbol, fromLast = TRUE)), ]

    #now we can put them all together!!we need to remove the NA from the first geneid2symbol dataframe
    geneid2symbol_ENSG <- rbind(geneid2symbol_ENSG2[!is.na(geneid2symbol_ENSG2$ensembl_gene_id),], geneid2symbol_ENSG2_recovered_nodupe)
    #we get a total of 18388 genes out of 19426
    write.table(geneid2symbol_ENSG, paste0(base_out,"/geneid2symbol_ENSG.txt"),sep="\t",quote = FALSE, row.names = FALSE, col.names = TRUE)



    #########################################################################################################

    # add information from the gene conversion table
    current_list_table <- merge(current_list_table,genes, by.x=list_gene_id_field,by.y=current_match_field, all.x=T)
    #there are a some missing genes, due to the use of an alias instead of the real symbol
    # need to get them and use the correct name. Get the missing data for each subset
    current_list_table_na <- current_list_table[is.na(current_list_table$ensembl_gene_id),]

    # load the annotation database
    # use sql to get alias table and gene_info table (contains the symbols)
    # first open the database connection
    dbCon <- org.Hs.eg_dbconn()
    # write your SQL query
    sqlQuery <- 'SELECT * FROM alias, gene_info WHERE alias._id == gene_info._id;'
    # execute the query on the database
    aliasSymbol <- dbGetQuery(dbCon, sqlQuery)

    #get alias for the missing genes
    queryGeneNames <- unique(current_list_table_na$symbol)
    # subset to get the results
    result <- aliasSymbol[which(aliasSymbol[,2] %in% queryGeneNames),c(5,2)]
    #merge the new alias extracted genes with the ensembl id data
    current_list_table_na_alias <- merge(result,genes, by.x="symbol", by.y="hgnc_symbol", all.x=T)
    
    # now,remove all NA from the merged datasets since we need to add back the info from the alias name lookup
    current_list_table_clean <-(current_list_table[!is.na(current_list_table$ensembl_gene_id),])
    #now get the alias fixes
    current_list_table_na_alias_clean <- current_list_table_na_alias_alias[!is.na(current_list_table_na_alias_alias$ensembl_gene_id),-c(2)]
    
    #create a final list
    current_list_table_all <- rbind(current_list_table_clean,current_list_table_na_alias_clean)

    #now generate the list output we need to have
    assign(paste0(list_assigned_name,"_clean"), current_list_table_clean)
    assign(paste0(list_assigned_name,"_na_alias_clean"), current_list_table_na_alias_clean)
    assign(paste0(list_assigned_name,"_ALL"), current_list_table_all)
    # assign(list_assigned_name,current_list)
}
#################################################
    # Now load the different lists from giuseppe and all supporting genes/list we need
    atac_common_rna_72_191_table <- read.table(paste0(base_list_folder,"/Intersezione_ATAC_Comuni_72h_vs_RNA_72h_CONC-191.txt"),sep=" ", header=F)
    atac_s1s2_rna_72_614_table <- read.table(paste0(base_list_folder,"/Intersezione_ATAC_72h_S1+S2_vs_RNA_72h_CONC-614.txt"),sep=" ", header=F)
    atac_correlated_rna_72_436_table <- read.table(paste0(base_list_folder,"/correlated_436_genes.txt"),sep=" ", header=F)
    supp_614_table <- read.table(paste0(base_list_folder,"/Ferroptosis_List_of_614_vs_Suppressors.txt"),sep=" ", header=F)
    drivers_614_table <- read.table(paste0(base_list_folder,"/Ferroptosis_List_of_614_vs_Drivers.txt"),sep=" ", header=F)
    shen_614_table <- read.table(paste0(base_list_folder,"/Ferroptosis_List_of_614_vs_Shen.txt"),sep=" ", header=F)
    all_uniq_iron <- read.table(paste0(base_list_folder,"/Ferroptosis_List_of_all_genes.txt"),sep=" ", header=F)
    choline_metabolism_table <- read.table(paste0(base_list_folder,"/choline_metabolism_list.txt"),sep=" ", header=F)
    atac_dar_1537_genes_table <- read.table(paste0(base_list_folder,"/ATAC_DAR_1537_genes.txt"),sep=" ", header=F)
    atac_dar_enhancers_genes_table <- read.table(paste0(base_list_folder,"/up72h_HBV_putative_genes_list.txt"),sep=" ", header=F)
    atac_dar_1537_plus_enhancers_genes_table <- read.table(paste0(base_list_folder,"/ATAC_DAR_1537_plus_49_ENHANCER_genes.txt"),sep=" ", header=F)

    colnames(atac_common_rna_72_191_table) <- c("symbol")
    colnames(atac_s1s2_rna_72_614_table) <- c("symbol")
    colnames(atac_correlated_rna_72_436_table) <- c("symbol")
    colnames(supp_614_table) <- c("symbol")
    colnames(drivers_614_table) <- c("symbol")
    colnames(shen_614_table) <- c("symbol")
    colnames(all_uniq_iron) <- c("symbol")
    colnames(choline_metabolism_table) <- c("symbol")
    colnames(atac_dar_1537_genes_table) <- c("symbol")
    colnames(atac_dar_enhancers_genes_table) <- c("symbol")
    colnames(atac_dar_1537_plus_enhancers_genes_table) <- c("symbol")

    # get the info of the id from the id conversion table
    atac_common_rna_72_191_table <- merge(atac_common_rna_72_191_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    atac_s1s2_rna_72_614_table <- merge(atac_s1s2_rna_72_614_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    atac_correlated_rna_72_436_table <- merge(atac_correlated_rna_72_436_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    supp_614_table <- merge(supp_614_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    drivers_614_table <- merge(drivers_614_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    shen_614_table <- merge(shen_614_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    all_uniq_iron <- merge(all_uniq_iron,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    choline_metabolism_table <- merge(choline_metabolism_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    atac_dar_1537_genes_table <- merge(atac_dar_1537_genes_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    atac_dar_enhancers_genes_table <- merge(atac_dar_enhancers_genes_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    atac_dar_1537_plus_enhancers_genes_table <- merge(atac_dar_1537_plus_enhancers_genes_table,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)

    #there are a some missing genes, due to the use of an alias instead of the real symbol
    # need to get them and use the correct name. Get the missing data for each subset
    atac_common_rna_72_191_table_na <- atac_common_rna_72_191_table[is.na(atac_common_rna_72_191_table$ensembl_gene_id),]
    atac_s1s2_rna_72_614_table_na <- atac_s1s2_rna_72_614_table[is.na(atac_s1s2_rna_72_614_table$ensembl_gene_id),]
    atac_correlated_rna_72_436_table_na <- atac_correlated_rna_72_436_table[is.na(atac_correlated_rna_72_436_table$ensembl_gene_id),]
    supp_614_table_na <- supp_614_table[is.na(supp_614_table$ensembl_gene_id),]
    drivers_614_table_na <- drivers_614_table[is.na(drivers_614_table$ensembl_gene_id),]
    shen_614_table_na <- shen_614_table[is.na(shen_614_table$ensembl_gene_id),]
    all_uniq_iron_na <- all_uniq_iron[is.na(all_uniq_iron$ensembl_gene_id),]
    choline_metabolism_table_na <- choline_metabolism_table[is.na(choline_metabolism_table$ensembl_gene_id),]
    atac_dar_1537_genes_table_na <- atac_dar_1537_genes_table[is.na(atac_dar_1537_genes_table$ensembl_gene_id),]
    atac_dar_enhancers_genes_table_na <- atac_dar_enhancers_genes_table[is.na(atac_dar_enhancers_genes_table$ensembl_gene_id),]
    atac_dar_1537_plus_enhancers_genes_table_na <- atac_dar_1537_plus_enhancers_genes_table[is.na(atac_dar_1537_plus_enhancers_genes_table$ensembl_gene_id),]

    # load the annotation database
    # use sql to get alias table and gene_info table (contains the symbols)
    # first open the database connection
    dbCon <- org.Hs.eg_dbconn()
    # write your SQL query
    sqlQuery <- 'SELECT * FROM alias, gene_info WHERE alias._id == gene_info._id;'
    # execute the query on the database
    aliasSymbol <- dbGetQuery(dbCon, sqlQuery)
    # set up the query genes
    for (missing_genes in c("atac_common_rna_72_191_table_na",
                            "atac_s1s2_rna_72_614_table_na",
                            "atac_correlated_rna_72_436_table_na",
                            "supp_614_table_na","drivers_614_table_na",
                            "shen_614_table_na","all_uniq_iron",
                            "all_uniq_iron_na","choline_metabolism_table_na","atac_dar_1537_genes_table_na","atac_dar_enhancers_genes_table_na", "atac_dar_1537_plus_enhancers_genes_table_na")) {
        # missing_genes <- "atac_common_rna_72_191_table_na"
        current_missing <- get(missing_genes)
        queryGeneNames <- unique(current_missing$symbol)
        # subset to get the results
        result <- aliasSymbol[which(aliasSymbol[,2] %in% queryGeneNames),c(5,2)]
        # merge the new alias extracted genes with the ensembl id data
        current_merge <- merge(result,genes, by.x="symbol", by.y="hgnc_symbol", all.x=T)
        assign(paste0(missing_genes,"_alias"), current_merge)
    }

    # now,remove all NA from the merged datasets since we need to add back the info from the alias name lookup
    atac_common_rna_72_191_table_clean <-(atac_common_rna_72_191_table[!is.na(atac_common_rna_72_191_table$ensembl_gene_id),])
    atac_s1s2_rna_72_614_table_clean <-(atac_s1s2_rna_72_614_table[!is.na(atac_s1s2_rna_72_614_table$ensembl_gene_id),])
    atac_correlated_rna_72_436_table_clean <- (atac_correlated_rna_72_436_table[!is.na(atac_correlated_rna_72_436_table$ensembl_gene_id),])
    supp_614_table_clean <-(supp_614_table[!is.na(supp_614_table$ensembl_gene_id),])
    drivers_614_table_clean <-(drivers_614_table[!is.na(drivers_614_table$ensembl_gene_id),])
    shen_614_table_clean <-(shen_614_table[!is.na(shen_614_table$ensembl_gene_id),])
    all_uniq_iron_clean <-(all_uniq_iron[!is.na(all_uniq_iron$ensembl_gene_id),])
    choline_metabolism_table_clean <-(choline_metabolism_table[!is.na(choline_metabolism_table$ensembl_gene_id),])
    atac_dar_1537_genes_table_clean <-(atac_dar_1537_genes_table[!is.na(atac_dar_1537_genes_table$ensembl_gene_id),])
    atac_dar_enhancers_genes_table_clean <-(atac_dar_enhancers_genes_table[!is.na(atac_dar_enhancers_genes_table$ensembl_gene_id),])
    atac_dar_1537_plus_enhancers_genes_table_clean <-(atac_dar_1537_plus_enhancers_genes_table[!is.na(atac_dar_1537_plus_enhancers_genes_table$ensembl_gene_id),])

    #now get the alias fixes
    atac_common_rna_72_191_table_na_alias_clean <- atac_common_rna_72_191_table_na_alias[!is.na(atac_common_rna_72_191_table_na_alias$ensembl_gene_id),-c(2)]
    atac_s1s2_rna_72_614_table_na_alias_clean <- atac_s1s2_rna_72_614_table_na_alias[!is.na(atac_s1s2_rna_72_614_table_na_alias$ensembl_gene_id),-c(2)]
    atac_correlated_rna_72_436_table_na_alias_clean <-  (atac_correlated_rna_72_436_table_na_alias[!is.na(atac_correlated_rna_72_436_table_na_alias$ensembl_gene_id),-c(2)])
    supp_614_table_na_alias_clean <- supp_614_table_na_alias[!is.na(supp_614_table_na_alias$ensembl_gene_id),-c(2)]
    drivers_614_table_na_alias_clean <- drivers_614_table_na_alias[!is.na(drivers_614_table_na_alias$ensembl_gene_id),-c(2)]
    shen_614_table_na_alias_clean <- shen_614_table_na_alias[!is.na(shen_614_table_na_alias$ensembl_gene_id),-c(2)]
    all_uniq_iron_na_alias_clean <- (all_uniq_iron_na_alias[!is.na(all_uniq_iron_na_alias$ensembl_gene_id),-c(2)])
    choline_metabolism_table_na_alias_clean <- (choline_metabolism_table_na_alias[!is.na(choline_metabolism_table_na_alias$ensembl_gene_id),-c(2)])
    atac_dar_1537_genes_table_na_alias_clean <- (atac_dar_1537_genes_table_na_alias[!is.na(atac_dar_1537_genes_table_na_alias$ensembl_gene_id),-c(2)])
    atac_dar_enhancers_genes_table_na_alias_clean <- (atac_dar_enhancers_genes_table_na_alias[!is.na(atac_dar_enhancers_genes_table_na_alias$ensembl_gene_id),-c(2)])
    atac_dar_1537_plus_enhancers_genes_table_na_alias_clean <- (atac_dar_1537_plus_enhancers_genes_table_na_alias[!is.na(atac_dar_1537_plus_enhancers_genes_table_na_alias$ensembl_gene_id),-c(2)])

#######################################################################################################################
# create a list of genes with the class information based on iron metabolism list
# all_iron_met_list <- rbind(
#     data.frame(rbind(supp_614_table_clean,supp_614_table_na_alias_clean), category=rep("Suppressors",times=dim(rbind(supp_614_table_clean,supp_614_table_na_alias_clean))[1])),
#     data.frame(rbind(drivers_614_table_clean,drivers_614_table_na_alias_clean), category=rep("Drivers",times=dim(rbind(drivers_614_table_clean,drivers_614_table_na_alias_clean))[1])),
#     data.frame(rbind(shen_614_table_clean,shen_614_table_na_alias_clean), category=rep("Shen",times=dim(rbind(shen_614_table_clean,shen_614_table_na_alias_clean))[1]))
#     )
# all_iron_met_list$category <- as.factor(all_iron_met_list$category)

# #########################################################################################################
# Use the info on the GSEA list vs 614 genes to get data from our results on the significant genes
    gsea_tbl <- read.table(paste0(base_list_folder,"/Ferroptosis_List_of_614_vs_GSEA.txt"),sep=" ", header=F)

    colnames(gsea_tbl) <- c("symbol")
    gsea_tbl <- merge(gsea_tbl,genes, by.x="symbol",by.y="hgnc_symbol", all.x=T)
    gsea_tbl_na <- gsea_tbl[is.na(gsea_tbl$ensembl_gene_id),]

    # use sql to get alias table and gene_info table (contains the symbols)
    # set up the query genes
    for (missing_genes_gsea in c("gsea_tbl_na")) {
    # missing_genes <- "atac_common_rna_72_191_table_na"
    current_missing <- get(missing_genes_gsea)
    queryGeneNames <- unique(current_missing$symbol)
    # subset to get the results
    result <- aliasSymbol[which(aliasSymbol[,2] %in% queryGeneNames),c(5,2)]
    #get the ids from xavier conversion list
    current_merge <- merge(result,genes, by.x="symbol", by.y="hgnc_symbol", all.x=T)
    assign(paste0(missing_genes_gsea,"_alias"), current_merge)
    }
    # now,remove all NA from the merged datasets since we need to add back the info from the alias name lookup
    # gsea_tbl_clean <- gsea_tbl[!is.na(gsea_tbl$id_gene),]
    gsea_tbl_clean <- (gsea_tbl[!is.na(gsea_tbl$ensembl_gene_id),])
    # add alias_symbol column for consistency with NA symbol table
    gsea_tbl_clean$alias_symbol <- gsea_tbl_clean$symbol
    #now get the alias fixes
    # gsea_tbl_na_alias_clean <- gsea_tbl_na_alias[!is.na(gsea_tbl_na_alias$id_gene),]
    gsea_tbl_na_alias_clean <- (gsea_tbl_na_alias[!is.na(gsea_tbl_na_alias$ensembl_gene_id),])

    #create a final list
    gsea_tbl_all <- rbind(gsea_tbl_clean,gsea_tbl_na_alias_clean)

    # We should be able to use this also for a different list, if the format is correct!
    all_choline_met_list <- rbind(choline_metabolism_table_clean,choline_metabolism_table_na_alias_clean)

    #add a list also for the UNIQUE IRON metabolism list genes
    all_uniq_iron_clean$alias_symbol <- all_uniq_iron_clean$symbol
    all_uniq_iron_met_list <- rbind(all_uniq_iron_clean,all_uniq_iron_na_alias_clean)

    #add also collapsed lists for the other elements
    atac_common_rna_72_191_ALL <- rbind(atac_common_rna_72_191_table_clean,atac_common_rna_72_191_table_na_alias_clean)
    atac_s1s2_rna_72_614_ALL <- rbind(atac_s1s2_rna_72_614_table_clean,atac_s1s2_rna_72_614_table_na_alias_clean)
    atac_correlated_rna_72_436_ALL <- rbind(atac_correlated_rna_72_436_table_clean,atac_correlated_rna_72_436_table_na_alias_clean)
    atac_dar_1537_genes_ALL <- rbind(atac_dar_1537_genes_table_clean,atac_dar_1537_genes_table_na_alias_clean)
    atac_dar_enhancers_genes_ALL <- rbind(atac_dar_enhancers_genes_table_clean,atac_dar_enhancers_genes_table_na_alias_clean)
    atac_dar_1537_plus_enhancers_genes_ALL <- rbind(atac_dar_1537_plus_enhancers_genes_table_clean,atac_dar_1537_plus_enhancers_genes_table_na_alias_clean)

# # create the complete list of subsets
# list_subset <- data.frame(
#                 clean_list=c("atac_common_rna_72_191_table_clean","atac_s1s2_rna_72_614_table_clean","atac_correlated_rna_72_436_table_clean","atac_dar_1537_genes_table_clean","supp_614_table_clean","drivers_614_table_clean","shen_614_table_clean","gsea_tbl_clean","all_uniq_iron_clean","choline_metabolism_table_clean","atac_dar_enhancers_genes_table_clean","atac_dar_1537_plus_enhancers_genes_table_clean"),
#                 na_fix_list=c("atac_common_rna_72_191_table_na_alias_clean","atac_s1s2_rna_72_614_table_na_alias_clean","atac_correlated_rna_72_436_table_na_alias_clean","atac_dar_1537_genes_table_na_alias_clean","supp_614_table_na_alias_clean","drivers_614_table_na_alias_clean","shen_614_table_na_alias_clean","gsea_tbl_na_alias_clean","all_uniq_iron_na_alias_clean","choline_metabolism_table_na_alias_clean","atac_dar_enhancers_genes_table_na_alias_clean","atac_dar_1537_plus_enhancers_genes_table_na_alias_clean"),
#                 subset_name=c("atac_common_rna_72_191","atac_s1s2_rna_72_614","atac_correlated_rna_72_436","atac_dar_1537","supp_614","drivers_614","shen_614","gsea_614", "all_uniq_iron","choline_metabolism","atac_dar_enhancers", "atac_dar_1537_plus_enhancers")
#                 )

# #create the list of collapsed subset
# list_subset_collapsed <- data.frame(
#                 clean_list=c("atac_common_rna_72_191_ALL", "atac_s1s2_rna_72_614_ALL","atac_correlated_rna_72_436_ALL","gsea_tbl_all","all_uniq_iron_met_list","all_choline_met_list","atac_dar_1537_genes_ALL","atac_dar_enhancers_genes_ALL","atac_dar_1537_plus_enhancers_genes_ALL"),
#                 subset_name=c("atac_common_rna_72_191","atac_s1s2_rna_72_614","atac_correlated_rna_72_436","gsea_614", "all_uniq_iron","choline_metabolism","atac_dar_1537","atac_dar_enhancers","atac_dar_1537_plus_enhancers")
#                 )
