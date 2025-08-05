# # #################################################
# # define the current active data matrix for futher analyses
# current_active_data_matrix <- counts(raw_current_dds)
# # get results for different conditions comparison, extracting data for all different combinations
# # we define the name of the current variable we are using for the comparison
# current_variable <- "group"

# current_var_levels <- levels(as.factor(colData(raw_current_dds)[,c(current_variable)]))
# combos <- as.matrix(expand.grid(current_var_levels,current_var_levels))
# current_covariate <- "patient"
# design_formula <- as.formula(paste0("~",paste(current_covariate, sep="+"),"+",current_variable))
# # remove combo with duplicate conditions
# combos <- subset(combos, combos[,1] != combos[,2])

# #extract meta data from the original deseq object
# metaData <- colData(raw_current_dds)

# # #################################################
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
        c_raw_data_matrix <- current_active_data_matrix[,c(rownames(metaData_b3))]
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
        current_contrast_out <- paste0(current_out_paths$base_out,"/",current_variable,"_",state_1,"_vs_",state_2)
        #create the folder only if it doesnt exist already
        current_contrast_folder <- create_standard_out_folders(current_contrast_out)

        print("Extract results")
        # extract results and write tables
        current_dds.res <- results(current_dds, contrast = current_contrast, alpha =0.05)
        # we set the LFC threshold to 0.6 because we want to see what is significantly DE if we take into account a Null hipothesis of 0.6 instead of 0
        current_dds.resLFC06 <- results(current_dds, contrast = current_contrast, lfcThreshold=lfcthr, alpha =0.05)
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
        print("###################")
        print("Start service plots")
        print("###################")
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
            de_genes <- current_DE_results %>% filter(abs(log2FoldChange) >= lfcthr & padj <= 0.05 & symbol != "") %>% dplyr::select(c("gene_id","symbol","log2FoldChange"))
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
            # If we also have custom lists, we will add them to the list_subset object
            if(exists('custom_list_gene_lists')){
                # list_plots("clean_current_dds.vsd",custom_list_gene_lists,current_variable,current_DE_results,current_DE_results_folder$table_out,current_DE_results_folder$plot_out,ann_colors,"ensembl_gene_id",make_boxplots = FALSE)
                list_subset <- rbind(list_subset, custom_list_gene_lists)
                # need to cycle through the custom list to get the DE genes
                gene_sets <- c("de_genes") 
                for (i in 1:dim(custom_list_gene_lists)[1]){
                    # define also an additional gene_set to be used for the enrichment analyses
                    c_custom_genes_de <- de_genes %>% filter(ensembl_gene_id %in% get(custom_list_gene_lists[i,]$clean_list)$ensembl_gene_id)
                    assign(paste("DE",custom_list_gene_lists[i,]$subset_name,i,sep="_"),c_custom_genes_de)
                    gene_sets <- cbind(gene_sets,paste("DE",custom_list_gene_lists[i,]$subset_name,i,sep="_")) 
                }

            } else {
                # we only need only the standard DE genes
                gene_sets <- c("de_genes") 
            }
            
            # add one folder layer
            current_DE_results_folder <- create_standard_out_folders(paste0(current_contrast_out,"/",de_results_name))
            list_plots("clean_current_dds.vsd",list_subset,current_variable,current_DE_results,current_DE_results_folder$table_out,current_DE_results_folder$plot_out,ann_colors,"ensembl_gene_id",make_boxplots = FALSE, c_show_colnames=TRUE)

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
                rna_volcano(get(c_r_list)[,c(1,2)],current_DE_results,current_list_plot_name,"ensembl_gene_id","gene_id", all_names=toupper(names(ann_colors$group)))
            }
            ##############################################################################################################################
            # Enrichment analyses: we will work by gene list here also, checking if the DE genes enmrich for something, and, AMONG THE DE GENES,
            # we will check if a provided list of genes is enriching something
            for(c_gene_set in gene_sets ){
                current_enrich_gene_set <- get(c_gene_set)
                # 1) an enrichment analysis, with GO or KEGG
                # in this case we only want the symbol, and we want this to be done only on DE genes....
                current_list_enrich_table_prefix <- paste0(current_DE_results_folder$table_out,"/ENRICH_condition_",c_gene_set,"_",state_1,"_vs_",state_2)
                current_list_enrich_plot_prefix <- paste0(current_DE_results_folder$plot_out,"/06_ENRICH_condition_",c_gene_set,"_",state_1,"_vs_",state_2)
                #GO enrichment
                kegg_analysis_tmpjb %<-% kegg_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
                #KEGG enrichment
                go_analysis_tmpjb %<-% go_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
                #MsigDB enrichment
                msig_enrich_analysis_tmpjb %<-% msigdb_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
                
                # 2) a proper GSEA analysis!!
                current_list_gsea_table_prefix <- paste0(current_DE_results_folder$table_out,"/GSEA_condition_",c_gene_set,"_",state_1,"_vs_",state_2)
                current_list_gsea_plot_prefix <- paste0(current_DE_results_folder$plot_out,"/07_GSEA_condition_",c_gene_set,"_",state_1,"_vs_",state_2)
                go_kegg_gsea(current_DE_results[,c(1,4)],current_list_gsea_table_prefix,current_list_gsea_plot_prefix,generate_plot=TRUE)
                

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
                    current_list_enrich_table_prefix_split <- paste0(current_DE_results_folder$table_out,"/ENRICH_condition_",c_gene_set,"_",state_1,"_vs_",state_2, "_",de_regulation_case)
                    current_list_enrich_plot_prefix_split <- paste0(current_DE_results_folder$plot_out,"/08_ENRICH_condition_",c_gene_set,"_",state_1,"_vs_",state_2, "_",de_regulation_case)
                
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
}

##########################################################################################################################################


#deseq2_standard_workflow <- function(state_1,state_2,current_variable,
#     current_geomx_subset,current_project,cluster_columns,color_number,plot_name, annotation_columns,ann_colors,c_width=10,c_height=10,c_cellheight=NULL){
#     # state_1 <- combos[i,1]
#     # state_2 <- combos[i,2]
#     # current_variable <- current_variable
    
#     # i=1
#     #use only the non duplicated comparisons
#         state_1 <- combos[i,1]
#         state_2 <- combos[i,2]
#         print(paste0("Current contrast: ", current_variable, " => ", state_1," vs ", state_2))
#         ####################################################################################################
#         # define the current Deseq objects SUBSETTING IT AT THE BEGINNING
#         metaData_b3 <- subset(metaData, condition==state_1 | condition == state_2)
#         raw_data_matrix <- raw_data[,c("gene", rownames(metaData_b3))]
#         all(colnames(raw_data_matrix)[2:length(colnames(raw_data_matrix))] == rownames(metaData_b3))
#         #################################################
#         # We need to check and calculate DE genes in different classes, so we could generate some kind of iterative process
#         # IN THIS CASE WE ARE CONSIDERING ALL AS BIOLOGICAL REPLICATES
#         #Construct DESEQDataSet Object
#         current_dds <- DESeqDataSetFromMatrix(countData=raw_data_matrix,
#                                      colData=metaData_b3,
#                                      design=~condition,
#                                      tidy = TRUE
#                                      )
#         #pre filter the data with a STRINGENT FILTERING in this first analysis
#         nrow(current_dds)
#         # [1] 62703
#         # keep genes with a total count of 10 or higher (LENIENT FILTER)
#         keep <- rowSums(counts(current_dds)) >= 10
#         # keep genes with at least 5 samples with a count of 10 or higher (STRINGENT FILTER)
#         # keep <- rowSums(counts(raw_current_dds) >= 10) >= 5
#         nrow(current_dds[keep,])
#         current_dds <- current_dds[keep,]
#         # [1] 18341

#         #######################################################################################################
#         #Data normalization for plots
#         current_dds.vsd <- vst(current_dds, blind=FALSE)
#         # Now perform the standard DE analyses with DEseq
#         # Now we’re ready to run DESEQ function!!!
#         current_dds <- DESeq(current_dds,parallel=TRUE,BPPARAM=MulticoreParam(10))
#         ####################################################################################################
#         # define the current contrast
#         current_contrast <- c(current_variable, state_1, state_2)
#         #define out folders
#         current_contrast_out <- paste0(base_folder,"/",current_variable,"_",state_1,"_vs_",state_2)
#         #create the folder only if it doesnt exist already
#         current_contrast_folder <- create_standard_out_folders(current_contrast_out)

#         print("Extract results")
#         # extract results and write tables
#         current_dds.res <- results(current_dds, contrast = current_contrast, alpha =0.05)
#         # we set the LFC threshold to 0.6 because we want to see what is significantly DE if we take into account a Null hipothesis of 0.6 instead of 0
#         current_dds.resLFC06 <- results(current_dds, contrast = current_contrast, lfcThreshold=0.6, alpha =0.05)
#         # current_dds.resLFC06 <- results(current_dds, contrast = c("Status","T","NT"),lfcThreshold=0.6, alpha =0.05)
#         #we also want to apply the log fold change shrink method
#         current_dds.shrink_res <- lfcShrink(current_dds,res=current_dds.res, contrast=current_contrast, type="ashr")

#         #write the tables for each comparison and different LFC threshold testing adding gene symbols
#         current_dds.res_df <- add_column(as.data.frame(current_dds.res),gene_id =row.names(as.data.frame(current_dds.res)),.before =1 )
#         # add gene symbols
#         current_dds.res_df <-(merge(current_dds.res_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,8,2,3,4,5,6,7)])
#         rownames(current_dds.res_df) <- current_dds.res_df$gene_id
        
#         current_dds.resLFC06_df <- add_column(as.data.frame(current_dds.resLFC06),gene_id =row.names(as.data.frame(current_dds.resLFC06)),.before =1 )
#         # add gene symbols
#         current_dds.resLFC06_df <-(merge(current_dds.resLFC06_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,8,2,3,4,5,6,7)])
#         rownames(current_dds.resLFC06_df) <- current_dds.resLFC06_df$gene_id
        
#         current_dds.shrink_res_df <- add_column(as.data.frame(current_dds.shrink_res),gene_id =row.names(as.data.frame(current_dds.shrink_res)),.before =1 )
#         # add gene symbols
#         current_dds.shrink_res_df <-(merge(current_dds.shrink_res_df,geneid2symbol_ENSG, by.x="gene_id", by.y="ensembl_gene_id",all.x=TRUE)[,c(1,7,2,3,4,5,6)])
#         rownames(current_dds.shrink_res_df) <- current_dds.shrink_res_df$gene_id


#         write.table(current_dds.res_df, file=paste0(current_contrast_folder$table_out,"/DE_condition_",state_1,"_vs_",state_2,".txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
#         write.table(current_dds.resLFC06_df, file=paste0(current_contrast_folder$table_out,"/DE_LFC06_condition_",state_1,"_vs_",state_2,".txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
#         write.table(current_dds.shrink_res_df, file=paste0(current_contrast_folder$table_out,"/DE_LFCSHRINK_condition_",state_1,"_vs_",state_2,".txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

#         #write the tables for significant genes for each comparison and different LFC threshold testing
#         write.table(subset(current_dds.res_df, padj < 0.05), file=paste0(current_contrast_folder$table_out,"/DE_condition_",state_1,"_vs_",state_2,"_sig.txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
#         write.table(subset(current_dds.resLFC06_df, padj < 0.05), file=paste0(current_contrast_folder$table_out,"/DE_LFC06_condition_",state_1,"_vs_",state_2,"_sig.txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
#         write.table(subset(current_dds.shrink_res_df, padj < 0.05), file=paste0(current_contrast_folder$table_out,"/DE_LFCSHRINK_condition_",state_1,"_vs_",state_2,"_sig.txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

#         #add to the selected result set, the proper variables to plot significant values on the box plot
#         current_dds.shrink_res_df$.y. <- "normalized_counts"
#         # Those are the compared groups from the contrast we used
#         current_dds.shrink_res_df$group1 <- state_1
#         current_dds.shrink_res_df$group2 <- state_2
#         # The number of observation for each group
#         current_dds.shrink_res_df$n1 <- nrow(subset(colData(current_dds), get(current_variable) == state_1))
#         current_dds.shrink_res_df$n2 <- nrow(subset(colData(current_dds), get(current_variable) == state_2))

#         #################################
#         # add service plots for the main results, not LFC0.6 corrected
#         print("Start service plots")
#         ann_colors <- list(group = c(state_1 = "#009E73",state_2 = "#F0E442"))
#         names(ann_colors$group) <- c(state_1,state_2)
#         plot_prefix <- paste0(current_contrast_folder$plot_out,"/04_condition_",state_1,"_vs_",state_2)
#         # service_plots(current_dds.shrink_res,current_dds.vsd,paste0("MIRJAM_condition_",state_1,"_vs_",state_2),current_variable)
#         # in the pca dataset, we only want samples of the category we are comparing
#         # clean_current_dds.vsd <- current_dds.vsd[, current_dds.vsd[,current_variable] %in% c(state_1,state_2)]
#         clean_current_dds.vsd <- current_dds.vsd[, colnames(current_dds.vsd) %in% rownames(subset(colData(current_dds.vsd),get(current_variable) %in% c(state_1,state_2)))]
#         # clean_current_dds.vsd <- current_dds.vsd[, colnames(current_dds.vsd) %in% subset(colData(current_dds.vsd),get(current_variable) %in% c(state_1,state_2))$Sample_geo_accession]
#         # clean_current_dds.vsd <- subset(current_dds.vsd, colnames(current_dds.vsd) %in% subset(colData(current_dds.vsd),get(current_variable) %in% c(state_1,state_2))$Sample_geo_accession)
#         all(colnames(clean_current_dds.vsd) == rownames(colData(clean_current_dds.vsd)))
#         # all(colnames(clean_current_dds.vsd) == colData(clean_current_dds.vsd)$Sample_geo_accession)

#         service_plots(current_dds.shrink_res_df,clean_current_dds.vsd,plot_prefix,current_variable,ann_colors)
#         #################################
#         # Plot boxplots and heatmaps for all the combinations only for the significantly DE genes
#         # Since we want to get more significant results, we will do two sets of plots.
#         # 1) The first for the test without lfch filtering, thus showing if there are significant deviations from the 0 LFCH
#         # 2) the second using the 0.6 lfch filtered tests, so we show if there are significant deviations from the 0.6 LFC baseline
#         list_DE_res <- data.frame(
#         results_DF=c("current_dds.shrink_res_df","current_dds.resLFC06_df"),
#         results_name=c("SHRINK_DE_res","LFC06_DE_res")
#         )
#         for(row_n in 1:nrow(list_DE_res) ){
#             # row_n=1
#             de_results_name <- list_DE_res[row_n,"results_name"]
#             de_results <- list_DE_res[row_n,"results_DF"]
#             current_DE_results <- get(de_results)
#             print("##############################")
#             print(paste("Start list plots for the",de_results_name,"dataset"))
#             print("##############################")
#             # create the lists for the different plots using the gene id
#             # removing all genes without SYMBOL!!
#             # de_genes <- subset(current_DE_results,abs(log2FoldChange) > 0.6 & padj <= 0.05)[,c("gene_id","symbol","log2FoldChange")]
#             # de_genes <- current_DE_results %>% filter(abs(log2FoldChange) > 0.6 & padj <= 0.05 & symbol != "") %>% dplyr::select(c("gene_id","symbol","log2FoldChange"))
#             de_genes <- current_DE_results %>% filter( padj <= 0.05 & symbol != "") %>% dplyr::select(c("gene_id","symbol","log2FoldChange"))
#             all_genes <- current_DE_results %>% filter(symbol != "") %>% dplyr::select(c("gene_id","symbol"))
#             names(de_genes) <- c("ensembl_gene_id","symbol","log2FoldChange")
#             names(all_genes) <- c("ensembl_gene_id","symbol")
#             # collect all lists we want to use
#             # list_subset <- data.frame(
#             #         clean_list=c("de_genes","all_genes"),
#             #         subset_name=c("ALL_DE_genes","ALL_genes")
#             #         )
#             list_subset <- data.frame(
#                                 clean_list=c("all_genes"),
#                                 subset_name=c("ALL_genes")
#                                 )
#             # add one folder layer
#             current_DE_results_folder <- create_standard_out_folders(paste0(current_contrast_out,"/",de_results_name))
  
#             list_plots("clean_current_dds.vsd",list_subset,current_variable,current_DE_results,current_DE_results_folder$table_out,current_DE_results_folder$plot_out,ann_colors,"ensembl_gene_id",make_boxplots = FALSE)
#             # Plot log fold change barplot for all the combinations
#             # print("Start LFC barplots")
#             # lfc_plots("clean_current_dds.vsd",list_subset,current_variable,current_DE_results,current_contrast_table_out,current_contrast_plots_out,ann_colors,"ensembl_gene_id",make_boxplots = TRUE)
#             print("Start volcano plots")
#             for(row_n in 1:nrow(list_subset)){
#                 # row_n=2
#                 c_r_list_name <- list_subset[row_n,"subset_name"]
#                 c_r_list <- list_subset[row_n,"clean_list"]
#                 current_list_plot_name <- paste0(current_DE_results_folder$plot_out,"/05_VOLCANO_condition_",state_1,"_vs_",state_2,"_",c_r_list_name,"_FC_all_lists.pdf")
#                 rna_volcano(get(c_r_list)[,c(1,2)],current_DE_results,current_list_plot_name,"ensembl_gene_id","gene_id", all_names=FALSE)
#             }
#             ##############################################################################################################################
#             # Enrichment analyses
#             # 1) an enrichment analysis, with GO or KEGG
#             # in this case we only want the symbol, and we want this to be done only on DE genes....
#             current_list_enrich_table_prefix <- paste0(current_DE_results_folder$table_out,"/ENRICH_condition_",state_1,"_vs_",state_2)
#             current_list_enrich_plot_prefix <- paste0(current_DE_results_folder$plot_out,"/06_ENRICH_condition_",state_1,"_vs_",state_2)
#             #GO enrichment
#             kegg_analysis_tmpjb %<-% kegg_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
#             #KEGG enrichment
#             go_analysis_tmpjb %<-% go_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
#             #MsigDB enrichment
#             msig_enrich_analysis_tmpjb %<-% msigdb_enrich(de_genes[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix,current_list_enrich_plot_prefix,n_to_show=20,gene_key="SYMBOL")
            
#             # 2) a proper GSEA analysis!!
#             current_list_gsea_table_prefix <- paste0(current_DE_results_folder$table_out,"/GSEA_condition_",state_1,"_vs_",state_2)
#             current_list_gsea_plot_prefix <- paste0(current_DE_results_folder$plot_out,"/07_GSEA_condition_",state_1,"_vs_",state_2)
#             go_kegg_gsea(current_DE_results[,c(1,4)],current_list_gsea_table_prefix,current_list_gsea_plot_prefix,generate_plot=TRUE)
            
#             # 3) repeat but separately for up and down regulated genes
#             #here we have the entrez ids!!!
#             # 2) a proper GSEA analysis
#             # current_list_gsea_table_prefix <- paste0(current_out_folders$table_out,"/GSEA_condition_",current_contrast_name)
#             # current_list_gsea_plot_prefix <- paste0(current_out_folders$plot_out,"/015_GSEA_condition_",current_contrast_name)
#             # go_kegg_gsea(de_genes_toptable_PTvT[,c("GeneID","log2FoldChange")],current_list_gsea_table_prefix,current_list_gsea_plot_prefix,generate_plot=TRUE, keytype="ENTREZID")

#             # 3) repeat but separately for up and down regulated genes
#             for(de_regulation_case in c("UP","DOWN")){
#                 if(de_regulation_case == "UP"){
#                   # de_results_geomx_PTvT_splitted <- de_genes_toptable_PTvT %>% filter(log2FoldChange > 0.4)
#                   de_genes_splitted <- de_genes %>% filter(log2FoldChange > 0)
#                 } else {
#                   de_genes_splitted <- de_genes %>% filter(log2FoldChange < 0)
#                   # de_results_geomx_PTvT_splitted <- de_genes_toptable_PTvT %>% filter(log2FoldChange < -0.4)
#                 }
#                 # 1) an enrichment analysis, with GO or KEGG
#                 # in this case we only want the symbol, and we want this to be done only on DE genes....
#                 current_list_enrich_table_prefix_split <- paste0(current_DE_results_folder$table_out,"/ENRICH_condition_",state_1,"_vs_",state_2, "_",de_regulation_case)
#                 current_list_enrich_plot_prefix_split <- paste0(current_DE_results_folder$plot_out,"/08_ENRICH_condition_",state_1,"_vs_",state_2, "_",de_regulation_case)
            
#                 #GO enrichment
#                 all_ont <- c("BP","MF","CC")
#                 foreach(i=1:length(all_ont) ) %dopar% {
#                 current_ont <- all_ont[i]
#                   print(paste0("launching: ", current_ont ))
#                   source(paste0(general_functions,"/GO_KEGG_enrichment_analyses.R"))
#                   go_enrich(de_genes_splitted[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix_split,current_list_enrich_plot_prefix_split,n_to_show=20,gene_key="SYMBOL", c_ont=current_ont)
#                 }
#                 #KEGG enrichment
#                 kegg_enrich(de_genes_splitted[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix_split,current_list_enrich_plot_prefix_split,n_to_show=20,gene_key="SYMBOL")

#                 #MsigDB enrichment
#                 all_msig <- c("H",paste0("C",seq(1,7)))
#                 foreach(j=1:length(all_msig) ) %dopar% {
#                   current_msig <- all_msig[j]
#                   print(paste0("launching: ", current_msig ))
#                   source(paste0(general_functions,"/GO_KEGG_enrichment_analyses.R"))
#                   msigdb_enrich(de_genes_splitted[,c("symbol","log2FoldChange")],current_list_enrich_table_prefix_split,current_list_enrich_plot_prefix_split,n_to_show=20,gene_key="SYMBOL", c_ont=current_msig)
#                 }
#             }
#         }
# } 