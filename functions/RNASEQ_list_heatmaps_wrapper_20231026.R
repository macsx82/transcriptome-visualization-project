#heatmap and pca plots for different gene lists
# in this version we need a DESeq2 object and we optionally perform also a boxplot of the selected genes
deseq_list_heatmaps_plots <- function(current_vs,list_subset,group_var_name,current_table_out,current_plots_out, current_ann_colors,current_gene_id_field,make_boxplots = FALSE,write_matrix=FALSE, HM_ONLY=FALSE) {
    # current_vs <- "clean_current_dds.vsd"
    # list_subset <- list_subset
    # group_var_name <- current_variable
    # current_res_df <- current_dds.shrink_res_df
    # current_table_out <- current_contrast_table_out
    # current_plots_out <- current_contrast_plots_out
    # current_ann_colors <- ann_colors
    # current_gene_id_field <- "gene_id"
    # make_boxplots = TRUE
    current_vs_data <- get(current_vs)

    for (i in 1:dim(list_subset)[1]){
        # i=2
        current_gene_table_clean <- get(list_subset[i,1])
        current_gene_table_name <- list_subset[i,2]

        current_atac_common_rna_72_vst <- current_vs_data[which(rownames(rowData(current_vs_data)) %in% current_gene_table_clean[,c(current_gene_id_field)]),]
        # current_atac_common_rna_72_vst <- rbind(current_atac_common_rna_72_vst,current_vs_data[which(rownames(rowData(current_vs_data)) %in% current_gene_table_nona[,c(current_gene_id_field)]),])

        #and plot the heatmap with this subset
        current_select_atac_common_rna_72_vst <- order(rowMeans(assay(current_atac_common_rna_72_vst,normalized=TRUE)),decreasing=TRUE)
        # current_select_atac_common_rna_72_vst <- current_atac_common_rna_72_vst
        # current_code_df_atac_common_rna_72 <- data.frame(group=colData(current_atac_common_rna_72_vst)[,c("shortLetterCode")])
        current_code_df_atac_common_rna_72 <- data.frame(group=colData(current_atac_common_rna_72_vst)[,c(group_var_name)])
        # rownames(current_code_df_atac_common_rna_72) <- colData(current_atac_common_rna_72_vst)[,c("barcode")]
        rownames(current_code_df_atac_common_rna_72) <- rownames(colData(current_atac_common_rna_72_vst))

        sort_hclust <- function(...) as.hclust(dendsort(as.dendrogram(...)))
        sort_hclust_avg <- function(...) as.hclust(dendsort(as.dendrogram(...), type="average"))
        #need to specify the same clustering method we are using on the heatmap generation
        # mat_cluster_rows <- sort_hclust(hclust(dist(as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,])),"ward.D2"))
        #plots
        for(color_number in c(200)){
            # color_number=10
            #all
            # define parameter for the rescaling
            scale_par <- 2
            breaks_hm <- seq(-scale_par,scale_par,abs(-scale_par-scale_par)/color_number)
            # custom function to implement mean normalization scaling by a factor of 2 so to have the -2:2 range
            mean_norm <- function(x) {
                ((x - mean(x)) / (max(x) - min(x)))*scale_par
            }

            # mat_cluster_cols <- sort_hclust(hclust(dist(t(as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,]))),"ward.D2"))
            #need to set an order for the samples, based on the classification 

            mat_cluster_cols <- sort_hclust(hclust(dist(t(as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,]))),"ward.D2"))

            # mat_cluster_rows <- sort_hclust(hclust(dist((as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,]))),"ward.D2"))
            # mat_cluster_rows <- sort_hclust_avg(hclust(dist((as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,]))),"ward.D2"))
            #we are doing a MEAN NORMALIZATION, just for plotting purposes
            man_rowscaled3 <- t(apply(as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,]),1,mean_norm))
            man_rowscaled3 <- man_rowscaled3[!rowSums(!is.finite(man_rowscaled3)),]

            pdf(paste0(current_plots_out,"/01_V",color_number,"_heatmap_",current_vs,"_", current_gene_table_name,".pdf"))
                # pheatmap(scale(as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,])),
                # pheatmap(scale(as.data.frame(assay(current_atac_common_rna_72_vst))),
                corrent_out <- pheatmap(man_rowscaled3,
                breaks=breaks_hm,
                # cluster_rows = mat_cluster_rows,
                cluster_rows = TRUE,
                cluster_cols = mat_cluster_cols,
                treeheight_col=20,
                cellwidth = 10,
                show_rownames=FALSE,
                show_colnames=FALSE,
                annotation_col = current_code_df_atac_common_rna_72,
                annotation_colors=current_ann_colors,
                # kmeans_k=3,
                clustering_method="ward.D2",
                # color=inferno(100),
                # color=colorRampPalette(rev(brewer.pal(n = 7, name ="YlGnBu")))(color_number),
                # color=colorRampPalette(rev(brewer.pal(n = 7, name ="RdYlBu")))(color_number),
                color=colorRampPalette(rev(brewer.pal(n = 15, name ="RdBu")))(color_number),
                # color=pal_gsea("default")(12),
                border_color=NA)
            dev.off()
            #test code to extract the order of the row clustering, to be able to compare it between different datasets
            dendrogram_order_name <- paste0(current_table_out,"/heatmap_",current_vs,"_", current_gene_table_name,"_dendrogram_row_sorted.txt")
            dendrogram_order_list <- rownames(man_rowscaled3[corrent_out$tree_row[["order"]],])
            write.table(dendrogram_order_list, file=dendrogram_order_name, sep=" ", quote = FALSE, row.names = FALSE, col.names = TRUE)
        }
    }

    if(write_matrix == TRUE){
        #write Z score transformed tables from vst data and also conversion to CPM for visualization
        transformation_array <- c("zscore","CPM","none")
        for(transform in transformation_array){
            ftransf_name <- paste0(current_table_out,"/heatmap_",current_vs,"_", current_gene_table_name,"_",transform,".txt")
            if(transform == "none"){
                current_zscore <-as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,])
                # current_zscore <-as.data.frame(assay(current_atac_common_rna_72_vst))
            }
            if(transform == "zscore"){
                current_zscore <- as.data.frame(scale(as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,])))
                # current_zscore <- as.data.frame(scale(as.data.frame(assay(current_atac_common_rna_72_vst))))
            }
            if(transform == "CPM"){
                #use EdgeR CPM function for normalization
                current_zscore <- as.data.frame(cpm(as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,])))
                # current_zscore <- as.data.frame(cpm(as.data.frame(assay(current_atac_common_rna_72_vst))))
            }
            current_zscore$id_gene <- rownames(current_zscore)
            current_zscore_symbols <- merge(geneid2symbol_ENSG,current_zscore, by.x=current_gene_id_field,by.y='id_gene')
            write.table(current_zscore_symbols, file=ftransf_name, sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
        }

    }
    # Plot also PCA with only data from the selected lists
    ###PCA
    # pca_vsdata <- plotPCA(vsdata, intgroup="group", returnData = TRUE)
    pl <- plotPCA(current_atac_common_rna_72_vst, intgroup=group_var_name)
    pl <- pl + scale_color_manual(name = group_var_name,values = current_ann_colors$group)
    pl <- pl + theme_bw()
    pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
    pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
    ggsave(filename=paste0(current_plots_out,"/04_PCA_",current_vs,"_", current_gene_table_name,"_T_NT.pdf"),plot=pl,width = 7, height = 4)


    #we can also add an option to generate a boxplot of all selected genes normalized counts, maybe also fold change plot
    # if a flag argument is passed
    if(make_boxplots == TRUE){
        #convert to tibble and use the gene symbols
        # for (current_transform in c("genes_list21_hbvROME_vst","genes_list21_hbvROME_rld")) {
        # current_data_counts <- get(current_transform)
        current_norm_counts <- assay(current_atac_common_rna_72_vst) %>% data.frame() %>% rownames_to_column(var="gene_id") %>% as_tibble()
        # current_norm_counts <- merge(current_norm_counts,geneid2symbol_ENSG, by.x="id_gene",by.y=current_gene_id_field,all.x=TRUE)[,c("symbol",2:length(colnames(current_norm_counts)))] %>% as_tibble()
        # current_norm_counts <- merge(current_norm_counts,geneid2symbol_ENSG, by.x="id_gene",by.y=current_gene_id_field,all.x=TRUE) %>% as_tibble()
        #remove the FS samples, for visualization
        # current_norm_counts <- current_norm_counts %>% dplyr::select(-c(FS1,FS2,FS6,FS12,FS43))
        current_norm_counts_reshaped <- current_norm_counts %>% gather(colnames(current_norm_counts)[2:length(colnames(current_norm_counts))],key = "samplename", value = "normalized_counts")
        # add meta data for plotting
        # We need to convert ALL - (dashes) to . (dots) ,since in the previous passage, this happens on the norm counts samples ids
        current_metaData <- data.frame(id=gsub("-","\\.",rownames(colData(current_atac_common_rna_72_vst))), group=colData(current_atac_common_rna_72_vst)[,group_var_name])
        current_norm_counts_reshaped_meta <- inner_join(current_metaData, current_norm_counts_reshaped, by=c("id" = "samplename"))

        # Plot boxplots for all genes
        # ggplot(geneCounts, aes(x = group, y = log10(count), color = group)) + scale_y_log10() +  geom_boxplot()
        # ggplot(geneCounts, aes(x = group, y = log2(count), fill = group)) + geom_boxplot()
        # current_sample_size_n1 <- unique(current_res_df_subset$n1)
        # current_sample_size_n2 <- unique(current_res_df_subset$n2)

        # # add significance levels to the current subset of genes
        # current_res_df_subset <- current_res_df_subset %>% add_significance("padj")

        # fake_stat.test <- current_norm_counts_reshaped_meta %>% group_by(symbol) %>% t_test(normalized_counts ~ group) %>% adjust_pvalue() %>% add_significance("p.adj") %>% add_xy_position(x = "symbol",dodge = 0.8) %>% select(symbol,y.position,groups,x,xmin,xmax)
        fake_stat.test <- current_norm_counts_reshaped_meta %>% group_by(gene_id) %>% t_test(normalized_counts ~ group) %>% adjust_pvalue() %>% add_significance("p.adj") %>% add_xy_position(x = "gene_id",dodge = 0.8) %>% select(gene_id,y.position,groups,x,xmin,xmax)
        # current_res_df_subset <- current_res_df_subset %>% add_xy_position(x = "symbol")
        # complet_current_res_df_subset <- merge(current_res_df_subset,fake_stat.test, by="gene_id")
        #now add SYMBOLS!!
        # for this dataset, we need to do it only of there is no a symbol column already in the dataset
        # if( !("symbol" %in% colnames(complet_current_res_df_subset))){
        #   print("ADDING MISSING GENE SYMBOL FIELD....")
        #   # complet_current_res_df_subset <- merge(complet_current_res_df_subset,geneid2symbol_ENSG, by.x="gene_id",by.y=current_gene_id_field,all.x=TRUE)
        #   complet_current_res_df_subset <- merge(geneid2symbol_ENSG,complet_current_res_df_subset, by.y="gene_id",by.x=current_gene_id_field,all.y=TRUE)
        # }

        current_norm_counts_reshaped_meta <- merge(geneid2symbol_ENSG,current_norm_counts_reshaped_meta, by.y="gene_id",by.x=current_gene_id_field,all.y=TRUE)

        # pl <- ggplot(current_norm_counts_reshaped_meta)
        # pl <- ggboxplot(current_norm_counts_reshaped_meta, x = "symbol", y = "normalized_counts", fill=group_var_name)
        pl <- ggboxplot(current_norm_counts_reshaped_meta, x = "symbol", y = "normalized_counts", fill="group")
        # pl <- pl + aes(x = symbol,y = normalized_counts, fill = get(group_var_name))
        # pl <- pl + geom_boxplot()
        pl <- pl + scale_fill_manual(name = "Group",values = current_ann_colors$group)
        # pl <- pl + stat_pvalue_manual(complet_current_res_df_subset, x= "symbol", label = "padj.signif",tip.length = 0,hide.ns=TRUE) 
        # pl <- pl + stat_pvalue_manual(complet_current_res_df_subset, x= "symbol", label = "padj",tip.length = 0.01,hide.ns=TRUE) 
        pl <- pl + scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))
        pl <- pl + ggtitle(paste0("Matched samples (",current_sample_size_n1,"+",current_sample_size_n2,")"))
        pl <- pl + ylab("VST Normalized counts")
        pl <- pl + theme(axis.text.x=element_text(size = rel(1.8)))
        pl <- pl + xlab("")
        pl <- pl + theme_bw()
        pl <- pl + theme(axis.title= element_text(size=rel(1.8)))
        pl <- pl + theme(plot.title= element_text(size=rel(1.8),hjust=0.5, face="bold"))
        pl <- pl + theme(axis.text.x = element_text(angle = 45, hjust = 1,size = rel(1.8)))
        pl <- pl + theme(axis.text.y=element_text(size = rel(1.8)))
        ggsave(filename=paste0(current_plots_out,"/06_BOXPLOT_",current_vs,"_", current_gene_table_name,"_T_NT.pdf"),plot=pl,dpi=600,width=21, height=7)
    }

}