#function to generate a customied heatmap

custom_heatmap_geomx <- function(current_geomx_subset,current_project,cluster_columns,color_number,plot_name, annotation_columns,ann_colors,c_width=10,c_height=10,c_cellheight=NULL,plot_title=NULL){
  # parameters
  # current_geomx_subset <- current_geomx_subset
  # current_project <- "Normal"
  # cluster_columns <- TRUE
  # color_number <- 500
  # annotation_columns <- c("SegmentLabel","Class")
  library(pheatmap)
  library(dendsort)
  library("RColorBrewer")
  ###############start with the clustering/plotting
  sort_hclust <- function(...) as.hclust(dendsort(as.dendrogram(...)))
  sort_hclust_reverse <- function(...) as.hclust(dendsort(as.dendrogram(...), isReverse=TRUE))


  # define parameter for the rescaling
  scale_par <- 2
  breaks_hm <- seq(-scale_par,scale_par,abs(-scale_par-scale_par)/color_number)
  # custom function to implement mean normalization scaling by a factor of 2 so to have the -2:2 range
  mean_norm <- function(x) {
    ((x - mean(x)) / (max(x) - min(x)))*scale_par
  }

  #need to set an order for the samples, based on the classification
  # Here, we calculate a distance matrix which tells us the distance between SAMPLES calculated using GENE expression in each sample, this is why it's TRANSPOSED!!!
  # and then we apply hclust function to define clusters and dendrograms for the samples
  # in this case, we are using the log normalized Counts, from our assay 
  mat_cluster_cols <- sort_hclust(hclust(dist(t(as.data.frame(assay(current_geomx_subset,2)))),"ward.D2"))
  # mat_cluster_rows <- sort_hclust(hclust(dist((as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,]))),"ward.D2"))
  # Here we calculate cluster for ROWS, so, we do not transpose the matrix, and calculate the distance between GENES, using the expression values for each SAMPLE

  if(current_project == "REVERSE"){
    mat_cluster_rows <- sort_hclust_reverse(hclust(dist((as.data.frame(assay(current_geomx_subset,2)))),"ward.D2"))
  } else {
    mat_cluster_rows <- sort_hclust(hclust(dist((as.data.frame(assay(current_geomx_subset,2)))),"ward.D2"))
  }
  # We are doing a MEAN NORMALIZATION, just for plotting purposes, and we are doing it by ROWS in the original assay matrix, so we get a normalized value
  # for a gene expression in a sample, based on the expression of the same GENE in all other SAMPLES. We transpose the matrix for plotting.
  if(cluster_columns == TRUE){
    man_rowscaled3 <- t(apply(as.data.frame(assay(current_geomx_subset,2)),1,mean_norm))
  } else {
    man_rowscaled3 <- t(apply(as.data.frame(assay(current_geomx_subset,2)),1,mean_norm))
  }
  # man_rowscaled3 <- t(apply(as.data.frame(assay(current_atac_common_rna_72_vst)[reorder_gene_idx,sort(rownames(current_code_df_atac_common_rna_72))]),1,mean_norm))
  man_rowscaled3 <- man_rowscaled3[!rowSums(!is.finite(man_rowscaled3)),]
  # pdf(paste0("020_V",color_number,"_heatmap_",current_vs,"_", current_signature_title,".pdf"))
  pdf(plot_name,width=c_width,height=c_height)
  # pheatmap(scale(as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,])),
  # pheatmap(scale(as.data.frame(assay(current_atac_common_rna_72_vst))),
  corrent_out <- pheatmap(man_rowscaled3,
            breaks=breaks_hm, 
            cluster_rows = mat_cluster_rows,
            # cluster_rows = FALSE,
            # cluster_rows = TRUE,
            # cluster_cols = mat_cluster_cols,
            # cluster_rows = TRUE,
            cluster_cols = cluster_columns,
            treeheight_col=20,
            treeheight_row=0,
            # cellwidth = cellwidth_val,
            cellheight = c_cellheight,
            show_rownames=T,
            show_colnames=T,
            annotation_col = as.data.frame(colData(current_geomx_subset)[,annotation_columns]),
            annotation_colors=ann_colors,
            # kmeans_k=3,
            clustering_method="ward.D2",
            cutree_cols = 2,
            main=plot_title,
            # cutree_rows = 2,
            # color=inferno(100),
            # color=colorRampPalette(rev(brewer.pal(n = 7, name ="YlGnBu")))(color_number),
            # color=colorRampPalette(rev(brewer.pal(n = 7, name ="RdYlBu")))(color_number),
            color=colorRampPalette(rev(brewer.pal(n = 11, name ="RdBu")))(color_number),
            # color=pal_gsea("default")(12),
            border_color=NA)
  dev.off()
}

##################################################################################################################################
custom_heatmap_multiclass <- function(current_geomx_subset,plot_name,annotation_columns,ann_colors,
                              current_project="Forward",cluster_columns=TRUE,color_number=100,c_width=10,c_height=10,
                              c_cellheight=NULL,cellwidth_val=NULL,show_colnames=TRUE){
  # parameters
  # current_geomx_subset <- raw_current_dds.vsd[,raw_current_dds.vsd$tissue_type == "PDO"]
  # current_project <- "Normal"
  # cluster_columns <- TRUE
  # # cellwidth_val <- 5
  # color_number <- 500
  # annotation_columns <- c("SegmentLabel","Class")
  # annotation_columns <- c("Age_group","Menopausal_state","Tumor_origin","Grade","N","ER_perc_pos_cells","PR_perc_pos_cells","HER2_IHC_score","Subtype","PIK3CA_AKT1","TP53","mut_status","tissue_type")
  library(pheatmap)
  library(dendsort)
  library("RColorBrewer")
  ###############start with the clustering/plotting
  sort_hclust <- function(...) as.hclust(dendsort(as.dendrogram(...)))
  sort_hclust_reverse <- function(...) as.hclust(dendsort(as.dendrogram(...), isReverse=TRUE))


  # define parameter for the rescaling
  scale_par <- 2
  breaks_hm <- seq(-scale_par,scale_par,abs(-scale_par-scale_par)/color_number)
  # custom function to implement mean normalization scaling by a factor of 2 so to have the -2:2 range
  mean_norm <- function(x) {
    ((x - mean(x)) / (max(x) - min(x)))*scale_par
  }

  #need to set an order for the samples, based on the classification
  # Here, we calculate a distance matrix which tells us the distance between SAMPLES calculated using GENE expression in each sample, this is why it's TRANSPOSED!!!
  # and then we apply hclust function to define clusters and dendrograms for the samples
  # in this case, we are using the log normalized Counts, from our assay 
  mat_cluster_cols <- sort_hclust(hclust(dist(t(as.data.frame(assay(current_geomx_subset)))),"ward.D2"))
  # mat_cluster_rows <- sort_hclust(hclust(dist((as.data.frame(assay(current_atac_common_rna_72_vst)[current_select_atac_common_rna_72_vst,]))),"ward.D2"))
  # Here we calculate cluster for ROWS, so, we do not transpose the matrix, and calculate the distance between GENES, using the expression values for each SAMPLE

  if(current_project == "REVERSE"){
    mat_cluster_rows <- sort_hclust_reverse(hclust(dist((as.data.frame(assay(current_geomx_subset)))),"ward.D2"))
  } else {
    mat_cluster_rows <- sort_hclust(hclust(dist((as.data.frame(assay(current_geomx_subset)))),"ward.D2"))
  }
  # We are doing a MEAN NORMALIZATION, just for plotting purposes, and we are doing it by ROWS in the original assay matrix, so we get a normalized value
  # for a gene expression in a sample, based on the expression of the same GENE in all other SAMPLES. We transpose the matrix for plotting.
  if(cluster_columns == TRUE){
    man_rowscaled3 <- t(apply(as.data.frame(assay(current_geomx_subset)),1,mean_norm))
  } else {
    man_rowscaled3 <- t(apply(as.data.frame(assay(current_geomx_subset)),1,mean_norm))
  }
  # man_rowscaled3 <- t(apply(as.data.frame(assay(current_atac_common_rna_72_vst)[reorder_gene_idx,sort(rownames(current_code_df_atac_common_rna_72))]),1,mean_norm))
  man_rowscaled3 <- man_rowscaled3[!rowSums(!is.finite(man_rowscaled3)),]
  # pdf(paste0("020_V",color_number,"_heatmap_",current_vs,"_", current_signature_title,".pdf"))
  # plot_name <- "PDO_samples_heatmap.pdf"
  # c_height <- 15
  # c_width <- 10
  # pdf(plot_name,width=c_width,height=c_height)
  corrent_out <- pheatmap::pheatmap(man_rowscaled3,
            breaks=breaks_hm, 
            # cluster_rows = mat_cluster_rows,
            cluster_cols = mat_cluster_cols,
            cluster_rows = TRUE,
            # cluster_cols = cluster_columns,
            # cluster_cols = TRUE,
            # treeheight_col=20,
            # treeheight_row=0,
            cellwidth = cellwidth_val,
            cellheight = c_cellheight,
            show_rownames=F,
            show_colnames=show_colnames,
            annotation_col = as.data.frame(colData(current_geomx_subset)[,annotation_columns]),
            # annotation_colors=ann_colors,
            # kmeans_k=3,
            clustering_method="ward.D2",
            # cutree_cols = 2, 
            # cutree_rows = 2,
            # color=inferno(100),
            # color=colorRampPalette(rev(brewer.pal(n = 7, name ="YlGnBu")))(color_number),
            # color=colorRampPalette(rev(brewer.pal(n = 7, name ="RdYlBu")))(color_number),
            color=colorRampPalette(rev(brewer.pal(n = 11, name ="RdBu")))(color_number),
            # color=pal_gsea("default")(12),
            filename=plot_name,
            border_color=NA)
  # dev.off()
}