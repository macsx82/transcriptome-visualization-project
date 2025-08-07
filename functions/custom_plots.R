#custom function to get more PCA components following example from https://support.bioconductor.org/p/9141885/
plotPCA_multiple = function(object, intgroup="condition", ntop=10000, returnData=TRUE,nPC=10, colorVar="condition"){
    # object <- raw_current_dds.vsd
    # intgroup=c("shortLetterCode","ishak_fixed").
    # colorVar <- ishak_fixed
    #test pca with different normalizations with a CUSTOM plotPCA function
    source(paste0(base_r_scripts,'/DESeq2plotPCAcustom.R'))
    # pca_all <- plotPCA(raw_current_dds.vsd, intgroup="condition", returnData=TRUE,ntop=10000)
    pca_all <- plotPCAcustom(object, intgroup=intgroup, returnData=returnData,ntop=ntop,nPC=nPC)

    # want to add some labels
    # pca_all$replicate <- gsub("Lione\\.HepG2\\..+\\.","",pca_all$name)
    # pca_all$replicate <- gsub(".[a-z,A-Z,0-9]*\\..*([0-9]+)$","\\1",pca_all$name)
    #and plot 4 PC
    pc_comp <- list(c(1,2),c(1,3),c(2,3),c(3,4))
    for (pc_couple in pc_comp){
        print(pc_couple)
        pl <- ggplot(pca_all, aes(x=get(paste0("PC",pc_couple[1])),y=get(paste0("PC",pc_couple[2])), color=get(colorVar)))
        # pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
        pl <- pl + geom_point(size=4, aes(shape=shortLetterCode))
        # pl <- pl + geom_point(size=4)
        pl <- pl + scale_color_viridis(name="Fibrosis group" , discrete=TRUE)
        # pl <- pl + stat_ellipse(type="norm", linetype=2)
        pl <- pl + ylab(paste0("PC",pc_couple[2]," (", round(attr(pca_all,'percentVar')[pc_couple[2]]*100,2),"%)"))
        pl <- pl + xlab(paste0("PC",pc_couple[1]," (", round(attr(pca_all,'percentVar')[pc_couple[1]]*100,2),"%)"))
        pl <- pl + theme_bw()
        pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
        pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
        ggsave(filename=paste0(plot_prefix,"_PCA",paste(pc_couple,collapse=""),"_plot_standard.pdf"),plot=pl,width = 14, height = 4)
    }
}


# Function to create PCA plot
createPCAPlot <- function(dds, current_intgroup) {
  pca_data <- plotPCA(vst(dds), intgroup = current_intgroup, returnData = TRUE)
  pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = get(current_intgroup))) +
    geom_point() +
    labs(x = "PC1", y = "PC2", title = "PCA Plot") +
    theme_minimal()
  return(pca_plot)
}

#function to generate a standard heatmap for DE genes
generateHeatmap <- function(data, annotation, annotation_colors, colorbar,current_sort="standard",man_cluster_columns=TRUE) {
  library(pheatmap)
  library(dendsort)
  library("RColorBrewer")

  ###############start with the clustering/plotting
  #define custom sorting functions for hclust
  sort_hclust <- function(...) as.hclust(dendsort(as.dendrogram(...)))
  sort_hclust_reverse <- function(...) as.hclust(dendsort(as.dendrogram(...), isReverse=TRUE))

  # define parameter for the rescaling
  # scale_par <- 2
  # breaks_hm <- seq(-scale_par,scale_par,abs(-scale_par-scale_par)/color_number)

  #need to set an order for the samples, based on the classification
  # Here, we calculate a distance matrix which tells us the distance between SAMPLES calculated using GENE expression in each sample, this is why it's TRANSPOSED!!!
  # and then we apply hclust function to define clusters and dendrograms for the samples
  # in this case, we are using the log normalized Counts, from our assay 
  # Here we calculate cluster for ROWS, so, we do not transpose the matrix, and calculate the distance between GENES, using the expression values for each SAMPLE
  if(current_sort == "REVERSE"){
    mat_cluster_rows <- sort_hclust_reverse(hclust(dist((as.data.frame(data))),"ward.D2"))
  } else {
    mat_cluster_rows <- sort_hclust(hclust(dist((as.data.frame(data))),"ward.D2"))
  }
  # We are doing a MEAN NORMALIZATION, just for plotting purposes, and we are doing it by ROWS in the original assay matrix, so we get a normalized value
  # for a gene expression in a sample, based on the expression of the same GENE in all other SAMPLES. We transpose the matrix for plotting.
  man_rowscaled3 <- t(apply(as.data.frame(data),1,mean_norm))
  man_rowscaled3 <- man_rowscaled3[!rowSums(!is.finite(man_rowscaled3)),]
  #We provide a manual clustering
  if(man_cluster_columns == TRUE){
    # man_rowscaled3 <- t(apply(as.data.frame(data),1,mean_norm))
    mat_cluster_cols <- sort_hclust(hclust(dist(t(as.data.frame(data))),"ward.D2"))
  } else {
    mat_cluster_cols <- TRUE
  }

  pheatmap::pheatmap(man_rowscaled3,
            cluster_cols = mat_cluster_cols,
            cluster_rows = TRUE,
            show_rownames=FALSE,
            show_colnames=FALSE,
            annotation_col = annotation,
            annotation_colors = annotation_colors, 
            clustering_method="ward.D2",
            color=colorRampPalette(rev(brewer.pal(n = 11, name ="RdBu")))(100),
            border_color = NA, 
            main = "Heatmap of 10000 most Variable Genes"
            # color = colorbar, 
            # breaks=breaks_hm, 
            # cluster_rows = mat_cluster_rows,
            # cluster_cols = cluster_columns,
            # cluster_cols = TRUE,
            # treeheight_col=20,
            # treeheight_row=0,
            # cellwidth = cellwidth_val,
            # cellheight = c_cellheight,
            # annotation_col = as.data.frame(colData(data)[,annotation_columns]),
            # annotation_colors=ann_colors,
            # kmeans_k=3,
            # cutree_cols = 2, 
            # cutree_rows = 2,
            # color=inferno(100),
            # color=colorRampPalette(rev(brewer.pal(n = 7, name ="YlGnBu")))(color_number),
            # color=colorRampPalette(rev(brewer.pal(n = 7, name ="RdYlBu")))(color_number),
            # color=pal_gsea("default")(12),
            )


  # pheatmap(data, 
  #          scale = "row", 
  #          border_color = NA, 
  #          clustering_method = "ward.D2", 
  #          cluster_cols = TRUE, 
  #          cluster_rows = TRUE, 
  #          annotation_col = annotation, 
  #          annotation_colors = annotation_colors, 
  #          color = colorbar, 
  #          show_rownames = FALSE, 
  #          show_colnames = FALSE, 
  #          main = "Heatmap of 10000 most Variable Genes")
}






#function to generate an enhanced volcano plot
library(EnhancedVolcano)

generateVolcanoPlot <- function(res, title = 'Volcano Plot', subtitle = 'Differential Expression', caption = NULL) {
  EnhancedVolcano(
    res,
    lab = rownames(res),
    x = 'log2FoldChange',
    y = 'padj',
    xlim = c(-10, 10),
    legendPosition = "right",
    legendIconSize = 3,
    title = title,
    subtitle = subtitle,
    caption = caption
  )
}

#function to generate the heatmap starting from a sample x sample distance matrix
heatmap_DE <- function(sampleDistMatrix,sampleDists){

  pheatmap(sampleDistMatrix, 
    clustering_distance_rows = sampleDists,
    clustering_distance_cols = sampleDists,
    col = viridis(100),
    show_rownames = TRUE,  # Do not show row names
    show_colnames = TRUE,  # Do not show column names
    main = "Sample by sample correlation distance based on gene expression")
}

# function to generate boxplot for genes using CPM
generateGeneBoxplot <- function(data, gene_symbols, current_variable, reference_state, alt_state) {
  # data is a DESeqDataSet object
  # data <- current_dds
  # gene_symbols <- input$selected_gene
  # Extract expression values for the specified genes
  # gene_expression <- cpm(data, normalized=TRUE)[gene_symbols, , drop = FALSE]
  gene_expression <- assay(data)[gene_symbols, , drop = FALSE]
  # gene_expression <- cpm[gene_symbols, , drop = FALSE]
  # extract gene names using the ESN gene IDs
  # browser()
  gene_names <- (rowData(data)[gene_symbols, , drop = FALSE])$symbol
  # Create a data frame for plotting
  plot_data <- data.frame(
    Gene = rep(gene_names, each = ncol(gene_expression)),
    Condition = rep(colData(data)[,current_variable], times = length(gene_symbols)),
    Expression = as.vector(t(gene_expression))
  )
  
  # Adjust the number of columns in facet_wrap based on the number of selected genes
  num_cols <- length(gene_symbols)
  #define custom colors by current condition
  custom_fill_colors <- c(col_pop(reference_state), col_pop(alt_state))
  names(custom_fill_colors) <- c(reference_state,alt_state)
  # Plotting boxplot
  gene_boxplot <- ggplot(plot_data, aes(x = Condition, y = Expression, fill = Condition)) +
    geom_boxplot() +
    facet_wrap(~ Gene, ncol = num_cols, scales = "free_y") + # Separate plots for each gene
    labs(x = "Condition", y = "Expression (VST normalized)", title = "Expression of Selected Genes by Condition") +
    theme_minimal() +
    scale_fill_manual(values = custom_fill_colors) +
    theme(
      plot.title = element_text(size = 20, face = "bold"),    # Title font size
      axis.title.x = element_text(size = 14),                 # X-axis title font size
      axis.title.y = element_text(size = 14),                 # Y-axis title font size
      axis.text.x = element_text(size = 12),                  # X-axis text font size
      axis.text.y = element_text(size = 12),                  # Y-axis text font size
      strip.text = element_text(size = 12),                   # Facet labels font size
      legend.title = element_text(size = 14),                 # Legend title font size
      legend.text = element_text(size = 12)                   # Legend text font size
    )
  
  return(gene_boxplot)
}
