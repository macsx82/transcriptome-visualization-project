# add service plots for the main results, not LFC0.6 corrected
service_plots <- function(res_plot_df,pca_dataset,plot_prefix,group_var_name,ann_colors,lfc_sig_thr=0.6){
	options(ggrepel.max.overlaps = Inf)
	# res_plot_df <- current_dds.shrink_res_df
	# pca_dataset <- clean_current_dds.vsd
	# plot_prefix <- plot_prefix
	# group_var_name <- current_variable
	# ==============================================================================================================
	# MA-plot : display a log ratio (M) vs an average (A) in order to visualize the differences between two groups.
	# ==============================================================================================================
	# Set a boolean column for significance
	ma_res_plot_df <- res_plot_df
	ma_res_plot_df$significant <- ifelse(ma_res_plot_df$padj < 0.05, "Significant", NA)

	# Let's add some more detail to the standard DEseq2 plot
	pl <- ggplot(ma_res_plot_df, aes(baseMean, log2FoldChange, colour=padj))
	pl <- pl + geom_point(size=1)
	pl <- pl + scale_y_continuous(limits=c(-3, 3), oob=squish)
	pl <- pl + scale_x_log10()
	pl <- pl + geom_hline(yintercept = 0, colour="darkorchid4", size=1, linetype="longdash")
	pl <- pl + labs(x="mean of normalized counts", y="log fold change")
	pl <- pl + scale_colour_viridis(direction=-1, trans='sqrt')
	pl <- pl + theme_bw()
	# pl <- pl + geom_density_2d(colour="black", size=2)
	ggsave(filename=paste0(plot_prefix,"_MA_plot_standard.pdf"),plot=pl)


	# ==============================================================================================================
	# VOLCANO PLOT
	# ==============================================================================================================
	# add a column of NAs
	volcano_df <- res_plot_df
	volcano_df$diffexpressed <- "NO"
	# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP" 
	volcano_df$diffexpressed[volcano_df$log2FoldChange > lfc_sig_thr & volcano_df$padj < 0.05] <- "UP"
	# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
	volcano_df$diffexpressed[volcano_df$log2FoldChange < -lfc_sig_thr & volcano_df$padj < 0.05] <- "DOWN"
	volcano_df$diffexpressed <- as.factor(volcano_df$diffexpressed)
	# Finally, we can organize the labels nicely using the "ggrepel" package and the geom_text_repel() function
	# now plot adding up all layers we have seen so far!
	pl <- ggplot(volcano_df, aes(x=log2FoldChange, y=-log10(padj)))
	pl <- pl + geom_point(size=4,aes(color=diffexpressed))
	pl <- pl + scale_color_viridis(discrete=TRUE)
	pl <- pl + xlab("Log2 Fold change")
	pl <- pl + ylab("-Log10(p-value)")
	pl <- pl + theme_minimal()
	pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
	pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
	pl <- pl + geom_vline(aes(xintercept = 0))
	pl <- pl + theme(axis.line.x = element_line(color="black"),axis.text.x=element_text(size = rel(1.2)))
	ggsave(filename=paste0(plot_prefix,"_VOLCANO_plot_standard.pdf"),plot=pl)

	# ==============================================================================================================
	# PCA
	# ==============================================================================================================
	#test pca with different normalizations eoth plotPCA function
	if ("sex" %in% names(colData(pca_dataset))){
		pca_vsdata <- plotPCA(pca_dataset, intgroup=c(group_var_name,"sex"), returnData=TRUE, ntop=1000)
		# pl <- plotPCA(pca_dataset, intgroup=group_var_name)
		pl <- ggplot(pca_vsdata, aes(x=PC1,y=PC2, color=get(group_var_name)))
		# pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
		pl <- pl + geom_point(size=4,aes(shape=sex))
	}else{
		pca_vsdata <- plotPCA(pca_dataset, intgroup=group_var_name, returnData=TRUE,ntop=1000)
		# pl <- plotPCA(pca_dataset, intgroup=group_var_name)
		pl <- ggplot(pca_vsdata, aes(x=PC1,y=PC2, color=get(group_var_name)))
		# pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
		pl <- pl + geom_point(size=4)
	}
	pl <- pl + scale_colour_manual(name = "Group",values = ann_colors$group)
	pl <- pl + theme_bw()
    pl <- pl + ylab(paste0("PC2 (", round(attr(pca_vsdata,'percentVar')[2]*100,2),"%)"))
    pl <- pl + xlab(paste0("PC1 (", round(attr(pca_vsdata,'percentVar')[1]*100,2),"%)"))
	pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
	pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
	ggsave(filename=paste0(plot_prefix,"_PCA_plot_standard.pdf"),plot=pl,width = 7, height = 4)

	# ==============================================================================================================
	# Plot also PCA with non significant DE genes
	# ==============================================================================================================
	pca_dataset_nosig <- subset(pca_dataset,rownames(pca_dataset) %in% rownames(subset(res_plot_df, padj > 0.05)))
	if ("sex" %in% names(colData(pca_dataset))){
		pca_vsdata_nosig <- plotPCA(pca_dataset_nosig, intgroup=c(group_var_name,"sex"), returnData=TRUE, ntop=1000)
		# pl <- plotPCA(pca_dataset, intgroup=group_var_name)
		pl <- ggplot(pca_vsdata_nosig, aes(x=PC1,y=PC2, color=get(group_var_name)))
		# pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
		pl <- pl + geom_point(size=4,aes(shape=sex))
	}else{
		pca_vsdata_nosig <- plotPCA(pca_dataset_nosig, intgroup=group_var_name, returnData=TRUE,ntop=1000)
		# pl <- plotPCA(pca_dataset, intgroup=group_var_name)
		pl <- ggplot(pca_vsdata_nosig, aes(x=PC1,y=PC2, color=get(group_var_name)))
		# pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
		pl <- pl + geom_point(size=4)
	}

	# pl <- plotPCA(pca_dataset_nosig, intgroup=group_var_name)
	# pl <- plotPCA(pca_dataset_nosig, intgroup=group_var_name)
	# pl <- ggplot(pca_vsdata, aes(x=PC1,y=PC2, color=group_var_name))
	pl <- pl + scale_colour_manual(name = "Group",values = ann_colors$group)
	# pl <- pl + geom_point(aes(shape=(colData(pca_dataset_nosig))$sex))
	pl <- pl + theme_bw()
	pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
	pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
	ggsave(filename=paste0(plot_prefix,"_PCA_plot_standard_NONSIG.pdf"),plot=pl,width = 7, height = 4)

}

#define service plot functions for other datasets, like microarray
service_plots_microarray <- function(res_plot_df,pca_dataset,plot_prefix,group_var_name,ann_colors,lfc_sig_thr=0.6,plot_subset=NULL){
	options(ggrepel.max.overlaps = Inf)
	# res_plot_df <- current_dds.shrink_res_df
	# pca_dataset <- current_normalized.data
	# plot_prefix <- plot_prefix
	# group_var_name <- current_variable
	# MA-plot : display a log ratio (M) vs an average (A) in order to visualize the differences between two groups.
	# Set a boolean column for significance
	ma_res_plot_df <- res_plot_df
	ma_res_plot_df$significant <- ifelse(ma_res_plot_df$padj < 0.05, "Significant", NA)

	# Let's add some more detail to the standard DEseq2 plot
	pl <- ggplot(ma_res_plot_df, aes(baseMean, log2FoldChange, colour=padj))
	pl <- pl + geom_point(size=1)
	pl <- pl + scale_y_continuous(limits=c(-3, 3), oob=squish)
	pl <- pl + scale_x_log10()
	pl <- pl + geom_hline(yintercept = 0, colour="darkorchid4", size=1, linetype="longdash")
	pl <- pl + labs(x="mean of normalized counts", y="log fold change")
	pl <- pl + scale_colour_viridis(direction=-1, trans='sqrt')
	pl <- pl + theme_bw()
	# pl <- pl + geom_density_2d(colour="black", size=2)
	ggsave(filename=paste0(plot_prefix,"_MA_plot_standard.pdf"),plot=pl)


	# VOLCANO PLOT
	# add a column of NAs
	volcano_df <- res_plot_df
	volcano_df$diffexpressed <- "NO"
	# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP" 
	volcano_df$diffexpressed[volcano_df$log2FoldChange > lfc_sig_thr & volcano_df$padj < 0.05] <- "UP"
	# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
	volcano_df$diffexpressed[volcano_df$log2FoldChange < -lfc_sig_thr & volcano_df$padj < 0.05] <- "DOWN"

	# Finally, we can organize the labels nicely using the "ggrepel" package and the geom_text_repel() function
	# now plot adding up all layers we have seen so far!
	pl <- ggplot(volcano_df, aes(x=log2FoldChange, y=-log10(padj)))
	pl <- pl + geom_point(size=4,aes(color=diffexpressed))
	pl <- pl + scale_color_viridis(discrete=TRUE)
	pl <- pl + xlab("Log2 Fold change")
	pl <- pl + ylab("-Log10(p-value)")
	pl <- pl + theme_minimal()
	pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
	pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
	pl <- pl + geom_vline(aes(xintercept = 0))
	pl <- pl + theme(axis.line.x = element_line(color="black"),axis.text.x=element_text(size = rel(1.2)))
	ggsave(filename=paste0(plot_prefix,"_VOLCANO_plot_standard.pdf"),plot=pl)

	# if(plot_subset == "PCA"){
	###PCA
	#test pca with different normalizations eoth plotPCA function
	# pca_dataset <- current_normalized.data
	current_exp_data <- exprs(pca_dataset)
	PCA <- prcomp(t(current_exp_data), scale = FALSE)
	percentVar <- round(100*PCA$sdev^2/sum(PCA$sdev^2),1)
	sd_ratio <- sqrt(percentVar[2] / percentVar[1])

	# PCA$names
	if ("sex" %in% names(pData(pca_dataset))){
		dataGG <- data.frame(PC1 = PCA$x[,1], PC2 = PCA$x[,2], group = pData(pca_dataset)[,group_var_name] ,sex=pData(pca_dataset)$sex)
		# pl <- ggplot(dataGG, aes(x=PC1,y=PC2, color=get(group_var_name)))
		pl <- ggplot(dataGG, aes(x=PC1,y=PC2, color=group))
		pl <- pl + geom_point(size=4,aes(shape=sex))
	}else{
		dataGG <- data.frame(PC1 = PCA$x[,1], PC2 = PCA$x[,2],group = pData(pca_dataset)[,group_var_name])
		# pl <- ggplot(dataGG, aes(x=PC1,y=PC2, color=get(group_var_name)))
		pl <- ggplot(dataGG, aes(x=PC1,y=PC2, color=group))
		pl <- pl + geom_point(size=4)
	}
	pl <- pl + scale_colour_manual(name = "Group",values = ann_colors$group)
	# pl <- pl + geom_label(aes(label = rownames(PCA$x)))
	pl <- pl + theme_bw()
	pl <- pl + xlab(paste0("PC1, VarExp: ", percentVar[1], "%"))
	pl <- pl + ylab(paste0("PC2, VarExp: ", percentVar[2], "%"))
	pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
	pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
	ggsave(filename=paste0(plot_prefix,"_PCA_plot_standard.pdf"),plot=pl,width = 7, height = 4)

	# # Plot also PCA with non significant DE genes
	# pca_dataset_nosig <- subset(pca_dataset,rownames(pca_dataset) %in% rownames(subset(res_plot_df, padj > 0.05)))
	# if ("sex" %in% names(colData(pca_dataset))){
	# 	pca_vsdata_nosig <- plotPCA(pca_dataset_nosig, intgroup=c(group_var_name,"sex"), returnData=TRUE)
	# 	# pl <- plotPCA(pca_dataset, intgroup=group_var_name)
	# 	pl <- ggplot(pca_vsdata_nosig, aes(x=PC1,y=PC2, color=get(group_var_name)))
	# 	# pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
	# 	pl <- pl + geom_point(size=4,aes(shape=sex))
	# }else{
	# 	pca_vsdata_nosig <- plotPCA(pca_dataset_nosig, intgroup=group_var_name, returnData=TRUE)
	# 	# pl <- plotPCA(pca_dataset, intgroup=group_var_name)
	# 	pl <- ggplot(pca_vsdata_nosig, aes(x=PC1,y=PC2, color=get(group_var_name)))
	# 	# pl <- pl + geom_point(size=4,aes(shape=sex, color=ann_colors$group))
	# 	pl <- pl + geom_point(size=4)
	# }

	# # pl <- plotPCA(pca_dataset_nosig, intgroup=group_var_name)
	# # pl <- plotPCA(pca_dataset_nosig, intgroup=group_var_name)
	# # pl <- ggplot(pca_vsdata, aes(x=PC1,y=PC2, color=group_var_name))
	# pl <- pl + scale_colour_manual(name = "Group",values = ann_colors$group)
	# # pl <- pl + geom_point(aes(shape=(colData(pca_dataset_nosig))$sex))
	# pl <- pl + theme_bw()
	# pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
	# pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)))
	# ggsave(filename=paste0(plot_prefix,"_PCA_plot_standard_NONSIG.pdf"),plot=pl,width = 7, height = 4)
	# }


}


