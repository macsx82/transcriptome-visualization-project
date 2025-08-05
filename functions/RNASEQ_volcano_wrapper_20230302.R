# Use the info on the GSEA list vs 614 genes to get data from our results on the significant genes
#add a scatterplot also for the gsea genes
rna_volcano <- function(gsea_tbl,volcano_gsea_df,outfile_name,x_merge_col,y_merge_col,all_names=FALSE,lfc_sig_thr=0.6){
	# load extra fonts for plotting
	extrafont::loadfonts(quiet=T)
	# define which kind of result we are going to use Shrinked LFC or not
	# gsea_tbl <- iron_39_genes_ENSG
	# volcano_gsea_df <- shrink_res_df
	# outfile_name <- paste0(current_plots_out,"/VOLCANO_IRON_met_FC_all_lists.pdf")
	# x_merge_col <- "ensembl_gene_id"
	# y_merge_col <- "gene_id"
	# all_names=FALSE
	if (dim(gsea_tbl)[1] > 0) {
		# since it can happen that we have multiple columns named as "symbol" after the dataset merge,
		# we need to find a way to remove one of them and rename it 
		all_gsea_met_list_DA_TvsNT <- (merge(gsea_tbl,volcano_gsea_df,by.x=x_merge_col, by.y=y_merge_col,all.x=T))
		# check how many "symbol" columns we have
		# if(length(grep("symbol\\.",names(all_gsea_met_list_DA_TvsNT))) > 1){
		#get how many columns named "symbol.somethig" we have and keep the first one only
		symbol_col <- names(all_gsea_met_list_DA_TvsNT)[grep("symbol\\.*",names(all_gsea_met_list_DA_TvsNT))[1]]
		# all_gsea_met_list_DA_TvsNT <- all_gsea_met_list_DA_TvsNT[,c(symbol_col,"ensembl_gene_id","baseMean","log2FoldChange","padj")]
		# names(all_gsea_met_list_DA_TvsNT) <- c("symbol","ensembl_gene_id","baseMean","log2FoldChange","padj")
		all_gsea_met_list_DA_TvsNT <- all_gsea_met_list_DA_TvsNT[,c(symbol_col,"baseMean","log2FoldChange","padj")]
		names(all_gsea_met_list_DA_TvsNT) <- c("symbol","baseMean","log2FoldChange","padj")
		# all_gsea_met_list_DA_TvsNT <- (merge(gsea_tbl,volcano_gsea_df,by.x=x_merge_col, by.y=y_merge_col,all.x=T))[,c("id_gene","ensembl_gene_id","log2FoldChange","padj")]

		# add a column of NAs
		all_gsea_met_list_DA_TvsNT$diffexpressed <- "NO"
		# if log2Foldchange > 0.6 and pvalue < 0.05, set as "UP" 
		all_gsea_met_list_DA_TvsNT$diffexpressed[all_gsea_met_list_DA_TvsNT$log2FoldChange >= lfc_sig_thr & all_gsea_met_list_DA_TvsNT$padj < 0.05] <- "UP"
		# if log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
		all_gsea_met_list_DA_TvsNT$diffexpressed[all_gsea_met_list_DA_TvsNT$log2FoldChange <= -lfc_sig_thr & all_gsea_met_list_DA_TvsNT$padj < 0.05] <- "DOWN"

		# Now write down the name of genes beside the points...
		# Create a new column "delabel" to de, that will contain the name of genes differentially expressed (NA in case they are not)
		all_gsea_met_list_DA_TvsNT$delabel <- NA
		all_gsea_met_list_DA_TvsNT$delabel[all_gsea_met_list_DA_TvsNT$diffexpressed != "NO"] <- all_gsea_met_list_DA_TvsNT$symbol[all_gsea_met_list_DA_TvsNT$diffexpressed != "NO"]

		all_gsea_met_list_DA_TvsNT$diffexpressed <- factor(all_gsea_met_list_DA_TvsNT$diffexpressed, levels = c("NO", "UP", "DOWN"))
		# print(all_gsea_met_list_DA_TvsNT)
		# need to remove data with p.adj == NA
		all_gsea_met_list_DA_TvsNT <- subset(all_gsea_met_list_DA_TvsNT, !is.na(padj))
		# need to add an axis limit calculation...we will use the maximum and minimum value plus 1
		x_axis_plot_limits <- c(min(all_gsea_met_list_DA_TvsNT$log2FoldChange)-1,max(all_gsea_met_list_DA_TvsNT$log2FoldChange)+1)
		print("X AXIS LIMIT VOLCANO")
		print(x_axis_plot_limits)
		print("X AXIS LIMIT VOLCANO")
		# Finally, we can organize the labels nicely using the "ggrepel" package and the geom_text_repel() function
		# load library
		# now plot adding up all layers we have seen so far!
		if(is.logical(all_names) && all_names == TRUE ){
			pl <- ggplot(all_gsea_met_list_DA_TvsNT, aes(x=log2FoldChange, y=-log10(padj), label=symbol, group=diffexpressed))

		} else if(is.vector(all_names)) {
			#lookup gene names in the table to get the correct label name
			all_gsea_met_list_DA_TvsNT$custom_label <- NA
			all_gsea_met_list_DA_TvsNT$custom_label[all_gsea_met_list_DA_TvsNT$symbol %in% all_names] <- all_gsea_met_list_DA_TvsNT$symbol[all_gsea_met_list_DA_TvsNT$symbol %in% all_names]
			pl <- ggplot(all_gsea_met_list_DA_TvsNT, aes(x=log2FoldChange, y=-log10(padj), label=custom_label, group=diffexpressed))
		} else {
			pl <- ggplot(all_gsea_met_list_DA_TvsNT, aes(x=log2FoldChange, y=-log10(padj), label=delabel, group=diffexpressed))
		}

		pl <- pl + theme_minimal()
		pl <- pl + theme(text=element_text(size=21, face="bold"))
		pl <- pl + geom_point(size=3, aes(shape=diffexpressed, color=diffexpressed))
		# pl <- pl + geom_text(size=3)
		pl <- pl + geom_text_repel(size=5,max.overlaps=3, face="bold")
		# pl <- pl + geom_label_repel(size=3,max.overlaps=2)
		# pl <- pl + scale_color_manual(values=c("blue", "black", "red"))
		pl <- pl + guides(shape="none")
		pl <- pl + scale_shape_manual(name="", values = c(19,17,15), drop = FALSE)
		# pl <- pl + scale_color_viridis(name="DE (|LFC| > 0.6, pval < 0.05)" , discrete=TRUE, drop = FALSE)
		pl <- pl + scale_color_manual(name="",values=c("#000000","#B2182B","#2166AC"))
		# pl <- pl + geom_vline(xintercept=c(-0.6, 0.6), col="red")
		# pl <- pl + geom_hline(yintercept=-log10(0.05), col="red")
		pl <- pl + xlab("\nLog2 Fold change")
		pl <- pl + ylab("-Log10(p-value)\n")
		# pl <- pl + scale_x_continuous(limits=x_axis_plot_limits)
		# pl <- pl + xlim(min(all_gsea_met_list_DA_TvsNT$log2FoldChange)-1,max(all_gsea_met_list_DA_TvsNT$log2FoldChange)+1)
		# pl <- pl + expand_limits(y=300)
		# pl <- pl + geom_jitter(height = 0.25)
		# pl <- pl + labs(color="DE (|LFC| > 0.6, pval < 0.05)")
		# pl <- pl + theme(plot.title= element_text(size=rel(1.8),hjust=0.5, face="bold"))
		# pl <- pl + theme(text=element_text(family="Arial", face="bold"))
		# pl <- pl + theme(axis.title= element_text(size=rel(1.2)))
		pl <- pl + theme(axis.title= element_text(size=21))
		pl <- pl + theme(legend.text= element_text(size =rel(1.2)), legend.title = element_text(size = rel(1.2)),legend.position="none",legend.box="vertical")
		# pl <- pl + theme(legend.text= element_text(size = rel(1.2)), legend.title = element_text(size = rel(1.2)),legend.position="top",legend.box="vertical")
		pl <- pl + geom_vline(aes(xintercept = 0), linewidth=1.5)
		pl <- pl + theme(axis.line.x = element_line(color="black",linewidth=1.5))
		pl <- pl + theme(axis.text.x=element_text(size = 21))
		pl <- pl + theme(axis.text.y=element_text(size = 21))
		pl <- pl + theme(panel.grid.major = element_blank(),panel.grid.minor = element_blank())
		# pl <- pl + guides(shape="none")
		# ggsave(filename=paste0(current_plots_out,"/scatterplot_GSEA_met_FC_all_lists.pdf"),plot=pl)
		# ggsave(filename=outfile_name,plot=pl, width = 8, height = 8)
		# ggsave(filename=outfile_name,plot=pl, width = 5, height = 5)
		ggsave(filename=outfile_name,plot=pl, scale=0.5)
		
	} else {
		print("No genes in the list....")
	}
}

