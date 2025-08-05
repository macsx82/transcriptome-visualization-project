# REMEMBER: GSEA analyses perform an enrichment analysis taking into account ALL GENES in your dataset
go_kegg_gsea <- function(gene_list,table_prefix,plot_prefix,generate_plot=FALSE, keytype="ENSEMBL", c_ont="BP"){
  library(clusterProfiler)
  library(enrichplot)
  library(org.Hs.eg.db)
  library(ggplot2)
  library(stringr)
  library(yulab.utils)

  print("#########################")
  print("Check function arguments")
  print(table_prefix)
  print(plot_prefix)
  print(generate_plot)
  print("#########################")
  # We have to select the pathway we want to plot, and not generate the plots every time
  # so we set as defaults:
  # generate_plot=FALSE
  # index_pathway=1
  # gene_list=current_DE_results[,c(1,4)]
  # table_prefix=current_list_gsea_table_prefix
  # plot_prefix=current_list_gsea_plot_prefix
  # index_pathway=1
  # generate_plot=TRUE

# gene_list=de_results_geomx_PTvT[,c("GeneID","log2FoldChange")]
# table_prefix=current_list_gsea_table_prefix
# plot_prefix=current_list_gsea_plot_prefix
# generate_plot=TRUE
# keytype="ENTREZID"


  set.seed(42)
  # in this case, gene_list has to be a NAMED VECTOR, with gene names as row names and log fold changes as values
  # the vector must be sorted in decreasing order by log fold change
  ## create the numeric vector
  geneList <- gene_list[,2]
  ## add names
  names(geneList) <- as.character(gene_list[,1])
  ## sort in decreasing order
  geneList <- sort(geneList, decreasing = TRUE)

  # Gene Onthology analysis
  ego3 <- gseGO(geneList     = geneList,
                OrgDb        = org.Hs.eg.db,
                keyType = keytype,
                ont          = c_ont,
                minGSSize    = 5,
                maxGSSize    = 500,
                pvalueCutoff = 0.05,
                verbose      = FALSE)
  if(dim(ego3@result)[1] > 0){
    #####################################################################################################3
    # generate tables 
    write.table(ego3,file=paste0(table_prefix,"_GO",c_ont,"_GSEA.csv"),quote=TRUE,col.names=TRUE, row.names=FALSE,sep="\t")
    #####################################################################################################3
    print("GSEA GO")
    if(generate_plot){
      # We can generate the plots for the top 5 pathways (checking if there are at least 5)
      for(i in 1:min(dim(ego3@result)[1],5)){
        pdf(file=paste0(plot_prefix,"_GSEA_GO",c_ont,"_gsea_",ego3$ID[i],".pdf"),width=15,height=15)
          print(gseaplot(ego3, geneSetID = i, title = ego3$Description[i]))
        dev.off()
      }
    }else{
      print("Not generating any GO plot")
    }
  } else {
    print("############################")
    print("No enriched terms found....")
    print("############################")
  }


  ##########################################################################
  # Kegg analysis
  geneList_entrez <- gene_list[,2]
  # names(geneList_entrez) <- as.character(mapIds(org.Hs.eg.db, keys = gene_list[,1],column = "ENTREZID", keytype = "ENSEMBL",multiVals="asNA"))
  names(geneList_entrez) <- as.character(mapIds(org.Hs.eg.db, keys = as.character(gene_list[,1]),column = "ENTREZID", keytype = keytype,multiVals="asNA"))
  #we want to remove the genes with NA as entrez ids
  geneList_entrez <- geneList_entrez[!is.na(names(geneList_entrez))]
  # and also remove all duplicated entrez ids
  geneList_entrez <- geneList_entrez[!duplicated(names(geneList_entrez))]

  # pippo1 <- as.character(mapIds(org.Hs.eg.db, keys = gene_list[,1],column = "ENTREZID", keytype = "ENSEMBL"))
  # pippo2 <- as.character(mapIds(org.Hs.eg.db, keys = gene_list[,1],column = "ENTREZID", keytype = "ENSEMBL", multiVals="first"))
  # pippo12 <- pippo1[!is.na(pippo1)]
  # pippo22 <- pippo2[!is.na(pippo2)]
  ## sort in decreasing order
  geneList_entrez <- sort(geneList_entrez, decreasing = TRUE)
  
  kk2 <- gseKEGG(geneList     = geneList_entrez,
                 organism     = 'hsa',
                 minGSSize    = 5,
                 pvalueCutoff = 0.05,
                 verbose      = FALSE
                 )

  if(dim(kk2@result)[1] > 0){
    #####################################################################################################3
    # generate tables 
    y <- setReadable(kk2, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
    ## The geneID column is translated to symbol
    write.table(y,file=paste0(table_prefix,"_KEGG_GSEA.csv"),quote=TRUE,col.names=TRUE, row.names=FALSE,sep="\t")
    #####################################################################################################3
    print("GSEA KEGG")
    if(generate_plot){
      for(i in 1:min(dim(y@result)[1],5)){
        pdf(file=paste0(plot_prefix,"_GSEA_KEGG_gsea_",y$ID[i],".pdf"),width=15,height=15)
          print(gseaplot(y, geneSetID = i, title = y$Description[i]))
        dev.off()
      }
    } else {
      print("Not generating any KEGG plot")
    }
  } else {
    print("############################")
    print("No enriched terms found....")
    print("############################")    
  }
}


# GSEA = function(gene_list, GO_file, pval) {
#   set.seed(54321)
#   library(dplyr)
#   library(fgsea)

#   if ( any( duplicated(names(gene_list)) )  ) {
#     warning("Duplicates in gene names")
#     gene_list = gene_list[!duplicated(names(gene_list))]
#   }
#   if  ( !all( order(gene_list, decreasing = TRUE) == 1:length(gene_list)) ){
#     warning("Gene list not sorted")
#     gene_list = sort(gene_list, decreasing = TRUE)
#   }
#   myGO = fgsea::gmtPathways(GO_file)

#   fgRes <- fgsea::fgsea(pathways = myGO,
#                            stats = gene_list,
#                            minSize=15, ## minimum gene set size
#                            maxSize=400, ## maximum gene set size
#                            nperm=10000) %>% 
#                   as.data.frame() %>% 
#                   dplyr::filter(padj < !!pval) %>% 
#                   arrange(desc(NES))
#   message(paste("Number of signficant gene sets =", nrow(fgRes)))

#   message("Collapsing Pathways -----")
#   concise_pathways = collapsePathways(data.table::as.data.table(fgRes),
#                                       pathways = myGO,
#                                       stats = gene_list)
#   fgRes = fgRes[fgRes$pathway %in% concise_pathways$mainPathways, ]
#   message(paste("Number of gene sets after collapsing =", nrow(fgRes)))

#   fgRes$Enrichment = ifelse(fgRes$NES > 0, "Up-regulated", "Down-regulated")
#   filtRes = rbind(head(fgRes, n = 10),
#                   tail(fgRes, n = 10 ))

#   total_up = sum(fgRes$Enrichment == "Up-regulated")
#   total_down = sum(fgRes$Enrichment == "Down-regulated")
#   header = paste0("Top 10 (Total pathways: Up=", total_up,", Down=",    total_down, ")")

#   colos = setNames(c("firebrick2", "dodgerblue2"),
#                  c("Up-regulated", "Down-regulated"))

# g1= ggplot(filtRes, aes(reorder(pathway, NES), NES)) +
#   geom_point( aes(fill = Enrichment, size = size), shape=21) +
#   scale_fill_manual(values = colos ) +
#   scale_size_continuous(range = c(2,10)) +
#   geom_hline(yintercept = 0) +
#   coord_flip() +
#   labs(x="Pathway", y="Normalized Enrichment Score",
#        title=header) + 
#         th

#   output = list("Results" = fgRes, "Plot" = g1)
#   return(output)
# }