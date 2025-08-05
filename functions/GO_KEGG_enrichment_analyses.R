#wrapper or functions or similar to perform GO and KEGG enrichment analyses on a subset of genes of interest
###############################################################################################################################
# New GO enrichment function
go_enrich <- function(gene_df,table_prefix,plot_prefix,n_to_show=20,gene_key="SYMBOL",c_ont="BP"){
    library(clusterProfiler)
    library(enrichplot)
    library(org.Hs.eg.db)
    library(msigdbr)
    library(ggplot2)
    library(stringr)
    library(yulab.utils)

    #Need a list of genes names and fold changes from the results tables
    # gene_list <-de_genes[,c("ensembl_gene_id","log2FoldChange")]
    # table_prefix <- current_list_enrich_table_prefix
    # plot_prefix <- current_list_enrich_plot_prefix
    # n_to_show=20
    # gene_key="SYMBOL" | "ENSEMBL"

    # gene_df <- de_genes[,c("ensembl_gene_id","log2FoldChange")]
    gene_list <- gene_df[,1]
    # table_prefix <-current_list_enrich_table_prefix
    # plot_prefix <-current_list_enrich_plot_prefix
    # n_to_show=20
    # gene_key="ENSEMBL"
    if(length(gene_list) > 2){
        #this is performed looking at the Biological Processes (BP) onthology. We can use also ALL, or other onthologies
        # Biological Process (BP), Molecular Function (MF) and Cellular Component (CC)
        ego <- enrichGO(gene_list, OrgDb = "org.Hs.eg.db",keyType =gene_key, ont=c_ont, readable=TRUE,pvalueCutoff=0.06)
        # ego <- enrichGO(gene_list, OrgDb = "org.Hs.eg.db",keyType ="SYMBOL", ont="BP", readable=TRUE)
        # ego <- enrichGO(gene_list, OrgDb = "org.Hs.eg.db",keyType ="ENSEMBL", ont="BP", readable=TRUE)
        if(!is.null(ego)){
            ## remove redundent GO terms
            ego2 <- simplify(ego)
            # we need to check if there are enriched terms or not
            if(dim(ego2@result)[1] > 0){

                #####################################################################################################3
                # generate tables 
                write.table(ego2,file=paste0(table_prefix,"_GO",c_ont,"_enrichment.csv"),quote=TRUE,col.names=TRUE, row.names=FALSE,sep="\t")
                #####################################################################################################3
                # generate plots for GO:BP enrichment
                print("Barplot GO")
                # pdf(file=paste0(plot_prefix,"_barplot_GOBP_enrichment.pdf"),width=15,height=15)
                #     #barplot of the 20 top enriched GO therms from Biological processes onthology
                #     bplot <- barplot(ego2, showCategory=n_to_show)
                #     # barplot(ego2, showCategory=n_to_show)
                # dev.off()
                bplot <- barplot(ego2, showCategory=n_to_show)
                ggsave(filename=paste0(plot_prefix,"_barplot_GO",c_ont,"_enrichment.pdf"),plot=bplot, width = 10, height = 15)


                print("Dotplot GO")
                pdf(file=paste0(plot_prefix,"_dotplot_GO",c_ont,"_enrichment.pdf"),width=8,height=10)
                #dotpllot of the 20 top enriched GO therms from Biological processes onthology
                    print(dotplot(ego2, showCategory=n_to_show, font.size=18) + scale_y_discrete(labels=function(ego2) str_wrap(ego2, width=40)))
                dev.off()
                
                # print("GOplot GO")
                # pdf(file=paste0(plot_prefix,"_goplot_GO",c_ont,"_enrichment.pdf"),width=15,height=15)
                # # subgraph induced by most significant GO terms
                #     print(goplot(ego2))
                # dev.off()

                # print("Cnetplot GO")
                # pdf(file=paste0(plot_prefix,"_cnetplot_GO",c_ont,"_enrichment.pdf"),width=15,height=15)
                #     print(cnetplot(ego2, foldChange=gene_list))
                # # cnetplot(ego, foldChange=mary_list, circular = TRUE, colorEdge = TRUE)
                # dev.off()

                #need to add a pairwise matrix to plot the network
                # ego2 <- pairwise_termsim(ego2)
                # print("EMAplot GO")
                # pdf(file=paste0(plot_prefix,"_emapplot_GO",c_ont,"_enrichment.pdf"),width=15,height=15)
                #     print(emapplot(ego2, showCategory=n_to_show))
                # dev.off()

                # generate heatplotonly if we have less than 50 genes
                # pippo=head(gene_df[,2],40)
                # if(dim(gene_df)[2]> 1 & length(gene_df[,2])<=50){
                #     print("Heatplot GO")
                #     pdf(file=paste0(plot_prefix,"_heatplot_GO",c_ont,"_enrichment.pdf"),width=25,height=15)
                #         print(heatplot(ego2, foldChange=gene_df[,2]))
                #     dev.off()
                # }
            } else {
                print("############################")
                print("No enriched terms found....")
                print("############################")
            }


        } else {
            print("###############################################")
            print("No results available to proceed with reporting!")
            print("###############################################")
        }

    } else {
        print("################################################################")
        print("No results or too few genes available to proceed with reporting!")
        print("################################################################")
    }

}

###############################################################################################################################
# New KEGG enrichmentfunction
kegg_enrich <- function(gene_df,table_prefix,plot_prefix,n_to_show=20,gene_key="SYMBOL"){
    library(clusterProfiler)
    library(enrichplot)
    library(org.Hs.eg.db)
    library(msigdbr)
    library(ggplot2)
    library(stringr)
    library(yulab.utils)

    #Need a list of genes names and fold changes from the results tables
    # gene_df <- current_genes_list[,c("symbol","condition")]
    # table_prefix <- current_list_enrich_table_prefix
    # plot_prefix <- current_list_enrich_plot_prefix
    # n_to_show=20
    # gene_key="SYMBOL" | "ENSEMBL" | "ENTREZID"
    # gene_key="ENTREZID"

    gene_list <- gene_df[,1]
    if(length(gene_list) > 2){
        #####################################################################################################3
        #convert symbols to entrez gene ids to make it easier to retrieve the information for KEGG
        # gene_list_entrez <- mapIds(org.Hs.eg.db, keys = gene_list,column = "ENTREZID", keytype = "SYMBOL")
        # print(as.character(gene_list))
        gene_list_entrez <- mapIds(org.Hs.eg.db, keys = as.character(gene_list),column = "ENTREZID", keytype = gene_key)
        # this si performed on Homo SApiens kegg terms, using ENTREZ genes ids
        ekk <- enrichKEGG(gene = gene_list_entrez, organism = 'hsa',pvalueCutoff = 0.05)
        # print(ekk)
        if(!is.null(ekk)){
        # if(dim(ekk@result)[1] > 0){
            # we need to check if there are enriched terms or not, for some reason it doesent work like the gene onthology function
            if(dim(subset(ekk@result,p.adjust <= 0.05))[1] > 0){
                #####################################################################################################3
                # generate tables 
                ekk <- setReadable(ekk, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
                print("done")
                write.table(ekk,file=paste0(table_prefix,"_KEGG_enrichment.csv"),quote=TRUE,col.names=TRUE, row.names=FALSE,sep="\t")
                #####################################################################################################3
                # write also the unique list of genes that are involved in the over-represented pathways
                gene_list_enriched <- data.frame(gene_id=unique(unlist(strsplit(ekk$geneID,"/"))))
                write.table(gene_list_enriched,file=paste0(table_prefix,"_KEGG_enrichment_UniqGENES.txt"),quote=TRUE,col.names=TRUE, row.names=FALSE,sep="\t")
                #####################################################################################################3
                # generate plots for KEGG enrichment
                ekk <- pairwise_termsim(ekk)
                print("Barplot KEGG")
                pdf(file=paste0(plot_prefix,"_barplot_KEGG_enrichment.pdf"),width=10,height=15)
                    print(barplot(ekk, showCategory=n_to_show))
                dev.off()


                print("Dotplot KEGG")
                pdf(file=paste0(plot_prefix,"_dotplot_KEGG_enrichment.pdf"),width=8,height=10)
                #dotpllot of the 20 top enriched GO therms from Biological processes onthology
                    print(dotplot(ekk, showCategory=n_to_show, font.size=18) + scale_y_discrete(labels=function(ekk) str_wrap(ekk, width=40)))
                    # print(dotplot(ekk, showCategory=n_to_show, font.size=18))
                dev.off()

                # print("EMAplot KEGG")
                # pdf(file=paste0(plot_prefix,"_emapplot_KEGG_enrichment.pdf"),width=15,height=15)
                #     print(emapplot(ekk,showCategory = n_to_show))
                # dev.off()
                #####################################################################################################3
            } else {
                print("############################")
                print("No enriched terms found for KEGG....")
                print("############################")
            }

        } else {
            print("###############################################")
            print("No results available to proceed with reporting!")
            print("###############################################")
        }

    } else {
        print("################################################################")
        print("No results or too few genes available to proceed with reporting!")
        print("################################################################")
    }

}
###############################################################################################################################

msigdb_enrich <- function(gene_df,table_prefix,plot_prefix,n_to_show=20,gene_key="SYMBOL",c_ont="H"){
    library(clusterProfiler)
    library(enrichplot)
    library(org.Hs.eg.db)
    library(msigdbr)
    library(ggplot2)
    library(stringr)
    library(yulab.utils)

    #Need a list of genes names and fold changes from the results tables
    # gene_df <- de_results_geomx_PTvT_splitted[,c("GeneID","log2FoldChange")]
    # table_prefix <- current_list_enrich_table_prefix_split
    # plot_prefix <- current_list_enrich_plot_prefix_split
    # n_to_show=20
    # c_ont="C1"
    # gene_key="SYMBOL" | "ENSEMBL" | "ENTREZID"

    # gene_df <- de_genes_toptable_PTvT[,c("GeneID","log2FoldChange")]
    # table_prefix <- current_list_enrich_table_prefix
    # plot_prefix <- current_list_enrich_plot_prefix
    # n_to_show=20
    # c_ont="H"
    # gene_key="ENTREZID"

    # gene_df <- de_genes[,c("ensembl_gene_id","log2FoldChange")]
    gene_list <- gene_df[,1]
    # table_prefix <-current_list_enrich_table_prefix
    # plot_prefix <-current_list_enrich_plot_prefix
    # n_to_show=20
    # Select the relevant database from msigdb
    # c_ont <- "C1"
    # need to select the correct id field
    if(gene_key == "SYMBOL"){
        current_gene_key <- "gene_symbol"
    } else if(gene_key == "ENSEMBL") {
        current_gene_key <- "ensembl_gene"
    } else if(gene_key == "ENTREZID") {
        current_gene_key <- "entrez_gene"
    }

    # m_t2g <- msigdbr(species = "Homo sapiens", category = c_ont) %>% dplyr::select(gs_name, entrez_gene)
    m_t2g <- msigdbr(species = "Homo sapiens", category = c_ont) %>% dplyr::select(all_of(c("gs_name", current_gene_key)))
    # we need a gene conversion table
    # m_t2g_all <- msigdbr(species = "Homo sapiens", category = c_ont) %>% dplyr::select(all_of(c("entrez_gene","gene_symbol"))) %>% relocate(entrez_gene, .before = gene_symbol) %>% unique()
    if(length(gene_list) > 2){
        #this is performed looking at the Biological Processes (BP) onthology. We can use also ALL, or other onthologies
        # Biological Process (BP), Molecular Function (MF) and Cellular Component (CC)
        # ego <- enricher(gene_list, TERM2GENE=m_t2g, TERM2NAME=m_t2g_all)
        ego <- enricher(gene_list, TERM2GENE=m_t2g, pvalueCutoff=0.5)
        # , OrgDb = "org.Hs.eg.db",keyType =gene_key, ont=c_ont, readable=TRUE)
        # ego <- enricher(gene_list, OrgDb = "org.Hs.eg.db",keyType =gene_key, ont=c_ont, readable=TRUE)
        # ego <- enrichGO(gene_list, OrgDb = "org.Hs.eg.db",keyType ="SYMBOL", ont="BP", readable=TRUE)
        # ego <- enrichGO(gene_list, OrgDb = "org.Hs.eg.db",keyType ="ENSEMBL", ont="BP", readable=TRUE)
        if(!is.null(ego)){
            ## remove redundent GO terms
            ego2 <- ego
            # we need to check if there are enriched terms or not
            # if(dim(ego2@result)[1] > 1){
            if(dim(subset(ego2@result,ego2@result$p.adjust <= 0.05))[1] > 0){
                #####################################################################################################3
                # generate tables
                # ego2 <- setReadable(ego2, OrgDb = org.Hs.eg.db, keyType=gene_key) 
                write.table(ego2,file=paste0(table_prefix,"_MSigDB_",c_ont,"_enrichment.csv"),quote=TRUE,col.names=TRUE, row.names=FALSE,sep="\t")
                #####################################################################################################3
                # write also the unique list of genes that are involved in the over-represented pathways
                gene_list_enriched <- data.frame(gene_id=unique(unlist(strsplit(ego2$geneID,"/"))))
                # gene_list_enriched_symbols <- left_join(gene_list_enriched, m_t2g_all, by = c("gene_id" = "entrez_gene"))
                # write.table(gene_list_enriched_symbols$gene_symbol,file=paste0(table_prefix,"_MSigDB_",c_ont,"_enrichment_UniqGENES.txt"),quote=TRUE,col.names=TRUE, row.names=FALSE,sep="\t")
                write.table(gene_list_enriched,file=paste0(table_prefix,"_MSigDB_",c_ont,"_enrichment_UniqGENES.txt"),quote=TRUE,col.names=TRUE, row.names=FALSE,sep="\t")
                #####################################################################################################3
                # generate plots for GO:BP enrichment
                print("Barplot MSigDB")
                # pdf(file=paste0(plot_prefix,"_barplot_GOBP_enrichment.pdf"),width=15,height=15)
                #     #barplot of the 20 top enriched GO therms from Biological processes onthology
                #     bplot <- barplot(ego2, showCategory=n_to_show)
                #     # barplot(ego2, showCategory=n_to_show)
                # dev.off()
                bplot <- barplot(ego2, showCategory=n_to_show,font.size=18)
                ggsave(filename=paste0(plot_prefix,"_barplot_MSigDB_",c_ont,"_enrichment.pdf"),plot=bplot, width = 10, height = 15)


                print("Dotplot MSigDB")
                pdf(file=paste0(plot_prefix,"_dotplot_MSigDB_",c_ont,"_enrichment.pdf"),width=10,height=10)
                #dotpllot of the 20 top enriched GO therms from Biological processes onthology
                    print(dotplot(ego2, showCategory=n_to_show, font.size=18) + scale_y_discrete(labels=function(ego2) str_wrap(ego2, width=40)))
                dev.off()
                
                # print("GOplot MSigDB")
                # pdf(file=paste0(plot_prefix,"_goplot_MSigDB_",c_ont,"_enrichment.pdf"),width=15,height=15)
                # # subgraph induced by most significant GO terms
                #     print(goplot(ego2))
                # dev.off()

                # print("Cnetplot MSigDB")
                # pdf(file=paste0(plot_prefix,"_cnetplot_MSigDB_",c_ont,"_enrichment.pdf"),width=15,height=15)
                #     print(cnetplot(ego2, foldChange=gene_list))
                # # cnetplot(ego, foldChange=mary_list, circular = TRUE, colorEdge = TRUE)
                # dev.off()

                # #need to add a pairwise matrix to plot the network
                # ego2 <- pairwise_termsim(ego2)
                # print("EMAplot MSigDB")
                # pdf(file=paste0(plot_prefix,"_emapplot_MSigDB_",c_ont,"_enrichment.pdf"),width=15,height=15)
                #     print(emapplot(ego2, showCategory=n_to_show))
                # dev.off()

                # generate heatplotonly if we have less than 50 genes
                # pippo=head(gene_df[,2],40)
                # if(length(gene_df[,2])<=50){
                #     print("Heatplot MSigDB")
                #     pdf(file=paste0(plot_prefix,"_heatplot_MSigDB_",c_ont,"_enrichment.pdf"),width=25,height=15)
                #         print(heatplot(ego2, foldChange=gene_df[,2]))
                #     dev.off()
                # }
            } else {
                print("############################")
                print("No enriched terms found....")
                print("############################")
            }


        } else {
            print("###############################################")
            print("No results available to proceed with reporting!")
            print("###############################################")
        }


    } else {
        print("################################################################")
        print("No results or too few genes available to proceed with reporting!")
        print("################################################################")
    }

}