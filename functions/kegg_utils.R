#function to get genes from a kegg pathway
get_kegg_genes <- function(kegg_id_list){
    library(KEGGREST)
    library(org.Hs.eg.db)
    library(tidyverse) 
    # kegg_id_list <- kegg_pathways_table$entry
    # get the kegg pathways we need
    hsa_path_eg  <- keggLink("pathway", "hsa") %>%  
                    tibble(pathway=., kegg_id = sub("path:", "", .), eg = sub("hsa:", "", names(.))) %>%
                    filter(kegg_id %in% kegg_id_list)
    #extract gene symbols for the selected kegg patways
    hsa_kegg_anno <- hsa_path_eg %>%
        mutate(
            symbol = mapIds(org.Hs.eg.db, eg, "SYMBOL", "ENTREZID"),
            ensembl = mapIds(org.Hs.eg.db, eg, "ENSEMBL", "ENTREZID")
        )

    hsa_kegg_genes <- unique(hsa_kegg_anno$symbol)
    return(hsa_kegg_genes)
}