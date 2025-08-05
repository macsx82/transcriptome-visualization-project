# sanitize column names to be consistent across different DE analysis softwares. The default naming will be the one used in DESeq2 results: padj,log2FoldChange
sanitize_pval_lfc <- function(de_res_df){
    # start with the easy pattern and options, to take care of:
    # DESeq2: padj,log2FoldChange
    # limma: adj.P.Val,logFC

    # get the adjusted pval column
    names(de_res_df)[grep("adj",names(de_res_df))] <- "padj"
    # get the fold change column
    names(de_res_df)[grep("log",names(de_res_df))] <- "log2FoldChange"
    # get the mean expression column. In this case we want to convert it only if we have limma results
    if(any(grepl("AveExpr",names(de_res_df)))){
            names(de_res_df)[grep("AveExpr",names(de_res_df))] <- "baseMean"
    }    
    if(any(grepl("Gene.Symbol",names(de_res_df)))){
            names(de_res_df)[grep("Gene.Symbol",names(de_res_df))] <- "symbol"
    }
    return(names(de_res_df))
}