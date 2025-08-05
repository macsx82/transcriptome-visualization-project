#Harmonize columns names between different softwares for DE analyses
harmonize_limma2DEseq <- function(de_results){
    # get the adjusted pval column
    names(de_results)[grep("adj.P.Val",names(de_results))] <- "padj"
    # get the fold change column
    names(de_results)[grep("logFC",names(de_results))] <- "log2FoldChange"
    # get the mean expression column. In this case we want to convert it only if we have limma results
    if(any(grepl("AveExpr",names(de_results)))){
            names(de_results)[grep("AveExpr",names(de_results))] <- "baseMean"
    }    
    if(any(grepl("Symbol",ignore.case=T, names(de_results)))){
            names(de_results)[grep("Symbol",ignore.case=T,names(de_results))] <- "symbol"
    }

	return(names(de_results))
}

harmonize_DEseq2limma <- function(de_results){
	# since we already know the standard naming for the results obtained from DEseq, we can direcly change the relevant names to the limma standard
	names(de_results)[which(names(de_results) %in% c("symbol","log2FoldChange","baseMean","padj"))] <- c("HUGOSymbol","logFC","AveExpr","adj.P.Val")
	
	return(names(de_results))
}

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

# Function to convert the ishak score into the METAVIR score used in other studies
# we'll use the following conversion table
# Ishak system    METAVIR system
# 0                   F0
# 1 or 2              F1
# 3                   F2
# 4 or 5              F3
# 6                   F4
ishak2metavir <- function(ishak_score){
    case_when(
        ishak_score == "0" ~ "F0",
        ishak_score == "1" ~ "F1",
        ishak_score == "1,2" ~ "F1",
        ishak_score == "2" ~ "F1",
        ishak_score == "3" ~ "F2",
        ishak_score == "3,4" ~ "F2",
        ishak_score == "4" ~ "F3",
        ishak_score == "4,5" ~ "F3",
        ishak_score == "5" ~ "F3",
        ishak_score == "6" ~ "F4",
        .default = as.character(ishak_score)
    )
}

# Function to group fibrosis METAVIR levels based on different criteria
fibro_grouping <- function(fibro_level,group_crit=1){
    # group_crit values:
    # 1 -> split into two groups F0F1F2F3 vs F4
    # 2-> split into two groups F0F1F2 vs F3F4
    if(group_crit == 1){
        case_when(
            fibro_level == "F0" | fibro_level == "0" ~ "F0F1F2F3",
            fibro_level == "F1" | fibro_level == "1" ~ "F0F1F2F3",
            fibro_level == "F2" | fibro_level == "2" ~ "F0F1F2F3",
            fibro_level == "1~2" ~ "F0F1F2F3",
            fibro_level == "F3" | fibro_level == "3" ~ "F0F1F2F3",
            fibro_level == "F4" | fibro_level == "4" ~ "F4",
            .default = as.character(fibro_level)
        )
    } else if (group_crit==2){
        case_when(
            fibro_level == "F0" | fibro_level == "0" ~ "F0F1F2",
            fibro_level == "F1" | fibro_level == "1" ~ "F0F1F2",
            fibro_level == "F2" | fibro_level == "2" ~ "F0F1F2",
            fibro_level == "1~2" ~ "F0F1F2",
            fibro_level == "F3" | fibro_level == "3" ~ "F3F4",
            fibro_level == "F4" | fibro_level == "4" ~ "F3F4",
            .default = as.character(fibro_level)
        )
    } else if (group_crit==3){
        case_when(
            fibro_level == "F0" | fibro_level == "0" ~ "F0F1",
            fibro_level == "F1" | fibro_level == "1" ~ "F0F1",
            fibro_level == "1~2" ~ "F0F1",
            fibro_level == "F2" | fibro_level == "2" ~ "F2F3F4",
            fibro_level == "F3" | fibro_level == "3" ~ "F2F3F4",
            fibro_level == "F4" | fibro_level == "4" ~ "F2F3F4",
            .default = as.character(fibro_level)
        )
    }
}