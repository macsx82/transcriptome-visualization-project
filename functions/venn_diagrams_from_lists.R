# Small script to plot venn diagrams providing lists of things
# in general theGENES, but not only...
library(ggVennDiagram)
library(tidyverse)
library(ggplot2)

########################################################################
# Load some useful functions:
source(paste0(Sys.getenv("R_SCRIPTS_HOME"),"/GENERAL_FUNCTIONS/host_options.R"))
source(paste0(general_functions,'/create_standard_table_plots_outfolder.R'))
#########################################################################################################
# Define input arguuments
args <- commandArgs(trailingOnly=TRUE)
# test if there is at least one argument: if not, return an error
if (length(args) <=2 ) {
    stop("At least three arguments must be provided: the output folder and two list files must be supplied (input file).", call.=FALSE)
} else if (length(args)==5) {
    # default output folder
    # args[2] = "out.txt"
    base_out <- args[1]
    list_1 <- args[2]
    label_1 <- args[3]
    list_2 <- args[4]
    label_2 <- args[5]

    # base_list_folder <- "/data/cocca/CHIP-SEQ/LEVRERO/VINC/20220621/TABLES/AM_Inserm_Coanalysis_40521_43395/CUSTOM_SUBSETS/RNA/ALL/VENN_LISTS"
    # base_out <- "/home/cocca/analyses/CHIP-seq/Vinc/20241115_1652_RNA_VENN_ALL/ABS"
    # list_1 <- paste0(base_list_folder,"/ALL_genes_ABS_females_deg_ORTHOLOG_01E4-01QKInserm_coanalysis_mergedregs_split.csv")
    # label_1 <- "FEMALES"
    # list_2 <- paste0(base_list_folder,"/ALL_genes_ABS_males_deg_ORTHOLOG_01E4-01QKInserm_coanalysis_mergedregs_split.csv")
    # label_2 <- "MALES"

    #create a named list
    all_lists <- NULL     
    all_labels <- ls(pattern="label_")
    for (i in 1:length(all_labels)){
        all_lists[get(paste0("label_",i))] <- get(paste0("list_",i))
    }
}
#########################################################################################################
#Define base path for tables output
out_folders <- create_standard_out_folders(base_out)
#########################################################################################################
# create the list of lists for the intersection
current_intersection_list <- NULL

for (c_label in names(all_lists)){
    #get the current label and the corresponding
    # c_label <- names(all_lists)[1]
    current_list_data <- read.table(all_lists[[c_label]], header=FALSE, sep="\t")
    colnames(current_list_data) <- c("obj_id")
    current_intersection_list[[c_label]] <- unique(current_list_data$obj_id)

}
# extract the intersection with Venn
current_intersection_tibble <- process_region_data(Venn(current_intersection_list))
write.table((current_intersection_tibble %>%
             dplyr::select(-c("item"))), file=paste0(out_folders$table_out,"/VENN_",paste(names(current_intersection_list),collapse="_"),".txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
# save the tables with the list of genes for all intersection
current_intersection_tibble$genes_list <- vapply(current_intersection_tibble$item, paste, collapse = ",", character(1L))
current_intersection_tibble_split <- separate_rows(current_intersection_tibble, genes_list,sep=",")
write.table(current_intersection_tibble_split[,c("id","count","name","genes_list")], file=paste0(out_folders$table_out,"/VENN_",paste(names(current_intersection_list),collapse="_"),"_GENES.txt"), sep="\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

pl <- ggVennDiagram(current_intersection_list,label_alpha=0,label='count',label_size=5,edge_size=5) + theme(legend.position = "none")
pl <- pl + scale_fill_distiller(palette = "Spectral",direction=1)
pl <- pl + scale_color_brewer(palette = "Spectral",direction=1 )
pl <- pl + scale_x_continuous(expand = expansion(mult = .3))
# pl <- pl + scale_y_continuous(expand = expansion(mult = .4))
ggsave(filename=paste0(out_folders$plot_out,"/VENN_",paste(names(current_intersection_list),collapse="_"),".pdf"),plot=pl,width = 14, height = 7)
