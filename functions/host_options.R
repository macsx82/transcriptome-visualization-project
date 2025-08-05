#########################################################################################################
# Define host options to be loaded in wrapper scripts
# Source useful functions and define options
library(doParallel)
library(future)

set.seed(42)
if (Sys.info()['nodename'] == 'castor' | Sys.info()['nodename'] == 'pollux' | Sys.info()['nodename'] == 'dionysos'){
    base_r_scripts <- "/home/cocca/scripts/r_scripts"
    base_rna_wrappers <- "/home/cocca/scripts/r_scripts/RNA-lookup"
    general_functions <- "/home/cocca/scripts/r_scripts/GENERAL_FUNCTIONS"
    base_chipseq_wrappers <- "/home/cocca/scripts/r_scripts/CHIP-seq_wrappers"
    base_list_folder <- "/home/cocca/analyses/RNA-seq/vinc_pj/LISTS"
    base_folder_rnaseq <- "/home/max/Work/LYON/RNA-seq/RNA_ATAC_VINC/TRANSCRIPT_TABLES"
    base_folder_DA_atac <- "/data/ATAC-SEQ/TABLE_ATAC_DA"
    base_folder_atac <- "/data/ATAC-SEQ/peaks_atac"
    chip_base_folder <- "/data/cocca/CHIP-SEQ/LEVRERO/MIRJAM"
    base_path_GEO <- "/data/resources/GEO"
    # For certain functions, each worker needs access to certain global variables. 
    # If these are larger than the default limit, you will see this error.
    # To get around this, you can set options(future.globals.maxSize = X), where X is the maximum allowed size in bytes.
    # So to set it to 1GB, you would run options(future.globals.maxSize = 1000 * 1024^2)
    options(future.globals.maxSize = 8000 * 1024^2, future.seed=TRUE)
    plan("multicore", workers = 8)
    cluster_type <- "PSOCK"

    # core selection for cluster usage
    host_cpu_reservation <- 16    
    

} else if (Sys.info()['nodename'] == 'max-Precision-3561') {
    cluster_type <- "FORK"
    base_r_scripts <- "/home/max/Work/scripts/r_scripts"
    base_rna_wrappers <- "/home/max/Work/scripts/r_scripts/RNA-lookup"
    general_functions <- "/home/max/Work/scripts/r_scripts/GENERAL_FUNCTIONS"
    base_chipseq_wrappers <- "/home/max/Work/scripts/r_scripts/CHIP-seq_wrappers"
    base_list_folder <- "/home/max/Work/LYON/RNA-seq/LISTS/VINC"
    # base_folder_rnaseq <- "/home/max/Work/LYON/RNA-seq/RNA_ATAC_VINC/TRANSCRIPT_TABLES"
    base_folder_rnaseq <- "/home/max/Work/LYON/RNA-seq/RNA_ATAC_VINC/TRANSCRIPT_TABLES_20230427"
    base_folder_DA_atac <- "/data/ATAC-SEQ/TABLE_ATAC_DA"
    base_folder_atac <- "/data/ATAC-SEQ/peaks_atac"
    chip_base_folder <- "/data/CHIPSEQ/MIRJAM"
    base_path_GEO <- "/data/resources/GEO"
    # For certain functions, each worker needs access to certain global variables. 
    # If these are larger than the default limit, you will see this error.
    # To get around this, you can set options(future.globals.maxSize = X), where X is the maximum allowed size in bytes.
    # So to set it to 1GB, you would run options(future.globals.maxSize = 1000 * 1024^2)
    options(future.globals.maxSize = 4000 * 1024^2, future.seed=TRUE)
    plan("multicore", workers = 2)
    # core selection for cluster usage
    host_cpu_reservation <- 14    

}
print(paste0("Working on host: ", Sys.info()['nodename']))
print(paste0("R scripts path defined as: ", base_r_scripts))
print(plan())

#define cluster for parallel usage

#TODO: need to optimize the core selection
# n.cores <- parallel::detectCores() - host_reservation
n.cores <- host_cpu_reservation

#create the cluster
my.cluster <- parallel::makeCluster(
  n.cores, 
  type = cluster_type
  )

#check cluster definition (optional)
print(my.cluster)
#register it to be used by %dopar%
doParallel::registerDoParallel(cl = my.cluster)

#check if it is registered (optional)
foreach::getDoParRegistered()