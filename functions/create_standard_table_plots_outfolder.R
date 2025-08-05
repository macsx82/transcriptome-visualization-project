# Define a function to create standard plots and tables out
create_standard_out_folders <- function(base_out){
    # Create the plot folder
    plot_out <- paste0(base_out,"/PLOTS")
    #create the folder only if it doesnt exist already
    if(!dir.exists(plot_out)){
        dir.create(plot_out, recursive=T)
    }

    #Define base path for tables output
    table_out <- paste0(base_out,"/TABLES")
    #create the folder only if it doesnt exist already
    if(!dir.exists(table_out)){
        dir.create(table_out, recursive=T)
    }

    #intialize the output list
    out_path_list <- NULL
    out_path_list[["base_out"]] <- base_out
    out_path_list[["plot_out"]] <- plot_out
    out_path_list[["table_out"]] <- table_out
    return(out_path_list)
}
