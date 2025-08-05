#define function for dataset colors in plots
col_pop <- function(dataset){
  T <- "#009E73"
  Tumor <- "#009E73"
  NT <- "#F0E442"
  Control <- "#F0E442"
  control <- "#F0E442"
  ezh2 <- "#00529e"
  g9a <- "#64009e"
  ogt <- "#009E73"

  cur_col <- case_when(
    dataset == "control" | dataset == toupper("control")  ~ control,
    dataset == "ezh2" | dataset == toupper("ezh2")  ~ ezh2,
    dataset == "g9a" | dataset == toupper("g9a")  ~ g9a,
    dataset == "ogt" | dataset == toupper("ogt")  ~ ogt,
    )

#   for(i in 1:length(pops)){
#   if(pops[i] == "CEU"){
#     cur_col <- CEU_col
#     density <- 8
#   }
#   if(pops[i] == "TSI"){
#     cur_col <- TSI_col
#     density <- 8
#   }
#   if(pops[i] == "CEU_p"){
#     cur_col <- CEU_col
#     density <- 3
#   }
#   if(pops[i] == "TSI_p"){
#     cur_col <- TSI_col
#     density <- 3
#   }
#   if(pops[i] == "CEU_s"){
#     cur_col <- CEU_col
#     density <- 2
#   }
#   if(pops[i] == "TSI_s"){
#     cur_col <- TSI_col
#     density <- 2
#   }
#   if(pops[i] == "CEU_n"){
#     cur_col <- CEU_col
#     density <- 1
#   }
#   if(pops[i] == "TSI_n"){
#     cur_col <- TSI_col
#     density <- 1
#   }
#    if(pops[i] == "CARL" || pops[i] == "CAR" ){
#     cur_col <- CAR_col
#     density <- 8
#   }
#   if(pops[i] == "CARL_p" || pops[i] == "CAR_p"){
#     density <- 3
#     cur_col <- CAR_p_col
#   }
#   if(pops[i] == "CARL_s" || pops[i] == "CAR_s"){
#     density <- 2
#     cur_col <- CAR_s_col
#   }
#   if(pops[i] == "CARL_n" || pops[i] == "CAR_n"){
#     cur_col <- CAR_n_col
#     density <- 1
#   }
#   if(pops[i] == "FVG"){
#     cur_col <- FVG_col
#     density <- 8
#   }
#   if(pops[i] == "FVG_p"){
#     cur_col <- FVG_p_col
#     density <- 3
#   }
#   if(pops[i] == "FVG_s"){
#     cur_col <- FVG_s_col
#     density <- 2
#   }
#   if(pops[i] == "FVG_n"){
#     cur_col <- FVG_n_col
#     density <- 1
#   }
#   if(pops[i] == "Erto" || pops[i] == "FVE" || pops[i] == "FVG-E" || pops[i] == "ERT"){
#     cur_col <- Erto_col
#     density <- 8
#   }
#   if(pops[i] == "CLZ"){
#     cur_col <- Clauzetto_col
#       density <- 8
#   }
#   if(pops[i] == "SMC"){
#     cur_col <- SanMartino_col
#       density <- 8
#   }
#   if(pops[i] == "Illegio" || pops[i] == "FVI" || pops[i] == "FVG-I" || pops[i] == "ILG"){
#     cur_col <- Illegio_col
#     density <- 8
#   }
#   if(pops[i] == "Resia" || pops[i] == "FVR" || pops[i] == "FVG-R" || pops[i] == "RSI"){
#     cur_col <- Resia_col
#     density <- 8
#   }
#   if(pops[i] == "Sauris" || pops[i] == "FVS" || pops[i] == "FVG-S" || pops[i] == "SAU"){
#     cur_col <- Sauris_col
#     density <- 8
#   }
#   if(pops[i] == "Erto_n" || pops[i] == "Erto_s" || pops[i] == "Erto_p"){
#     cur_col <- Erto_col
#     density <- 1
#   }
#   if(pops[i] == "Illegio_n" || pops[i] == "Illegio_s" || pops[i] == "Illegio_p"){
#     cur_col <- Illegio_col
#     density <- 1
#   }
#   if(pops[i] == "Resia_n" || pops[i] == "Resia_s" || pops[i] == "Resia_p"){
#     cur_col <- Resia_col
#     density <- 1
#   }
#   if(pops[i] == "Sauris_n" || pops[i] == "Sauris_s" || pops[i] == "Sauris_p"){
#     cur_col <- Sauris_col
#     density <- 1
#   }
#   if(pops[i] == "Erto_s" || pops[i] == "Erto_p"){
#     cur_col <- Erto_col
#     density <- 2
#   }
#   if(pops[i] == "Illegio_s" || pops[i] == "Illegio_p"){
#     cur_col <- Illegio_col
#     density <- 2
#   }
#   if(pops[i] == "Resia_s" || pops[i] == "Resia_p"){
#     cur_col <- Resia_col
#     density <- 2
#   }
#   if(pops[i] == "Sauris_s" || pops[i] == "Sauris_p"){
#     cur_col <- Sauris_col
#     density <- 2
#   }
#   if( pops[i] == "Erto_p"){
#     cur_col <- Erto_col
#     density <- 3
#   }
# if( pops[i] == "Illegio_p"){
#     cur_col <- Illegio_col
#     density <- 3
#   }
# if( pops[i] == "Resia_p"){
#     cur_col <- Resia_col
#     density <- 3
#   }
# if( pops[i] == "Sauris_p"){
#     cur_col <- Sauris_col
#     density <- 3
#   }
#   if(pops[i] == "VBI"){
#     cur_col <- VBI_col
#     density <- 8
#   }
#   if(pops[i] == "VBI_p"){
#     cur_col <- VBI_p_col
#     density <- 3
#   }
#   if(pops[i] == "VBI_s"){
#     cur_col <- VBI_s_col
#     density <- 2
#   }
#   if(pops[i] == "VBI_n"){
#     cur_col <- VBI_n_col
#     density <- 1
#   }
#   if(pops[i] == "EUR"){
#     cur_col <- EUR
#     density <- 1
#   }
#   if(pops[i] == "AFR"){
#     cur_col <- AFR
#     density <- 1
#   }
#   if(pops[i] == "ASN"){
#     cur_col <- ASN
#     density <- 1
#   }
#   if(pops[i] == "ADM1"){
#     cur_col <- ADM1
#     density <- 1
#   }
#   if(pops[i] == "ADM2"){
#     cur_col <- ADM2
#     density <- 1
#   }
#   pop_col <- cbind(cur_col,pops[i],density)
#   all_cols <- rbind(all_cols,pop_col)
# }
# all_cols <- as.data.frame(all_cols)
# colnames(all_cols) <- c("color","pop","density")
# all_cols$color <- as.character(all_cols$color)
# all_cols$pop <- as.character(all_cols$pop)
# all_cols$density <- as.numeric(as.character(all_cols$density))

# cols <- c(all_cols$color)
# names(cols) <- all_cols$pop

return (cur_col)
}
