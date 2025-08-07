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
    dataset == "control" | dataset == toupper("control") ~ control,
    dataset == "ezh2" | dataset == toupper("ezh2") ~ ezh2,
    dataset == "g9a" | dataset == toupper("g9a") ~ g9a,
    dataset == "ogt" | dataset == toupper("ogt") ~ ogt,
    str_detect(dataset,"^[tT]$|^[tT]umor$|^TUMOR$") ~ T,
    str_detect(dataset,"^nt$|^NT$|^non-tumor$|^NON-TUMOR$") ~ NT,
    )

return (cur_col)
}
