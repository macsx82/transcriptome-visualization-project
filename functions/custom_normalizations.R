# custom normalization functions to be used in different context
# 1) custom function to implement mean normalization scaling by a factor of y so to have the -y:y range (default=2)
mean_norm <- function(x, scale_par=2) {
    ((x - mean(x)) / (max(x) - min(x)))*scale_par
}

# 2) Min-Max (linear) normalization, to have a [0,1] range
min_max_norm <- function(x) {
    ((x - min(x)) / (max(x) - min(x)))
}
