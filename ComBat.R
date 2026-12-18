####################################################################################################
# Running combat function in SVA package to remove the effect of a batch variable from the data.
# Required packages:
#                   SVA
# Input arguments:
#                1. Methylation/Expression matrix (samples in columns) in rds fromat
#                2. Metadata file in csv format (sample ID in the first column)
#                3. (Optional) ComBat model formula (requiered for mod argument in SVA::ComBat) 
#                            contains variable of interest and all known covariates.
#                5. Batch variable
#                6. Output files prefix
####################################################################################################

args <- commandArgs(T)

methyl_mat.file <- trimws(args[1])
metadata.file <- trimws(args[2])
model.formula <- trimws(args[3])
var.batch <- trimws(args[4])
outFilePrefix <- trimws(args[5])

message("Combat analysis to remove the effect of ",var.batch , " from ",methyl_mat.file)
message("")
message("Input arguments:")
message("      Methylation or expression data file: ",methyl_mat.file)
message("      Phenotype data or metadata file: ",metadata.file)
message("      Main model (mod) formula: ",model.formula )
message("      Batch variable: ",var.batch)
message("      Output files prefix: ",outFilePrefix)
message("")

if (!file.exists(methyl_mat.file)) stop("Input matrix file not found: ", methyl_mat.file)
if (!file.exists(metadata.file))   stop("Metadata file not found: ", metadata.file)

message("Loading the requiered packages...")
suppressPackageStartupMessages({
  library(sva)
})
################################################################################
message("Readin the input data...")

methyl_mat <- readRDS(methyl_mat.file)
if (!is.numeric(methyl_mat)) {
  stop("Input matrix must contain numeric values.")
}
if (min(methyl_mat) >= 0 && max(methyl_mat) <= 1) {
  warning("All values are in [0, 1]. If this is DNA methylation data, convert Beta values to M-values before running SVA.")
}

metaData <- read.csv(metadata.file , stringsAsFactors = F , row.names = 1 , check.names = F)

if(!identical(rownames(metaData) , colnames(methyl_mat))){
  stop("Sample IDs in metadata (first column) must match matrix column names in the exact same order!")
}

if(!(var.batch %in% colnames(metaData))){
  stop("Batch variable not found in metadata!")
}
if (anyNA(metaData[[var.batch]])) {
  stop("Batch variable contains NA values: ", var.batch)
}

model.mat <- NULL
if(model.formula != ""){
  
  model.formula <- as.formula(model.formula)
  vars_in_model <- all.vars(model.formula)
  
  if(!all(vars_in_model %in% colnames(metaData))){
    
    stop("The following variable in ComBat model are not presented in metadata:\n",
         paste(setdiff(vars_in_model , colnames(metaData)) , collapse = ", "))
    
  }else{
    
    if (anyNA(metaData[, vars_in_model, drop = FALSE])) {
      stop("One or more variables in ComBat model contain NA values.")
    }
    
    model.mat <- model.matrix( model.formula, data = metaData)
    
  }
}else{
  warning("No model formula is provided. mod argument will be set to NULL.")
}

batch <- droplevels(as.factor(metaData[,var.batch]))

message("Running ComBat...")
# Note: ComBat will error if `batch` is completely confounded with `group`.
# par.prior = TRUE uses parametric empirical Bayes (fast, standard for arrays).
# Switch prior.plots = TRUE interactively to check the empirical Bayes fit.
methyl_mat_clean <- sva::ComBat(dat = methyl_mat , batch = batch , mod = model.mat,
                                par.prior = T, prior.plots = F, mean.only = F)

message("Saving results in ",paste0(outFilePrefix , ".ComBat.rds"))
saveRDS(methyl_mat_clean , file = paste0(outFilePrefix , ".ComBat.rds"))


