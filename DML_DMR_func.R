## Utility function to run DML and DMR:

run_DMP_DMR <- function(se = se, 
                        col1 = col1, 
                        col2= col2, 
                        ref_col1 = ref_col1, 
                        ref_col2 = ref_col2,
                        col1_interest = col1_interest, 
                        name= name) {
  
  dir.create("data_save_RDS")
  
  colnames(colData(se))
  
  ## do some sanity check to make sure the columns user input are real and have correct names. 
  stopifnot(col1 %in%colnames(colData(se)))
  if(!is.null(col2)) {
    stopifnot(col1 %in%colnames(colData(se)), col2 %in%colnames(colData(se)) )
  }
  
  stopifnot(ref_col1 %in% colData(se)[[col1]])
  if(!is.null(col2)) {
    stopifnot(ref_col1 %in% colData(se)[[col1]], ref_col2 %in% colData(se)[[col2]])
  }
  
  
  stopifnot(col1_interest %in% colData(se)[[col1]])
  ### below we split the function with two situations; 1. the most simple, one factor, no covariate; 2. more complicated, with covariate. 
  ## situation 1:
  if(is.null(col2)) {
    ## make sure the col1 will be a factor. 
    colData(se)[[col1]] <- as.factor(colData(se)[[col1]])
    
    colData(se)[[col1]]  <- relevel(factor(colData(se)[[col1]]),  ref_col1)
    ## make a copy of this column to a new column called col1 
    colData(se)$col1 <- colData(se)[[col1]]
    
    message(paste0("Number of CpGs in the dataset is ", nrow(se)))
    se_ok = (checkLevels(assay(se), colData(se)$col1))
    sum(se_ok)  
    
    data_check_level = se[se_ok,]
    message(paste0("After filtering, number of CpGs in the dataset is ", nrow(data_check_level)))
            
    smry = DML(data_check_level, ~ col1)
    
    ## saving results; 
    message(paste0("Saving DMLSummary object for  ", name))
    saveRDS(smry, file = paste0("./data_save_RDS/smry_", name, ".rds"))
    
    
    test_result = summaryExtractTest(smry) 
    message(paste0("Saving test_result object for  ", name))
    saveRDS(test_result, file = paste0("./data_save_RDS/test_result_", name, ".rds"))
  
    message(paste0("Also saving summerized experiment for  ", name))
    saveRDS(data_check_level, file = paste0("./data_save_RDS/data_check_level_", name, ".rds"))
  
    dmContrasts(smry)
    column_for_DMR <- paste0("col1", col1_interest) 
    
    merged = DMR(data_check_level, smry, column_for_DMR) 
    message(paste0("Saving DMR result object  for ", name))
    saveRDS(merged, file = paste0("./data_save_RDS/merged_", name, "_", col1_interest, "-", ref_col1, ".rds"))
  }
  
  if(!is.null(col2)) {
    
    ## make sure the col1 will be a factor. 
    colData(se)[[col1]] <- as.factor(colData(se)[[col1]])
    colData(se)[[col2]] <- as.factor(colData(se)[[col2]])
    
    colData(se)[[col1]]  <- relevel(factor(colData(se)[[col1]]),  ref_col1)
    colData(se)[[col2]]  <- relevel(factor(colData(se)[[col2]]),  ref_col2)
    
    ## make a copy of this column to a new column called col1 and col2, this is for downstream easy to extract the results. 
    colData(se)$col1 <- colData(se)[[col1]]
    colData(se)$col2 <- colData(se)[[col2]]
    
    # se_ok = (checkLevels(assay(se), colData(se)$col1))
    
    se_ok = (checkLevels(assay(se), colData(se)$col1) &
               checkLevels(assay(se), colData(se)$col2))
    
    sum(se_ok)  
    #sum(se_ok2)  
    data_check_level = se[se_ok,]
    smry = DML(data_check_level, ~ col1 + col2)
    
    saveRDS(smry, file = paste0("./data_save_RDS/smry_", name, "_covariate.rds"))
    test_result = summaryExtractTest(smry) 
    saveRDS(test_result, file = paste0("./data_save_RDS/test_result_", name, "_covariate.rds"))
    saveRDS(data_check_level, file = paste0("./data_save_RDS/data_check_level_", name, "_covariate.rds"))
    
    dmContrasts(smry)
    column_for_DMR <- paste0("col1", col1_interest) 
    
    merged = DMR(data_check_level, smry, column_for_DMR) #
    saveRDS(merged, file = paste0("./data_save_RDS/merged_", name,"_", col1_interest, "-", ref_col1, ".rds"))
    
  }
  
}
