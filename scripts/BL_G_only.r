rm(list=ls())
setwd('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity')

library(BGLR)
library(tidyverse)

# read-in the input files
load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/wood_aug.RData")
load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/X.RData")

# Heritability using BGLR
BX <- X$X + 1
trait_names = colnames(wood_aug)[3:12]


mrkrs_predn = list()

for (trait_name in trait_names) {
    set.seed(12345)
    
    # trait_name = trait_names[2]
    trait_pheno <- wood_aug %>%
    filter(k_grp == 'K3') %>%
    dplyr::select(genotype, !!sym(trait_name)) %>%
    rename(trait = !!sym(trait_name)) %>% 
    filter(!is.na(trait)) %>%
    filter(!is.na(genotype)) %>%
    filter(genotype %in% rownames(BX)) %>% 
    rename(id=genotype)

    BX_ss = BX[which(rownames(BX) %in% trait_pheno$id),]
    match_idx = match(trait_pheno$id, rownames(BX_ss))
    trait_pheno_ss = trait_pheno[match_idx,]
    stopifnot(all(trait_pheno_ss$id == rownames(BX_ss)))


    save_mod_name <- paste0('./Y_G_only_')
    eta <- list(geno = list(X = BX_ss, model='BRR', saveEffects=T))
    
    num_iter=1000
    num_burnin=100
    num_thin=10
    
    
    pcc <- numeric()
    coeff_list = NULL

    Y = trait_pheno_ss

    for (iter in 1:10) {
        # iter = 1
        test_idx <- sample(1:nrow(Y), floor(nrow(Y) * 0.2), replace=FALSE)
        y = as.matrix(Y$trait)
        y_NA <- y
        y_NA[test_idx] <- NA

        fit <- BGLR::BGLR(y_NA,
                      response_type = 'gaussian',
                      a = NULL,
                      b = NULL,
                      ETA = eta,
                      nIter = num_iter,
                      burnIn = num_burnin,
                      thin = num_thin,
                      saveAt = save_mod_name,
                      S0 = NULL,
                      df0 = 5,
                      R2 = 0.5,
                      weights = NULL,
                      verbose = FALSE,
                      rmExistingFiles = TRUE,
                      groups = NULL)
    
        pcc_ <- cor(y[test_idx], fit$yHat[test_idx], method = 'pearson')
        pcc <- c(pcc, pcc_)
    
        # Extract Posterior Means of Coefficients (Beta)
        bl_coeffs <- fit$ETA[[1]]$b  
        coeff_list[[iter]] <- bl_coeffs 
    }
    mrkrs_predn[[trait_name]][['coeffs']] <- do.call(cbind, coeff_list)
    mrkrs_predn[[trait_name]][['pcc']] <- pcc 
}

save(mrkrs_predn, file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/mrkrs_predn.RData")
