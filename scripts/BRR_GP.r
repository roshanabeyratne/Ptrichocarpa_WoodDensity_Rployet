rm(list=ls())
setwd('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity')

library(tidyverse)
library(sommer)
library(BGLR)

args <- commandArgs(trailingOnly=TRUE)
i <- as.numeric(args[1])

source('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/7x7_genomic_prediction/scripts_notebooks/genomic_prediction_tools/generate_repeated_cv_folds.r')
load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/wood_aug.RData") # wood_aug
load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/X.RData") # X

X_imputed <- X$X + 1
X_imputed <- ceiling(X_imputed)
BX <- X_imputed
trait_names = colnames(wood_aug)[3:12]
trait_name = trait_names[i]
    
trait_pheno <- wood_aug %>%
# filter(k_grp == 'K3') %>%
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
y = trait_pheno_ss$trait

niters = 100
nfolds = 5
seed_val = 1234
fold_list = generate_repeated_cv_folds(idx_vec=1:length(y), num_reps=niters, tst_frac=0, num_folds=nfolds, n_min=5, seed_val=seed_val)

pcc_df = NULL
for (iter in 1:niters) {
    
    if (iter == 1) {
        y2  = y
    } else {
        y2 = sample(y, replace=FALSE)
    }
    
    for (fold in 1:nfolds) {

        eta <- list(geno = list(X=BX_ss, model='BRR', saveEffects=T))
        num_iter=1000
        num_burnin=100
        num_thin=10
        save_mod_name = paste0('./tmp/',trait_name, '_iter', iter, '_fold', fold, '_')
        test_idx = fold_list[[iter]][[fold]]$validation
        y_NA = y2
        y_NA[test_idx] = NA
        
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

        pcc_ = cor(y2[test_idx], fit$yHat[test_idx], method = 'pearson')
        pcc_df = rbind(pcc_df, c(iter = iter, fold = fold, pcc = pcc_))
    }
}

write.csv(pcc_df, file=paste0('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/', trait_name, '.csv'), quote=FALSE, row.names=FALSE)