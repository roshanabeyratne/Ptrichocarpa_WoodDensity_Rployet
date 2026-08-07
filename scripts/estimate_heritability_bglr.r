rm(list=ls())
setwd('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity')
library(tidyverse)
library(BGLR)

source('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/7x7_genomic_prediction/scripts_notebooks/genomic_prediction_tools/generate_repeated_cv_folds.r')

load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/wood_aug.RData")
load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/X.RData")

X_imputed <- X$X +1
X_imputed <- ceiling(X_imputed)
BX <- X_imputed

# trait_names = colnames(wood_aug)[3:12]
trait_names = c('Clatskanie_2012_Density', 'CL2012_DBH_rep1', 'CL2011_Height_rep1', 'CL2012_Core_Lignin', 'CL2012_Core_S_G')

herit_df <- NULL
for (trait_name in trait_names) {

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
    
    for (iter in 1:100) {
        # iter = 2
    
        h2_all_folds <- NULL
        for (fold in 1:5) {
            # fold = 1
            save_mod_name = paste0('./tmp/',trait_name, '_iter', iter, '_fold', fold, '_')
            
            B = readBinMat(paste0(save_mod_name, 'ETA_geno_b.bin'))
            h2_new = rep(NA,nrow(B))
            varU_new = h2_new
            varE_new = h2_new
            
            for (i in 1:length(h2_new)) {
                u=BX_ss%*%B[i,]
                varU_new[i]=var(u)
                varE_new[i]=var(y-u)
                h2_new[i]=varU_new[i]/(varU_new[i]+varE_new[i])
            }
            
            h2_all_folds <- c(h2_all_folds, h2_new)
        }
    
        mean_h2_ = mean(h2_all_folds)
        se_h2_ = sqrt(var(h2_all_folds))
        herit_df <- rbind(herit_df, c(trait = trait_name, iter = iter, h2 = mean_h2_, h2_se = se_h2_))
    }
}

herit_df <- as.data.frame(herit_df)
write.csv(herit_df, file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/h2_bglr.csv", quote = FALSE, row.names = FALSE)
# END