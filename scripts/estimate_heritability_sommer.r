rm(list=ls())
setwd('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity')
library(tidyverse)
library(sommer)
library(AGHmatrix)

source('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/7x7_genomic_prediction/scripts_notebooks/genomic_prediction_tools/generate_repeated_cv_folds.r')

load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/wood_aug.RData")
load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/X.RData")

X_imputed <- X$X +1
X_imputed <- ceiling(X_imputed)
BX <- X_imputed

trait_names = colnames(wood_aug)[3:12]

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
    
    # Using the GRM to estimat the heritabilities
    K <- AGHmatrix::Gmatrix(SNPmatrix = BX_ss, missingValue = -9, maf = 0.05, method = "Yang")

    # Estimating heritability using individual tree model
    a_mod <- try(mmer(trait~1,
              random=~vs(id, Gu = K),
              rcov=~units,
              nIters=20,
              tolParInv=1e-06,
              verbose=T,
              data=trait_pheno_ss), silent=TRUE)
    
    if(length(a_mod) <= 1){
        tmp_ = c(trait = trait_name, h2 = NA, h2_se = NA, num_ind = nrow(K))
        
    } else {
        sum_a_mod <- summary(a_mod)
        vc <- sum_a_mod$varcomp
        Vgeno <- vc['u:id.trait-trait','VarComp']
        Vgeno_se <- vc['u:id.trait-trait','VarCompSE']
        Ve <- vc['units.trait-trait','VarComp']
        Ve_se <- vc['units.trait-trait','VarCompSE']
        h2 <- vpredict(a_mod, h2 ~ V1 / (V1+V2))
        tmp_ = c(trait = trait_name, h2 = h2$Estimate, h2_se = h2$SE, num_ind = nrow(K))
    
        herit_df <- rbind(herit_df, tmp_)
    }                   
}

herit_df <- as.data.frame(herit_df)
write.csv(herit_df, file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/h2_sommer.csv", quote = FALSE, row.names = FALSE)
# END