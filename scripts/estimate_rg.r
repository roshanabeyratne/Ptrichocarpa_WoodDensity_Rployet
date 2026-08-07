rm(list=ls())
setwd('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity')

library(tidyverse)
library(sommer)
library(BGLR)

# Estiamating genetic correlations.
load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/wood_aug.RData") # wood_aug
load(file = "/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/X.RData") # X
trait_names = colnames(wood_aug)[c(3, 6, 7, 9:12)]

# prepare marker data
X_imputed <- X$X + 1
X_imputed <- ceiling(X_imputed)
BX <- X_imputed

# prepare trait combinations
trait_combos = expand.grid(Trait1 = trait_names, Trait2 = trait_names) %>%
filter(Trait1 != Trait2) %>%
rowwise() %>%
mutate(pair = paste(sort(c(Trait1, Trait2)), collapse = "_")) %>%
distinct(pair, .keep_all = TRUE) %>%
dplyr::select(-pair) %>% as.data.frame()

# permutation parameters
niters = 100
nfolds = 5
seed_val = 1234

rg_df = NULL
for (j in 1:nrow(trait_combos)) {
    # j=1
    t1 = trait_combos$Trait1[j] %>% as.character()
    t2 = trait_combos$Trait2[j] %>% as.character()

    # for t1
    trait1_pheno <- wood_aug %>%
    # filter(k_grp == 'K3') %>%
    dplyr::select(genotype, !!sym(t1)) %>%
    rename(trait = !!sym(t1)) %>% 
    filter(!is.na(trait)) %>%
    filter(!is.na(genotype)) %>%
    filter(genotype %in% rownames(BX)) %>% 
    rename(id=genotype)
    BX_ss1 = BX[which(rownames(BX) %in% trait1_pheno$id),]

    # for t2
    trait2_pheno <- wood_aug %>%
    # filter(k_grp == 'K3') %>%
    dplyr::select(genotype, !!sym(t2)) %>%
    rename(trait = !!sym(t2)) %>% 
    filter(!is.na(trait)) %>%
    filter(!is.na(genotype)) %>%
    filter(genotype %in% rownames(BX)) %>% 
    rename(id=genotype)
    BX_ss2 = BX[which(rownames(BX) %in% trait2_pheno$id),]
        
    for (iter in 1:niters) {
        # iter = 1
        for (fold in 1:nfolds) {
            # fold = 1
            # read marker effect estimates. I checked that these are equivalent to the posterior mean obtained using fit$ETA[[1]]$b for the model.
            save_mod_name1 = paste0('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/tmp/',t1, '_iter', iter, '_fold', fold, '_')
            save_mod_name2 = paste0('/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/tmp/',t2, '_iter', iter, '_fold', fold, '_')
            bin_fn1 = paste0(save_mod_name1, 'ETA_geno_b.bin')
            bin_fn2 = paste0(save_mod_name2, 'ETA_geno_b.bin')
            if (file.exists(bin_fn1) & file.exists(bin_fn2)) {
                M1 = readBinMat(paste0(save_mod_name1, 'ETA_geno_b.bin')) # this is a matrix with markers in columns and iterations in rows
                M2 = readBinMat(paste0(save_mod_name2, 'ETA_geno_b.bin'))
            } else {
                next
            }
            
            # estimate genetic value
            g_t1 = BX_ss1 %*% t(M1)
            g_t2 = BX_ss2 %*% t(M2)
            avg_g_t1 = rowSums(g_t1)
            avg_g_t2 = rowSums(g_t2)

            # subset to the common genotypes
            olap = intersect(names(avg_g_t1), names(avg_g_t2))
            match_idx1 = match(olap, names(avg_g_t1))
            match_idx2 = match(olap, names(avg_g_t2))
            stopifnot(all(names(avg_g_t1)[match_idx1] == names(avg_g_t2)[match_idx2]))
            gr = cor(avg_g_t1[match_idx1], avg_g_t2[match_idx2])

            rg_df = rbind(rg_df, c(Trait1 = t1, Trait2 = t2, rG = gr, overlap_n = length(olap), iter = iter, fold = fold))
        }
    }
}
write.csv(rg_df, file='/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity/data/rg_df.csv', quote=FALSE, row.names=FALSE)