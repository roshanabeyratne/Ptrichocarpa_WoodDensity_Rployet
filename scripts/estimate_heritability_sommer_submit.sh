#!/bin/bash
#SBATCH --account=SYB114
#SBATCH --job-name=h2_est
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=0
#SBATCH -t 2:00:00 
#SBATCH -o ./jobber/%x-%j-%a.o
#SBATCH -e ./jobber/%x-%j-%a.e

date

vmstat -s

# activate the conda env
source /ccs/home/abeyratnecr/loadmyconda.sh
source activate /lustre/orion/syb111/proj-shared/Personal/abeyratnecr/libraries/andes/anaconda3/envs/ORNL_ENV_2

wd_path='/lustre/orion/syb111/proj-shared/Personal/abeyratnecr/poplar/sub_proj/wooddensity'
Rscript ${wd_path}/estimate_heritability_sommer.r

date