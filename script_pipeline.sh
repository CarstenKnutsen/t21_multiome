#!/bin/bash
echo 'starting'
source /home/carsten/anaconda3/etc/profile.d/conda.sh

#conda activate soupxR
#Rscript soupX.R
conda activate t21_multi
#python rna_create_anndata.py
#python postnatal_split_by_lineage.py
python rna_cell_typing_by_lineage.py
#python multi_generate_anndata.py
#python rna_deg.py
#conda activate msbio
#python pathway_analysis_msbio.py
