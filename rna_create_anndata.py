"""Goal:Initial analysis of t21 multiome, creating h5ad, filtering, and embedding
Date:250909
Author: Carsten Knutsen
conda_env:t21_multiome
"""

import pandas as pd
import os
import scanpy as sc
import seaborn as sns
import matplotlib.pylab as plt
import numpy as np
from scipy.stats import median_abs_deviation
import scanpy.external as sce
import itertools
import anndata
from collections import defaultdict
import muon as mu
#we set hardcoded paths here
# input_data = "data/single_cell_files/cellranger_output"
input_data = "data/single_cell_files/soupx"

output_data = "data/single_cell_files/scanpy_files"
os.makedirs(output_data, exist_ok=True)
adata_name = "t21_multiome"
figures = "data/figures"
os.makedirs(figures, exist_ok=True)
sc.set_figure_params(dpi=300, format="png")
sc.settings.figdir = figures
#usefula gene lists below


def read_adata(folder):
    adata = sc.read_mtx(f'{folder}/matrix.mtx').T
    features = pd.read_csv(f'{folder}/genes.tsv',
                          sep = '\t',
                          header = None)
    bc = pd.read_csv(f'{folder}/barcodes.tsv',
                          sep = '\t',
                    header = None)
    features.rename(columns={0:'gene_id',
                            1: 'gene_symbol',
                            2: 'category'},
                   inplace = True)

    adata.var = features
    adata.obs_names = bc[0]
    adata.var_names = adata.var['gene_id'].values
    return adata
if __name__ == "__main__":
    metadata = pd.read_csv(f'data/single_cell_files/metadata.csv', index_col=0)
    runs = os.listdir(input_data)
    adatas_rna = []
    # adatas_atac =[]
    ambient_dict = {}
    for run in runs:
        folder = f"{input_data}/{run}"
        ambient_df = pd.read_csv(f'{figures}/soupx/{run}_ambient_genes.txt', sep='\t', header=0, index_col=0)
        ambient_dict[run] = ambient_df
        adata = mu.read_10x_h5(f"data/single_cell_files/cellranger_output/{run}/outs/filtered_feature_bc_matrix.h5")
        adata.obs_names = run + "_" + adata.obs_names
        adata.obs["Library"] = run
        match = [val for val in metadata["RNA ID"].unique() if val in run]
        meta_sub = metadata.loc[metadata["RNA ID"].isin(match)]
        for col in meta_sub.columns:
            adata.obs[col] = meta_sub[col].values[0]
        adata_rna = adata['rna']
        adata_rna.obs = adata.obs
        adata_rna.var_names_make_unique()
        adata_soupx = read_adata(f'data/single_cell_files/soupx/{run}')
        adata_rna.layers['raw'] = adata_rna.X.copy()
        adata_rna.X = adata_soupx.X.copy()
        adatas_rna.append(adata_rna.copy())
        print(adata['rna'].var.columns)
        # adata_atac = adata['atac']
        # adata_atac.obs=adata.obs
        # adatas_atac.append(adata_atac.copy())
    adata_rna = anndata.concat(adatas_rna)
    adata_rna.var = adata['rna'].var
    adata_rna.var['seqname'] = adata_rna.var['interval'].str.split(':').str[0]
    print(adata_rna.var['seqname'].unique())
    adata_rna.obs['Age total'] = adata_rna.obs['Age Group'] + ' ' + adata_rna.obs['Age'].astype(str) + ' ' + \
                                 adata_rna.obs['Unit']
    age_ordered = [
        'prenatal 13.0 weeks',
        'prenatal 13.2 weeks',
        'prenatal 13.5 weeks',
        'prenatal 14.1 weeks',
        'prenatal 15.4 weeks',
        'prenatal 16.2 weeks',
        'prenatal 16.3 weeks',
        'prenatal 16.4 weeks',
        'prenatal 17.0 weeks',
        'prenatal 17.5 weeks',
        'prenatal 17.6 weeks',
        'prenatal 18.0 weeks',
        'prenatal 18.1 weeks',
        'prenatal 18.3 weeks',
        'prenatal 19.0 weeks',
        'prenatal 19.4 weeks',
        'prenatal 20.0 weeks',
        'postnatal 2.0 months',
        'postnatal 3.0 months',
        'postnatal 2.0 years',
        'postnatal 3.0 years',
        'postnatal 6.0 years',
        'postnatal 24.0 years',
        'postnatal 25.0 years'
    ]
    adata_rna.obs['Age total'] = pd.Categorical(adata_rna.obs['Age total'], categories=age_ordered)
    adata_rna.var['ambient_rna_est_contamination'] = pd.concat( {key: df['est'] for key, df in ambient_dict.items()}).groupby(level=1).mean()
    adata_rna.var['ambient_rna_total_counts'] = pd.concat({key: df['counts'] for key, df in ambient_dict.items()}).groupby(level=1).sum()
    adata_rna.var_names_make_unique()
    print(adata_rna.var.loc[adata_rna.var.index.str.startswith('MT')]['seqname'])
    adata_rna.var["mt"] = adata_rna.var_names.str.startswith(("MT-"))
    adata_rna.var["ribo"] = adata_rna.var_names.str.startswith(("RPS", "RPL"))
    adata_rna.var["hb"] = adata_rna.var_names.str.contains(("^HB[^(P)]"))

    ## write out unfiltered object here
    adata_rna.write(
        f"{output_data}/{adata_name}_cellranger_rna_all_cells.gz.h5ad", compression="gzip"
    )
    adata_rna_postnatal = adata_rna[adata_rna.obs['Age Group']=='postnatal'].copy()
    for col in adata_rna_postnatal.obs.select_dtypes(include="category").columns:
        adata_rna_postnatal.obs[col] = adata_rna_postnatal.obs[col].cat.remove_unused_categories()
    adata_rna_postnatal.write(
        f"{output_data}/{adata_name}_postnatal_cellranger_rna_all_cells.gz.h5ad", compression="gzip"
    )
