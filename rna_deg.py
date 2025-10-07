"""Goal:Get pseudobulk DEGs for postnatal
Date:250921
Author: Carsten Knutsen
conda_env:t21_multiome
"""

import scanpy as sc
import decoupler as dc
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg') # https://stackoverflow.com/questions/27147300/matplotlib-tcl-asyncdelete-async-handler-deleted-by-the-wrong-thread
import os
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import seaborn as sns
import matplotlib.pyplot as plt

#we set hardcoded paths here
data = "data/single_cell_files/scanpy_files"
adata_name = "t21_multiome_postnatal"
figures = "data/figures/postnatal/degs"
os.makedirs(figures, exist_ok=True)
sc.set_figure_params(dpi=300, format="png")
sc.settings.figdir = figures
sc.settings.autoshow = False
if __name__ == "__main__":
    adata = sc.read(
        f"{data}/{adata_name}_celltyped.gz.h5ad",
    )
    print(adata)
    adata.X = adata.layers['soupx'].copy()
    pdata = dc.pp.pseudobulk(
        adata,
        sample_col="Sample Name",
        groups_col="Cell Subtype",
        layer='soupx',
        mode="sum",
    )
    dc.pl.filter_samples(
        pdata,
        groupby=["Sample Name", "Cell Subtype"],
        figsize=(11, 3),
        dpi=300,
        save=f"{figures}/pseudobulk_filter_samples.png",
    )
    plt.close()
    pp_adata = pdata.copy()
    sc.pp.normalize_total(pp_adata, target_sum=1e6)
    sc.pp.log1p(pp_adata)
    sc.pp.scale(pp_adata, max_value=10)
    sc.tl.pca(pp_adata, n_comps=10)
    sc.pp.neighbors(pp_adata)
    sc.tl.umap(pp_adata, min_dist=0.1)
    sc.pl.umap(
        pp_adata,
        color=["Karyotype", "Age total"],
        ncols=2,
        size=300,
        show=False,
        save="_pseudobulk_meta.png",
    )
    comparison='Karyotype'
    for ct in pp_adata.obs['Cell Subtype'].cat.categories:
       ct_adata = pp_adata[pp_adata.obs['Cell Subtype']==ct].copy()
       try:
           sc.tl.pca(ct_adata, n_comps=2)
           sc.pl.pca(ct_adata, color=['Karyotype', 'Sample Name'], components='all',size=1000, wspace=0.5,ncols=1, save=f'_pseudobulk_{ct}.png')
       except:
           print(ct)
           print('Insufficient n_comps')
    ct_dict={}
    for ct in pp_adata.obs['Cell Subtype'].cat.categories:
            ct_adata = pdata[pdata.obs["Cell Subtype"] == ct].copy() # use pdata as it's the unnormalized counts
            dc.pp.filter_by_expr(
                ct_adata, group=comparison, min_count=10, min_total_count=15
            )
            dc.pp.filter_samples(ct_adata,min_cells=10)
            if len(ct_adata.obs_names) < 4:
                print(ct)
                print('Not enough samples')
                continue
            if len(ct_adata.obs[comparison].unique())==1:
                print(ct)
                print(ct_adata.obs[comparison].unique())
                print('Only found in one group')
                continue
            dds = DeseqDataSet(
                adata=ct_adata,
                design=comparison,
                # ref_level=[
                #     comparison,
                #     'D21',
                # ],
                refit_cooks=True,
                n_cpus=8,
            )
            dds.deseq2()
            contrast = [comparison,'T21','D21']
            stat_res = DeseqStats(dds, contrast=contrast, n_cpus=8)
            stat_res.summary()
            # coeff='Karyotype[T.T21]'
            # stat_res.lfc_shrink(coeff=coeff) # Too many genes with low counts here.  Not shrinking this as low # of cells make all LFCs 0
            results_df = stat_res.results_df
            ct_dict[ct] = results_df.sort_values("pvalue")
    with pd.ExcelWriter(
            f"{figures}/karyotype_pseudobulk_comparisons.xlsx", engine="xlsxwriter"
    ) as writer:
        for key in ct_dict.keys():
            ct_df = ct_dict[key]
            ct_df['chromosome'] = adata.var.seqname
            ct_df.to_excel(writer, sheet_name=f"{key}"[:31])

