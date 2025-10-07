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
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt #https://stackoverflow.com/questions/27147300/matplotlib-tcl-asyncdelete-async-handler-deleted-by-the-wrong-thread

from rna_create_anndata import input_data

#we set hardcoded paths here
# input_data = "data/single_cell_files/cellranger_output"

data = "data/single_cell_files/scanpy_files"
os.makedirs(input_data, exist_ok=True)
adata_name = "t21_multiome_postnatal"
figures = "data/figures/postnatal"
os.makedirs(figures, exist_ok=True)
sc.set_figure_params(dpi=300, format="png")
sc.settings.figdir = figures



if __name__ == "__main__":
    adata=sc.read(f"{data}/{adata_name}_cellranger_rna_all_cells.gz.h5ad")

    ## Run qc and make some qc graphs
    figures_qc = f"{figures}/qc"
    os.makedirs(figures_qc, exist_ok=True)
    sc.settings.figdir = figures_qc

    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt", "ribo", "hb"],
        expr_type="umis",
        percent_top=[20],
        log1p=True,
        inplace=True,
    )

    sc.pl.scatter(
        adata,
        x="log1p_total_umis",
        y="log1p_n_genes_by_umis",
        show=False,
        save="_genes_by_counts_pretrim_log",
    )
    sc.pl.highest_expr_genes(adata, n_top=20, show=False, save=f"_pretrim")
    sc.pl.violin(
        adata,
        ["log1p_total_umis"],
        groupby="Library",
        rotation=90,
        show=False,
        save="_umis_pretrim",
    )
    sc.pl.violin(
        adata,
        ["log1p_n_genes_by_umis"],
        groupby="Library",
        rotation=90,
        show=False,
        save="_genes_pretrim",
    )
    sc.pl.violin(
        adata,
        ["pct_umis_mt"],
        groupby="Library",
        rotation=90,
        show=False,
        save="_mt_pretrim",
    )
    # We are running scrublet here to detect any doublets on the raw count matrix
    print(adata)
    print('!!!! cut out mito genes cause it is nuclei')
    adata=adata[:,~adata.var['mt']]
    print(adata)
    print('!!!! filter cells and genes')
    sc.pp.filter_genes(adata, min_cells=10)
    sc.pp.filter_cells(adata, min_genes=500)
    print(adata)
    print('!!!! filter doublets')

    sc.pp.scrublet(adata, batch_key="Library")
    adata = adata[~adata.obs.predicted_doublet]
    print(adata)
    sc.pl.scrublet_score_distribution(adata, show=False, save="scrublet_scores")
    sc.pl.scatter(
        adata,
        x="log1p_total_umis",
        y="log1p_n_genes_by_umis",
        show=False,
        save="_genes_by_umis_posttrim_log",
    )
    sc.pl.highest_expr_genes(adata, n_top=20, show=False, save=f"_posttrim")
    sc.pl.violin(
        adata,
        ["log1p_total_umis"],
        rotation=90,
        show=False,
        groupby="Library",
        save="_umis_posttrim",
    )
    sc.pl.violin(
        adata,
        ["log1p_n_genes_by_umis"],
        rotation=90,
        show=False,
        groupby="Library",
        save="_genes_posttrim",
    )
    sc.pl.violin(
        adata,
        ["pct_umis_mt"],
        groupby="Library",
        rotation=90,
        show=False,
        save="_mt_posttrim",
    )
    print(f"Median UMIS: {adata.obs['total_umis'].median()}")
    print(f"Median Genes: {adata.obs['n_genes_by_umis'].median()}")
    # # run embedding and clustering below
    # figures_embed = f"{figures}/initial_embedding"
    figures_embed = f"{figures}/initial_embedding_harmony"

    os.makedirs(figures_embed, exist_ok=True)
    sc.settings.figdir = figures_embed
    adata.layers["soupx"] = adata.X.copy()
    sc.pp.normalize_total(adata, key_added=None, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["log1p"] = adata.X.copy()
    sc.pp.highly_variable_genes(adata, batch_key="Library")
    sc.pp.pca(adata, mask_var="highly_variable")
    sce.pp.harmony_integrate(adata, 'Library',adjusted_basis='X_pca',max_iter_harmony = 20)
    sc.pp.neighbors(adata, use_rep="X_pca")
    sc.tl.leiden(adata, key_added="leiden", resolution=1)
    sc.tl.umap(adata, min_dist=0.5)
    genes = ['COL1A1', 'CDH5', 'PTPRC', 'CDH1', 'leiden']
    genedf = sc.get.obs_df(adata, keys=genes)
    grouped = genedf.groupby("leiden")
    mean = grouped.mean()
    mean_t = mean.T
    lineage_dict = {}
    for cluster in mean_t.columns:
        gene = mean_t[cluster].idxmax()
        if gene == 'CDH5':
            lineage_dict[cluster] = 'Endothelial'
        elif gene == 'PTPRC':
            lineage_dict[cluster] = 'Immune'
        elif gene == 'CDH1':
            lineage_dict[cluster] = 'Epithelial'
        elif gene == 'COL1A1':
            lineage_dict[cluster] = 'Mesenchymal'
    mean_t.to_csv(f'{figures_embed}/lineage_scores.csv')
    adata.uns['leiden_lineage_expression'] = mean_t
    adata.obs['Lineage'] = [lineage_dict[x] for x in adata.obs['leiden']]
    for color in [
        "log1p_total_umis",
        "log1p_n_genes_by_umis",
        "Library",
        "Age total",
        "Karyotype",
        "leiden",
        "doublet_score",
        "predicted_doublet",
        "Lineage",
    ]+genes:
        sc.pl.umap(adata, color=color, show=False, save=f"_{color}.png")
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", pts=True)
    with pd.ExcelWriter(
        f"{figures_embed}/leiden_markers.xlsx", engine="xlsxwriter"
    ) as writer:
        for ct in adata.obs["leiden"].cat.categories:
            df = sc.get.rank_genes_groups_df(adata, key="rank_genes_groups", group=ct)
            df.set_index("names")
            df["pct_difference"] = df["pct_nz_group"] - df["pct_nz_reference"]
            df.to_excel(writer, sheet_name=f"{ct} v rest"[:31])
    sc.pl.rank_genes_groups_dotplot(
        adata,
        groupby="leiden",
        n_genes=int(150 / len(adata.obs["leiden"].unique())),
        show=False,
        save=f"leiden_markers.png",
    )
    sc.pl.pca_overview(adata, color="leiden", show=False, save=True)
    sc.pl.pca_variance_ratio(adata, show=False, save=True)
    sc.pl.pca_loadings(
        adata,
        components=",".join([str(x) for x in range(1, 10)]),
        show=False,
        save=True,
    )
    for lineage in adata.obs['Lineage'].cat.categories:
        lin_adata = adata[adata.obs['Lineage'] == lineage].copy()
        sc.pl.umap(lin_adata, color=['leiden',
                                     'Karyotype',
                                     'Library',
                                     'Age total'
                                     ],
                   ncols=1, save=f'{lineage}', show=False)
        print(lin_adata)
        sc.tl.dendrogram(lin_adata, groupby='leiden')
        sc.tl.rank_genes_groups(lin_adata, groupby='leiden')
        sc.pl.rank_genes_groups_dotplot(lin_adata, save=f'{lineage}', show=False)

    with pd.ExcelWriter(
        f"{figures_embed}/metadata_counts.xlsx", engine="xlsxwriter"
    ) as writer:
        obs_list = ["Library", "Karyotype", "Lineage"]
        num_obs = len(obs_list) + 1
        for ind in range(0, num_obs):
            for subset in itertools.combinations(obs_list, ind):
                if len(subset) != 0:
                    subset = list(subset)
                    if len(subset) == 1:
                        key = subset[0]
                        adata.obs[key].value_counts().to_excel(writer, sheet_name=key)
                    else:
                        key = "_".join(subset)
                        adata.obs.groupby(subset[:-1])[subset[-1]].value_counts(
                            normalize=True
                        ).to_excel(writer, sheet_name=key[:31])
    adata.write(
        f"{data}/{adata_name}_filtered_embed.gz.h5ad", compression="gzip"
    )
