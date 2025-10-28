"""Goal:Cell typing by lineage
Date:250921
Author: Carsten Knutsen
conda_env:t21_multi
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
import string
from gtfparse import read_gtf
import anndata
from collections import defaultdict
from functions import plot_obs_abundance
#we set hardcoded paths here
data = "data/single_cell_files/scanpy_files"
adata_name = "t21_multiome_postnatal"
figures = "data/figures/postnatal/cell_typing"
os.makedirs(figures, exist_ok=True)
sc.set_figure_params(dpi=300, format="png")
sc.settings.figdir = figures

gene_dict = {
        "mesenchymal": [
            "Col3a1",
            "G0s2",
            "Limch1",
            "Col13a1",
            "Col14a1",
            "Serpinf1",
            "Pdgfra",
            "Scara5",
            "Acta2",
            "Hhip",
            "Fgf18",
            "Wif1",
            "Tgfbi",
            "Tagln",
            "Mustn1",
            "Aard",
            "Pdgfrb",
            "Notch3",
            "Dcn",
            "Cox4i2",
            "Higd1b",
            "Wt1",
            "Lrrn4",
            "Upk3b",
            "Mki67",
            'Lgals3',
            # 'Tubb3',
            # 'Aqp3',
'Ttn','Ryr2','Myh6','Tbx20','Ldb3','Eya4','Rbm20','Neb','Itm2a',
            'Col1a1',
            "Epcam",
            "Ptprc",
            "Pecam1",
            'Zbtb16',
        ],
        "endothelial": [
"Zbtb16",
            "Gja5",
            "Dkk2",
            "Bmx",
            "Fn1",
            "Ctsh",
            "Kcne3",
            "Cdh13",
            "Car8",
            "Mmp16",
            "Slc6a2",
            "Thy1",
            "Mmrn1",
            "Ccl21a",
            "Reln",
            "Neil3",
            "Mki67",
            "Aurkb",
            "Depp1",
            "Ankrd37",
            "Peg3",
            "Mest",
            "Hpgd",
            "Cd36",
            "Car4",
            'Apln',
            'Aplnr',
            "Sirpa",
            "Fibin",
            'Tbx2',
            'Kit',
            "Col15a1",
            "Col1a1",
            "Epcam",
            "Ptprc",
            "Pecam1",
            'Zbtb16',
        ],
        "immune": [
"Zbtb16",
            "Cd68",
            # "Gal",
            "Itgax",
            "Car4",
            "C1qa",
            "Plac8",
            "Batf3",
            "Itgae",
            # "Cd209a",
            "Mreg",
            # "Mcpt4",
            # "Mcpt8",
            "Retnlg",
            "Ms4a1",
            "Gzma",
            "Cd3e",
            "Areg",
            "Mki67",
            "Col1a1",
            "Epcam",
            "Ptprc",
            "Pecam1",
            "Fcg3ra",
            "Cd14"
        ],
        "epithelial": [
"Zbtb16",
            'Muc1',
            "Scg5",
            "Ascl1",
            "Lyz1",
            "Lyz2",
            "Sftpc",
            "Slc34a2",
            "S100g",
            "Sftpa1",
            "Akap5",
            "Hopx",
            "Col4a4",
            "Vegfa",
            "Lyz1",
            "Tmem212",
            "Dynlrb2",
            "Cdkn1c",
            "Tppp3",
            "Scgb3a2",
            "Cyp2f2",
            "Scgb1a1",
            "Reg3g",
            "Scgb3a1",
            "Mki67",
            "Col1a1",
            "Epcam",
            "Ptprc",
            "Pecam1",
            'Dnah12',
            'Spag17',
            'Muc5b',
            'Krt8',
            'Krt17'

        ],
    }
# leiden_ct_dict = {
#     "Mesenchymal": {
#         "0": "Alveolar fibroblast",
#         "1": "Alveolar fibroblast",
#         "2": "Alveolar fibroblast",
#         "3": "Alveolar fibroblast",
#         "4": "Adventitial fibroblast",
#         "5": "Alveolar fibroblast",
#         "6": "Ductal myofibroblast",
#         "7": "Pericyte",
#         "8": "Alveolar myofibroblast",
#         "9": "Vascular smooth muscle",
#         "10": "Mesothelial",
#         "11": "Airway smooth muscle",
#         "12": "doublet-endos",
#         "13": "Vascular smooth muscle",
#         "14": "Alveolar fibroblast",
#         # "15": "doublet-Airway smooth muscle",
#         # "16": "Proliferating myofibroblast",
#         # "17": "Proliferating fibroblast",
#         # "18": "Pericyte",
#         # "19": "Cardiomyocyte",
#         # "20": "Vascular smooth muscle",
#     },
#     "Endothelial": {
#         "0": "Cap2",
#         "1": "Cap1",
#         "2": "Cap1",
#         "3": "Venous EC",
#         "4": "Arterial EC",
#         "5": "Cap2",
#         "6": "Cap1",
#         "7": "Lymphatic EC", # contains high sftb and limch
#         "8": "Arterial EC",
#         "9": "Cap1",
#         "10": "Systemic Venous EC",
#         "11": "Venous EC",
#         "12": "doublet-epi",
#         "13": "doublet-cap1-mese",
#         "14": "doublet-vec-mese",
#     },
#     "Immune": {
#         "0": "Alveolar macrophage",
#         "1": "CD4 T cell",
#         "2": "Alveolar macrophage",
#         "3": "CD8 T cell",
#         "4": "Interstitial macrophage",
#         "5": "Intermediate monocyte",
#         "6": "Alveolar macrophage",
#         "7": "Alveolar macrophage",
#         "8": "NK cell",
#         "9": "Classical monocyte",
#         "10": "doublet-epis",
#         "11": "doublet-endos",
#         "12": "B cell",
#         "13": "Mast cell",
#         "14": "Plasma",
#         "15": "cDC1",
#
#     },
#     "Epithelial": {
#         "0": "AT1",
#         "1": "AT2",
#         "2": "AT2",
#         "3": "AT2",
#         "4": "AT1",
#         "5": "Ciliated",
#         "6": "AT1",
#         "7": "Club",
#         "8": "AT2",
#         "9": "AT2",
#         "10": "doublet-AT2",
#         "11": "Serous",
#         "12": "Proliferating AT2",
#         "13": "Goblet",
#         "14": "AT1_AT2",
#         "15": "Basal",
#         "16": "Deuterosomal",
#         "17": "Neuroendocrine",
#         "18": "AT2",
#
#     },
#
# }

leiden_ct_dict = {
    "Mesenchymal": {
        "0": "Alveolar fibroblast",
        "1": "Alveolar fibroblast",
        "2": "Alveolar fibroblast",
        "3": "Alveolar fibroblast",
        "4": "Alveolar fibroblast",
        "5": "Adventitial fibroblast",
        "6": "Ductal myofibroblast",
        "7": "Pericyte",
        "8": "Alveolar fibroblast",
        "9": "Alveolar myofibroblast",
        "10": "Vascular smooth muscle",
        "11": "Airway smooth muscle",
        "12": "Mesothelial",
        "13": "Alveolar fibroblast",
        "14": "Vascular smooth muscle",

    },
    "Endothelial": {
        "0": "Cap2",
        "1": "Cap1",
        "2": "Cap1",
        "3": "Cap1",
        "4": "Cap2",
        "5": "Venous EC",
        "6": "Arterial EC",
        "7": "Cap1",
        "8": "Lymphatic EC",
        "9": "Systemic Venous EC",
        "10": "Venous EC",
        "11": "doublet-epi",# contains high sftb and limch
        "12": "doublet-mese",

    },
    "Immune": {
        "0": "CD4 T cell",
        "1": "Alveolar macrophage",
        "2": "Alveolar macrophage",
        "3": "CD8 T cell",
        "4": "Alveolar macrophage",
        "5": "Interstitial macrophage",
        "6":"Classical monocyte",
        "7":"NK cell",
        "8": "Intermediate monocyte",
        "9": "doublet-epis",
        "10":"Alveolar macrophage",
        "11": "B cell",
        "12": "Plasma",
        "13": "doublet-epis",
        "14": "Mast cell",
        "15": "doublet-endos",

    },
    "Epithelial": {
        "0": "AT2",
        "1": "AT1",
        "2": "AT2",
        "3": "AT1",
        "4": "AT2",
        "5": "AT2",
        "6": "Ciliated",
        "7": "AT1",
        "8": "Club",
        "9": "AT1_AT2",
        "10": "Ciliated",
        "11": "Proliferating AT2",
        "12": "Goblet",
        "13": "doublet-AT2",
        "14": "Serous",
        "15": "Basal",
        "16": "AT2",
        "17": "low-quality-AT2",
        "18": "Deuterosomal",
        "19": "Neuroendocrine",


    },

}

df = pd.read_csv('data/cellcards_lungmap_markers.csv')
lungmap_cell_card_markers = {}
# for level1_key, group_df in df.groupby('Cell lineage'):
#     lungmap_cell_card_markers[level1_key] = {}
#     for level2_key, inner_group_df in group_df.groupby('Cell type'):
#         # You can choose how to handle the 'Value' column here.
#         # For example, store a list of values, or a single value if unique.
#         val = list(inner_group_df['Marker Genes#'].str.split(','))[0]
#         if type(val) == float:
#             continue
#         val = [x.strip() for x in val]
#         lungmap_cell_card_markers[level1_key][level2_key] = list(filter(None, val))
df = pd.read_csv('data/cellcards_lungmap_markers_2.csv')
lungmap_cell_card_markers = {}
for level1_key, group_df in df.groupby('Lineage'):
    lungmap_cell_card_markers[level1_key] = {}
    for level2_key, inner_group_df in group_df.groupby('Cell type abbreviation'):
        val = list(inner_group_df['Marker'])
        lungmap_cell_card_markers[level1_key][level2_key] = val
if __name__ == "__main__":
    adata = sc.read(
        f"{data}/{adata_name}_filtered_embed.gz.h5ad",
    )
    print(adata)
    adata.obs["Cell Subtype"] = pd.Series(index=adata.obs.index, data=None, dtype="str")
    for lineage in adata.obs['Lineage'].cat.categories:
        figures_lin = (f""
                       f"{figures}/{lineage}")
        os.makedirs(figures_lin, exist_ok=True)
        sc.settings.figdir = figures_lin
        print(lineage)
        lin_adata = adata[adata.obs['Lineage'] == lineage]
        sc.pp.highly_variable_genes(lin_adata, batch_key="Library")
        sc.pp.pca(lin_adata, mask_var="highly_variable")
        sce.pp.harmony_integrate(lin_adata, 'Library',adjusted_basis='X_pca',max_iter_harmony = 20)
        sc.pp.neighbors(lin_adata, use_rep="X_pca")
        sc.tl.leiden(lin_adata, key_added=f"leiden_{lineage}", resolution=1.5)
        sc.tl.umap(lin_adata,min_dist=0.5)
        sc.tl.rank_genes_groups(lin_adata, groupby=f"leiden_{lineage}",method='wilcoxon',pts=True)
        sc.tl.dendrogram(lin_adata,f"leiden_{lineage}")
        sc.pl.rank_genes_groups_dotplot(
            lin_adata,
            groupby=f"leiden_{lineage}",
            show=False,
            save=f"leiden_markers.png",
        )
        with pd.ExcelWriter(
                f"{figures_lin}/{lineage}_leiden_markers.xlsx", engine="xlsxwriter"
        ) as writer:
            for ct in lin_adata.obs[f"leiden_{lineage}"].cat.categories:
                df = sc.get.rank_genes_groups_df(lin_adata, key="rank_genes_groups", group=ct)
                df.set_index("names")
                df["pct_difference"] = df["pct_nz_group"] - df["pct_nz_reference"]
                df.to_excel(writer, sheet_name=f"{ct} v rest"[:31])
        sc.pl.umap(lin_adata, color = ['leiden',f"leiden_{lineage}",'Library',
                                       ],wspace=0.5,show=False,save=f'_{lineage}__pretrim_leiden')
        genes =[x.upper() for x in gene_dict[lineage.lower()] if x.upper() in adata.var_names ]
        sc.pl.dotplot(lin_adata,genes,groupby=f"leiden_{lineage}",show=False,save=f'_{lineage}_useful_genes_leiden')
        for key in lungmap_cell_card_markers:
            if lineage[:3] == key[:3]:
                lungmap_genes_ls = []
                lungmap_genes_dt = {}
                for k,v in lungmap_cell_card_markers[key].items():
                    lungmap_genes_ls += [x for x in v if x in adata.var_names]
                    lungmap_genes_dt[k] = [x for x in v if x in adata.var_names]
                sc.pl.dotplot(lin_adata, lungmap_genes_dt, groupby=f"leiden_{lineage}", show=False, save=f'_{lineage}_lungmap_leiden')
                sc.pl.umap(lin_adata, color = lungmap_genes_ls,wspace=0.5,show=False,save=f'_{lineage}__pretrim_lungmap_genes')
        sc.pl.dotplot(lin_adata,genes,groupby=f"leiden_{lineage}",show=False,save=f'_{lineage}_useful_genes_leiden')

        sc.pl.umap(lin_adata, color = genes,wspace=0.5,show=False,save=f'_{lineage}__pretrim_genes')
        sc.pl.umap(lin_adata, color = ['log1p_total_umis','log1p_n_genes_by_umis','doublet_score','pct_umis_mt'],wspace=0.5,show=False,save=f'_{lineage}__pretrim_qc')
        lin_adata.obs["Cell Subtype"] = [leiden_ct_dict[lineage][x] if x in leiden_ct_dict[lineage].keys() else x for x in lin_adata.obs[f"leiden_{lineage}"]]
        lin_adata = lin_adata[(~lin_adata.obs["Cell Subtype"].str.startswith('doublet')) & (~lin_adata.obs["Cell Subtype"].str.startswith('low-quality'))]
        sc.tl.umap(lin_adata, min_dist=0.5)
        sc.pl.umap(lin_adata, color = ['Karyotype','Age total','Library','leiden',f"leiden_{lineage}",
                                       'Cell Subtype'
                                       ],wspace=0.5,show=False,save=f'_{lineage}__posttrim_leiden')
        for key in lungmap_cell_card_markers:
            if lineage[:3] == key[:3]:
                lungmap_genes_ls = []
                lungmap_genes_dt = {}
                for k,v in lungmap_cell_card_markers[key].items():
                    lungmap_genes_ls += [x for x in v if x in adata.var_names]
                    lungmap_genes_dt[k] = [x for x in v if x in adata.var_names]
                sc.pl.dotplot(lin_adata, lungmap_genes_dt, groupby="Cell Subtype", show=False, save=f'_{lineage}_lungmap_celltype')
                sc.pl.umap(lin_adata, color = lungmap_genes_ls,wspace=0.5,show=False,save=f'_{lineage}__posttrim_lungmap_genes')
        sc.pl.dotplot(lin_adata,genes,groupby="Cell Subtype",show=False,save=f'_{lineage}_useful_genes_celltype')
        sc.pl.umap(lin_adata, color = genes,wspace=0.5,show=False,save=f'_{lineage}__posttrim_genes')
        sc.pl.umap(lin_adata, color = ['log1p_total_umis','log1p_n_genes_by_umis','doublet_score','pct_umis_mt'],wspace=0.5,show=False,save=f'_{lineage}__posttrim_qc')
        sc.tl.rank_genes_groups(lin_adata, groupby="Cell Subtype", method='wilcoxon', pts=True)

        sc.tl.dendrogram(lin_adata,"Cell Subtype")
        sc.pl.rank_genes_groups_dotplot(
        lin_adata,
        groupby = "Cell Subtype",
        show = False,
        save = f"celltype_markers.png",
        )
        with pd.ExcelWriter(
            f"{figures_lin}/{lineage}_celltype_markers.xlsx", engine = "xlsxwriter"
        ) as writer:
            for ct in lin_adata.obs["Cell Subtype"].cat.categories:
                df = sc.get.rank_genes_groups_df(lin_adata, key="rank_genes_groups", group=ct)
                df.set_index("names")
                df["pct_difference"] = df["pct_nz_group"] - df["pct_nz_reference"]
                df.to_excel(writer, sheet_name=f"{ct} v rest"[:31])
        # Add Lineage umaps and leiden clusters to top level
        adata.obs[f"umap_{lineage}_1"] = np.nan
        adata.obs[f"umap_{lineage}_2"] = np.nan
        lin_adata.obs[f"umap_{lineage}_1"] = [x[0] for x in lin_adata.obsm["X_umap"]]
        lin_adata.obs[f"umap_{lineage}_2"] = [x[1] for x in lin_adata.obsm["X_umap"]]
        adata.obs[f"umap_{lineage}_1"].loc[lin_adata.obs.index] = lin_adata.obs[
            f"umap_{lineage}_1"
        ]
        adata.obs[f"umap_{lineage}_2"].loc[lin_adata.obs.index] = lin_adata.obs[
            f"umap_{lineage}_2"
        ]
        adata.obs[f"leiden_{lineage}"] = np.nan
        adata.obs[f"leiden_{lineage}"].loc[lin_adata.obs.index] = lin_adata.obs[
            f"leiden_{lineage}"
        ]
        adata.obsm[f"X_umap_{lineage}"] = adata.obs[
            [f"umap_{lineage}_1", f"umap_{lineage}_2"]
        ].to_numpy()
        del adata.obs[f"umap_{lineage}_1"]
        del adata.obs[f"umap_{lineage}_2"]
        adata.obs["Cell Subtype"].loc[lin_adata.obs.index] = lin_adata.obs[
            "Cell Subtype"
        ]
        plot_obs_abundance(lin_adata,'Cell Subtype',hue='Karyotype',ordered=True,
                       as_percentage=True,save=f"{figures_lin}/{lineage}_celltype_abundance.png")
        with pd.ExcelWriter(
            f"{figures_lin}/metadata_counts.xlsx", engine="xlsxwriter"
        ) as writer:
            obs_list = ["Karyotype", "leiden", "Cell Subtype"]
            num_obs = len(obs_list) + 1
            for ind in range(0, num_obs):
                for subset in itertools.combinations(obs_list, ind):
                    if len(subset) != 0:
                        subset = list(subset)
                        if len(subset) == 1:
                            key = subset[0]
                            lin_adata.obs[key].value_counts().to_excel(writer, sheet_name=key)
                        else:
                            key = "_".join(subset)
                            lin_adata.obs.groupby(subset[:-1])[subset[-1]].value_counts(
                                normalize=True
                            ).to_excel(writer, sheet_name=key[:31])
    adata = adata[~adata.obs['Cell Subtype'].isna()]
    ct_order = []
    for lin in adata.obs['Lineage'].cat.categories:
        for ct in sorted(adata[adata.obs['Lineage'] == lin].obs['Cell Subtype'].unique()):
            ct_order.append(ct)
    adata.obs['Cell Subtype'] = pd.Categorical(adata.obs['Cell Subtype'], categories=ct_order)
    sc.settings.figdir = figures
    sc.pl.umap(adata,color='Cell Subtype',save='Cell_Subtype',show=False)
    sc.pl.umap(adata,color='Lineage',save='Lineage',show=False)

    plot_obs_abundance(adata, 'Cell Subtype', hue='Karyotype', ordered=True,
                       as_percentage=True, save=f"{figures}/celltype_abundance.png",)
    with pd.ExcelWriter(
        f"{figures}/celltype_counts.xlsx", engine="xlsxwriter"
    ) as writer:
        obs_list = ["Library", "Karyotype", "Cell Subtype"]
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
        f"{data}/{adata_name}_celltyped.gz.h5ad", compression="gzip"
    )

