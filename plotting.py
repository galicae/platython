import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd
import numpy as np

def diagnostics_hists(obj_list, obj_names):
    fig, ax = plt.subplots(ncols=2, nrows=2)
    fig.set_size_inches(10, 10)
    for i, obj in enumerate(obj_list):
        ax[0, 0].hist(np.log(obj.obs["rrna"]), alpha=0.5, bins=50, label=obj_names[i], density=True)
        ax[0, 0].set_title("Density plot of log-%rrna")
        ax[0, 0].legend();

        ax[0, 1].hist(np.log(obj.obs["mtdna"] + 0.01), alpha=0.5, bins=50, label=obj_names[i], density=True)
        ax[0, 1].set_title("Density plot of log(x+0.01) of %mtdna")
        # ax.axvline(np.log(0.1 + 0.01))
        ax[0, 1].legend();

        ax[1, 0].hist(np.log(obj.obs["nCount_RNA"]), alpha=0.5, bins=50, label=obj_names[i], density=True)
        ax[1, 0].set_title("Density plot of log(nCount_RNA)")
        # ax.axvline(np.log(0.1 + 0.01))
        ax[1, 0].legend();

        ax[1, 1].hist(np.log(obj.obs["nFeature_RNA"]), alpha=0.5, bins=50, label=obj_names[i], density=True)
        ax[1, 1].set_title("Density plot of log(nFeature_RNA)")
        # ax.axvline(np.log(0.1 + 0.01))
        ax[1, 1].legend();
        
        
def diagnostics_scatters(obj_list, obj_names):
    fig, ax = plt.subplots(ncols=2, nrows=2)
    fig.set_size_inches(10, 10)
    for i, obj in enumerate(obj_list):
        sns.kdeplot(obj.obs["good_genes"], np.log(obj.obs["nFeature_RNA"]), ax=ax[0, 0], label=obj_names[i])
        ax[0, 0].set_title("log(#genes) ~ %good genes")
        ax[0, 0].legend();

        sns.kdeplot(obj.obs["mtdna"], np.log(obj.obs["nFeature_RNA"]), ax=ax[0, 1], label=obj_names[i])
        ax[0, 1].set_title("log(#genes) ~ %mtdna")
        # ax.axvline(np.log(0.1 + 0.01))
        ax[0, 1].legend();

        sns.kdeplot(obj.obs["rrna"], np.log(obj.obs["nFeature_RNA"]), ax=ax[1, 0], label=obj_names[i])
        ax[1, 0].set_title("log(#genes) ~ %rrna")
        # ax.axvline(np.log(0.1 + 0.01))
        ax[1, 0].legend();

        ax[1, 1].scatter(obj.obs["nCount_RNA"], obj.obs["nFeature_RNA"], alpha=0.5, label=obj_names[i])
        ax[1, 1].set_title("#genes ~ #UMIs")
        # ax.axvline(np.log(0.1 + 0.01))
        ax[1, 1].legend();

        
def named_genes_clust(adata, cluster, LUT, top=500):
    top_genes = pd.DataFrame(adata.uns['rank_genes_groups']['names']).iloc[:, cluster][:top]
    no_emapper = LUT.loc[top_genes].name_emapper.str.contains("NA | NA")
    no_mmseqs2 = LUT.loc[top_genes].name_emapper.str.contains("no_name")
    keep = (~no_emapper & ~no_mmseqs2)
    return LUT.loc[top_genes][keep]