# first mute future warnings and only then import pandas
import datetime
import warnings

warnings.simplefilter(action="ignore", category=FutureWarning)
from threadpoolctl import threadpool_limits

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad


def grouped_obs_mean(adata, group_key, layer=None):
    """
    Helper function to calculate average expression per group in an `AnnData` object. From
    ivirshup's answer to a scanpy issue:
    https://github.com/theislab/scanpy/issues/181#issuecomment-534867254

    Parameters
    ----------
    adata : `AnnData` object
        The object to analyse
    group_key : string
        The name of the `.obs` entry to group by.
    layer : string
        The name of the `.layer` to calculate the averages on.

    Returns
    -------
    out : `pandas.DataFrame`
        A `DataFrame` where the rows are cells and columns are the categories of `group_key`.
    """
    if layer is not None:
        getX = lambda x: x.layers[layer]
    else:
        getX = lambda x: x.X

    grouped = adata.obs.groupby(group_key)
    out = pd.DataFrame(
        np.zeros((adata.shape[1], len(grouped)), dtype=np.float64),
        columns=list(grouped.groups.keys()),
        index=adata.var_names,
    )

    for group, idx in grouped.indices.items():
        X = getX(adata[idx])
        out[group] = np.ravel(X.mean(axis=0, dtype=np.float64))
    return out


def find_closest_candidate(averages, candidates):
    corr = np.corrcoef(averages.T)
    clusters = np.array(averages.columns)
    cand_indices = np.array([np.where(clusters == c) for c in candidates]).flatten()
    ordered_neighbs = np.argsort(-np.abs(corr[cand_indices]), axis=1)
    distances = np.sort(-np.abs(corr[cand_indices]), axis=1)
    nearest = ordered_neighbs[:, 1]
    nearest_dists = np.abs(distances[:, 1])
    closest = np.argmax(nearest_dists)
    to_merge = candidates[closest]
    merge_with = nearest[closest]
    return to_merge, merge_with


def differentially_expressed_genes(
    adata, groupby, group_1, group_2, adj_pval_cutoff=0.05, fold_cutoff=2
):
    sc.tl.rank_genes_groups(
        adata, groupby=groupby, groups=[group_1], reference=group_2, method="wilcoxon"
    )

    logfoldchanges = adata.uns["rank_genes_groups"]["logfoldchanges"].astype(float)
    pvals_adj = adata.uns["rank_genes_groups"]["pvals_adj"].astype(float)

    overexpressed = (logfoldchanges > np.log(fold_cutoff)) & (
        pvals_adj < adj_pval_cutoff
    )
    underexpressed = (logfoldchanges < -np.log(fold_cutoff)) & (
        pvals_adj < adj_pval_cutoff
    )
    return int(np.sum(overexpressed | underexpressed))


def find_closest_neighbours(adata, clustering):
    averages = grouped_obs_mean(adata, clustering)
    corr = np.corrcoef(averages.T)
    clusters = np.array(averages.columns)

    ordered_neighbs = np.argsort(-np.abs(corr), axis=1)
    distances = np.sort(-np.abs(corr), axis=1)
    nearest = clusters[ordered_neighbs[:, 1]]
    nearest_dists = np.abs(distances[:, 1])

    highest_cor = np.argsort(-nearest_dists)

    candidates = pd.DataFrame(
        {
            "from": clusters[highest_cor],
            "to": nearest[highest_cor],
            "dist": nearest_dists[highest_cor],
        }
    )
    return candidates


def find_next_merge(
    adata,
    clustering,
    candidates,
    tested,
    num_genes=20,
    fold_cutoff=2,
    adj_pval_cutoff=0.05,
):
    for _index, row in candidates.iterrows():
        i, j, _d = row
        print("testing %s, %s" % (i, j))
        if set([i, j]) in tested:
            continue

        deg = differentially_expressed_genes(
            adata,
            clustering,
            i,
            j,
            adj_pval_cutoff=adj_pval_cutoff,
            fold_cutoff=fold_cutoff,
        )
        if deg < num_genes:
            return i, j
        else:
            tested.append(set([i, j]))
    return None


def merge_clusters(adata, clustering, to_merge, merge_with, verbose=True):
    numeric = np.array(adata.obs[clustering], dtype=int)
    new_cluster = np.max(numeric) + 1
    numeric[adata.obs[clustering] == to_merge] = new_cluster
    numeric[adata.obs[clustering] == merge_with] = new_cluster
    if verbose:
        print("Merged %s + %s -> %d" % (to_merge, merge_with, new_cluster))
    adata.obs[clustering] = np.array(numeric, dtype=str)
    adata.obs[clustering] = adata.obs[clustering].astype("category")