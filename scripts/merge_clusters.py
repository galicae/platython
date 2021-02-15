#!/usr/bin/env python

# first mute future warnings and only then import pandas
import datetime
import warnings

warnings.simplefilter(action="ignore", category=FutureWarning)
from threadpoolctl import threadpool_limits

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

from tqdm import tqdm

# from ivirshup's answer to a scanpy issue:
# https://github.com/theislab/scanpy/issues/181#issuecomment-534867254
def grouped_obs_mean(adata, group_key, layer=None):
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


def main():
    now = datetime.datetime.now()
    print("## START %02d:%02d" % (now.hour, now.minute))
    # pd_6dpf_nuclei.write_h5ad('./write/pd_6dpf_nuclei_jake.h5ad')
    adata = sc.read_h5ad(
        "/g/arendt/npapadop/repos/platython/write/pd_6dpf_nuclei_jake.h5ad"
    )
    now = datetime.datetime.now()
    print("## READ_FILE %02d:%02d" % (now.hour, now.minute))
    # parameters
    num_genes = 20
    fold_difference = 2
    adj_p_value = 0.05
    # genes = pd_6dpf_nuclei
    min_cells = 10
    original_clustering = "leiden"
    merged_clustering = "leiden_merged"
    verbose = True
    merged = np.array(adata.obs[original_clustering], dtype=int)
    adata.obs[merged_clustering] = merged

    now = datetime.datetime.now()
    print("## START_MERGE1 %02d:%02d" % (now.hour, now.minute))
    # first lnum_geness clusters with <cutoff> or fewer cells into nearest neighbor clusters (only if necessary)
    vals, counts = np.unique(adata.obs[merged_clustering], return_counts=True)
    candidates = np.array(vals[counts < min_cells], dtype=int)
    if verbose:
        print(
            "Seeking to merge %d cluster(s) with %d or fewer cells into nearest neighbor cluster."
            % (len(candidates), min_cells)
        )
    while any(counts < min_cells):
        averages = grouped_obs_mean(adata, merged_clustering)
        merged = np.array(adata.obs[merged_clustering], dtype=int)
        to_merge, merge_with = find_closest_candidate(averages, candidates)
        if verbose:
            print("Merging cluster %d with cluster %d..." % (to_merge, merge_with))
        new_cluster = np.max(merged) + 1
        merged[adata.obs[merged_clustering] == to_merge] = new_cluster
        merged[adata.obs[merged_clustering] == merge_with] = new_cluster
        adata.obs[merged_clustering] = merged
        vals, counts = np.unique(adata.obs[merged_clustering], return_counts=True)
        candidates = np.array(vals[counts < min_cells], dtype=int)

    adata.obs[merged_clustering] = np.array(merged, dtype=str)
    adata.obs[merged_clustering] = adata.obs[merged_clustering].astype("category")

    now = datetime.datetime.now()
    print("## END_MERGE1 %02d:%02d" % (now.hour, now.minute))

    # verbosity: errors (0), warnings (1), info (2), hints (3)
    sc.settings.verbosity = 1

    # in the second loop we will merge clusters that don't satisfy threshold criteria
    now = datetime.datetime.now()
    print("## START_MERGE2 %02d:%02d" % (now.hour, now.minute))
    merged = np.array(adata.obs[merged_clustering], dtype=int)
    tested = []
    candidates = find_closest_neighbours(adata, merged_clustering)
    merge_pair = find_next_merge(
        adata,
        merged_clustering,
        candidates,
        tested,
        num_genes=num_genes,
        fold_cutoff=fold_difference,
        adj_pval_cutoff=adj_p_value,
    )

    while merge_pair is not None:
        to_merge, merge_with = merge_pair
        tested.append(set(merge_pair))
        merge_clusters(adata, merged_clustering, to_merge, merge_with)
        candidates = find_closest_neighbours(adata, merged_clustering)
        merge_pair = find_next_merge(
            adata,
            merged_clustering,
            candidates,
            tested,
            num_genes=num_genes,
            fold_cutoff=fold_difference,
            adj_pval_cutoff=adj_p_value,
        )

    now = datetime.datetime.now()
    print("## END_MERGE2 %02d:%02d" % (now.hour, now.minute))

    adata.write_h5ad(
        "/g/arendt/npapadop/repos/platython/write/pd_6dpf_nuclei_leiden_merged.h5ad"
    )

    now = datetime.datetime.now()
    print("## END %02d:%02d" % (now.hour, now.minute))


if __name__ == "__main__":
    main()
