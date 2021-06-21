#!/usr/bin/env python

# first mute future warnings and only then import pandas
import warnings

warnings.simplefilter(action="ignore", category=FutureWarning)
from pathlib import Path
import os
import argparse

import numpy as np
from numpy.random import MT19937
from numpy.random import RandomState, SeedSequence
import scipy as sp
from matplotlib import pyplot as plt
import seaborn as sns

import scanpy as sc
import harmonypy as hm

from platython import normalise as pn
from platython import tome as pt


def main(out_dir, early_loc, late_loc, early_cluster, late_cluster, verbose=True):
    # go to out_dir and operate there; create if it doesn't exist
    # thanks to https://stackoverflow.com/a/273227
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    os.chdir(out_dir)

    sc.settings.verbosity = 3
    sc.settings.set_figure_params(dpi=80, facecolor="white")

    rs = RandomState(MT19937(SeedSequence(42)))  # truly random

    # read data
    early = sc.read(early_loc)
    late = sc.read(late_loc)
    # create merged object
    together = early.concatenate(late)
    together.X = together.layers["counts"]

    together.obs["size_factors"] = pn.size_factors(together)

    if verbose:
        sc.pl.scatter(together, "size_factors", "n_counts", save="_n_counts.pdf")
        sc.pl.scatter(together, "size_factors", "n_genes", save="_n_genes")

        fig, ax = plt.subplots()
        sns.distplot(together.obs.size_factors, bins=50, kde=False, ax=ax)
        plt.savefig("figures/size_factors.pdf")

    # Keep the count data in a counts layer
    together.layers["counts"] = together.X.copy()

    # Normalize adata
    together.X /= together.obs["size_factors"].values[:, None]
    # immediately convert to csr else we have a matrix object at tidy.raw.X later
    together.X = sp.sparse.csr_matrix(together.X)
    sc.pp.log1p(together)

    sc.pp.highly_variable_genes(together, min_mean=0.0125, max_mean=3, min_disp=0.5)

    # Run PCA with a standard 50 components; we will only use 20
    # for the UMAP that shows us how the data is not on top of each other.
    sc.pp.pca(together, n_comps=50, use_highly_variable=True, svd_solver="arpack")
    if verbose:
        sc.pp.neighbors(together, n_pcs=20, metric="cosine")
        sc.tl.umap(together, min_dist=0.01)
        sc.pl.umap(together, color="batch", save="_no_integration.pdf")

    # now integrate using harmony
    ho = hm.run_harmony(
        together.obsm["X_pca"], together.obs, "batch", plot_convergence=True
    )
    # save embedding under the appropriate slot
    together.obsm["X_harmony"] = ho.Z_corr.T
    # now calculate neighbors and a low-dimensional embedding,
    # if the users wish it
    if verbose:
        sc.pp.neighbors(together, metric="cosine", use_rep="X_harmony")

        sc.tl.umap(together, min_dist=0.01)
        sc.pl.umap(together, color="batch", save="_integrated.pdf")

        sc.pl.umap(together, color="batch", groups=["0"], save="_batch0.pdf")
        sc.pl.umap(together, color="batch", groups=["1"], save="_batch1.pdf")

    # calculate the distance matrix on the harmony embedding
    d_harm_cos = sp.spatial.distance.pdist(together.obsm["X_harmony"], metric="cosine")
    d_harm_cos = sp.spatial.distance.squareform(d_harm_cos)

    # find the pseudo-ancestors
    res_harm_cos = pt.pseudo_ancestors(
        together,
        d_harm_cos,
        np.array(early.obs[early_cluster], dtype=str),
        np.array(late.obs[late_cluster], dtype=str),
        bootstrap_reps=500,
        batches=["0", "1"],
    )
    if verbose:
        fig, ax = plt.subplots()
        sns.heatmap(res_harm_cos, ax=ax)
        plt.savefig("figures/heatmap.pdf")
    res_harm_cos.to_csv("./result.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Map unique K1M IDs to the draft genome"
    )
    parser.add_argument(
        "-o",
        dest="out_dir",
        metavar="output_dir/",
        type=str,
        nargs=1,
        help="location of the output",
    )
    parser.add_argument(
        "--from",
        dest="early_loc",
        metavar="/path/to/early/dataset",
        type=str,
        nargs=1,
        help="path to the processed early timepoint h5ad file",
    )
    parser.add_argument(
        "--to",
        dest="late_loc",
        metavar="/path/to/late/dataset",
        type=str,
        nargs=1,
        help="path to the processed late timepoint h5ad file",
    )
    parser.add_argument(
        "--from-clust",
        dest="early_cluster",
        metavar="cluster slot",
        type=str,
        nargs=1,
        help=".obs slot that holds the cluster IDs for the early timepoint",
    )
    parser.add_argument(
        "--to-clust",
        dest="late_cluster",
        metavar="cluster slot",
        type=str,
        nargs=1,
        help=".obs slot that holds the cluster IDs for the late timepoint",
    )
    parser.add_argument("--verbose", dest="verbose", action="store_true", default=False)
    args = parser.parse_args()
    out_dir = args.out_dir[0]
    early_loc = args.early_loc[0]
    late_loc = args.late_loc[0]
    early_cluster = args.early_cluster[0]
    late_cluster = args.late_cluster[0]
    verbose = args.verbose
    # print(out_dir, early_loc, late_loc, early_cluster, late_cluster, verbose)

    main(out_dir, early_loc, late_loc, early_cluster, late_cluster, verbose)