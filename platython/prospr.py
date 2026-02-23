import numpy as np
import pandas as pd


def grouped_obs_occ(adata, group_key, layer=None):
    """
    Compute per-group fraction of cells with non-zero expression per gene.

    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object containing expression data and group labels.
    group_key : str
        Column name in ``adata.obs`` used to group cells.
    layer : str, optional
        Expression layer to use. If ``None``, uses ``adata.X``.

    Returns
    -------
    pandas.DataFrame
        Fraction-expressed matrix with genes in rows and groups in columns.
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
        out[group] = np.ravel((X > 0).mean(axis=0, dtype=np.float64))
    return out


def exclusivity(percent_expr, in_cutoff=0.8, out_cutoff=0.1):
    """
    Flag genes highly expressed in one cluster and low in all other clusters.

    Parameters
    ----------
    percent_expr : pandas.DataFrame
        Fraction-expressed matrix with genes in rows and clusters in columns.
    in_cutoff : float, default=0.8
        Minimum fraction threshold required in the focal cluster.
    out_cutoff : float, default=0.1
        Maximum allowed fraction in all non-focal clusters.

    Returns
    -------
    pandas.DataFrame
        Boolean exclusivity matrix with same shape as ``percent_expr``.
    """
    exclusive = pd.DataFrame(
        data=False, index=percent_expr.index, columns=percent_expr.columns
    )
    for cluster, perc_gene in percent_expr.iteritems():
        exclusive[cluster] = (perc_gene > in_cutoff) & (
            np.all(percent_expr.drop(cluster, axis=1) < out_cutoff, axis=1)
        )
    return exclusive
