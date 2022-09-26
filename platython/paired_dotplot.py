import pandas as pd
import numpy as np
from numpy.random import default_rng

from scipy.sparse.csgraph import connected_components

import matplotlib as mpl
from matplotlib.cm import ScalarMappable

from platython import util as pu
from platython import cluster as pc
from platython import plotting


def prepare_dotplot(avg_expr, perc_expr, cmap="magma_r", vmin=0, vmax=None):
    """Pivots average expression and percent expressed tables to make them dotplot-friendly.

    Parameters
    ----------
    avg_expr : pandas DataFrame
        Data frame that holds average expression for all genes and all clusters.
    perc_expr : pandas DataFrame
        Data frame that tracks the percentage of cells expressing each gene in every cluster.
    cmap : str or Colormap, optional
        The Colormap instance or registered colormap name used to map scalar data to colors, by
        default "magma_r"
    vmin : int, optional
        Minimum average expression value to show, by default 0
    vmax : _type_, optional
        Maximum average expression value to show, by default None (defaults to maximum average expr.
        value).

    Returns
    -------
    df_avg_expr : pandas DataFrame
        Melted data frame. Each row contains a cluster name, gene name, and the average expression
        value of that gene in that cluster.
    df_perc_expr : pandas DataFrame
        Melted data frame. Each row contains a cluster name, gene name, and the percentage of cells
        expressing the gene in that cluster.
    color : numpy array
        An array that holds RGBA-coded color values for the average expression in a cluster/gene
        combination, according to the input color map.
    """
    df_avg_expr = avg_expr.reset_index().melt("index")
    df_avg_expr.columns = ["row", "column", "value"]
    color = pu.map_to_colormap(df_avg_expr["value"], cmap=cmap, vmin=vmin, vmax=vmax)

    df_perc_expr = perc_expr.reset_index().melt("index")
    df_perc_expr.columns = ["row", "column", "value"]
    return df_avg_expr, df_perc_expr, color


def label_pos(display_coords, key, side="left"):
    """Get the edge coordinates of a label. Keep either the left or the right end of the word.

    Parameters
    ----------
    display_coords : dict
        A dictionary that holds the window extents of tick labels.
    key : str
        The label to retrieve; a gene name.
    side : str, optional
        One of "left" or "right"; depending on orientation will return the leftmost or rightmost position of the label. By default "left"

    Returns
    -------
    x : float
        The left or right edge of the label.
    y : float
        The middle of the label.
    """
    x0, y0, x1, y1 = display_coords[key].flatten()
    if side == "left":
        x = x1
    else:
        x = x0
    y = (y0 + y1) / 2
    return x, y


def calculate_adjacency_matrix(connections, query_genes, target_genes):
    query_G = len(query_genes)
    target_G = len(target_genes)
    adjacency = np.zeros(
        (query_G, target_G), dtype=bool
    )  # not a true adjacency matrix; targetely the top right corner.
    query_connected = {gene: i for i, gene in enumerate(query_genes)}
    target_connected = {gene: i for i, gene in enumerate(target_genes)}

    for [g1, g2] in connections:
        i1 = query_connected[g1]
        i2 = target_connected[g2]
        adjacency[i1, i2] = True

    full_adjacency = np.zeros((query_G + target_G, query_G + target_G), dtype=bool)
    full_adjacency[:query_G][:, query_G:] = adjacency
    full_adjacency[query_G:][:, :query_G] = adjacency.T
    return full_adjacency


def gene_order(full_adjacency, components, query_G):
    comp, freq = np.unique(components, return_counts=True)
    degrees = np.sum(full_adjacency, axis=0)

    keep = freq > 1
    descending = np.argsort(-freq[freq > 1])

    no_comps = len(comp[freq > 1])
    for i, c in enumerate(comp[keep][descending]):
        # degrees[components == c] *= freq[keep][descending][i] * (no_comps - i)
        degrees[components == c] = no_comps - i

    query_degree = degrees[:query_G]
    target_degree = degrees[query_G:]

    query_order = np.argsort(-query_degree)
    target_order = np.argsort(-target_degree)
    return query_order, target_order


def feature_colors(components, query_G, seed=42):
    comp, freq = np.unique(components, return_counts=True)
    rng = default_rng(seed)
    no_comps = len(comp[freq > 1])
    pick_colors = rng.choice(len(plotting.godsnot_102), size=no_comps, replace=False)
    godsnot_keep = {}
    for i, component in enumerate(comp[freq > 1]):
        godsnot_keep[component] = plotting.godsnot_102[pick_colors][i]

    components_colored = ["black"] * len(components)
    for i, component in enumerate(components):
        if component in comp[freq > 1]:
            components_colored[i] = godsnot_keep[component]

    query_comp_color = np.array(components_colored[:query_G])
    target_comp_color = np.array(components_colored[query_G:])
    return query_comp_color, target_comp_color


def get_dot_size(
    query,
    target,
    query_clustering,
    target_clustering,
    query_genes=None,
    target_genes=None,
):
    query_cluster_size = query.obs[query_clustering].value_counts()
    target_cluster_size = target.obs[target_clustering].value_counts()

    query_perc_expr = (
        pc.grouped_obs_present(query, query_clustering) / query_cluster_size
    )
    target_perc_expr = (
        pc.grouped_obs_present(target, target_clustering) / target_cluster_size
    )

    # subset to only the genes we have
    if query_genes is not None and target_genes is not None:
        query_perc_expr = query_perc_expr.loc[query_genes].copy().T
        target_perc_expr = target_perc_expr.loc[target_genes].copy().T
    else:
        print("No genes supplied; returning all genes.")
    return query_perc_expr, target_perc_expr


def get_dot_color(
    query,
    target,
    query_clustering,
    target_clustering,
    query_genes=None,
    target_genes=None,
):
    query_avg_expr = pc.grouped_obs_mean(query, query_clustering)
    target_avg_expr = pc.grouped_obs_mean(target, target_clustering)
    # subset to only the genes we have
    if query_genes is not None and target_genes is not None:
        query_avg_expr = query_avg_expr.loc[query_genes].copy().T
        target_avg_expr = target_avg_expr.loc[target_genes].copy().T
    else:
        print("No genes supplied; returning all genes.")
    return query_avg_expr, target_avg_expr


def plot_dot_legend(dot_legend):
    """Create the dotplot legend, explaining dot size.

    Parameters
    ----------
    dot_legend : matplotlib `axis`
        The subplot of the grid that contains the dotplot legend.
    """
    dot_legend.axis("equal")
    xticks = np.arange(5)
    dot_legend.scatter(
        xticks,
        np.zeros(5),
        s=np.arange(0.2, 1.1, 0.2) * 200,
        c="gray",
        edgecolors="black",
    )
    dot_legend.set_xlim(-0.5, 4.5)
    dot_legend.yaxis.set_visible(False)
    dot_legend.spines[["left", "right", "top", "bottom"]].set_visible(False)
    dot_legend.xaxis.set_ticks(xticks)
    dot_legend.xaxis.set_ticklabels(["20", "40", "60", "80", "100"])
    dot_legend.set_title("Fraction of cells\nin group (%)", fontsize="small")


def _get_mappable(query_avg_expr, target_avg_expr, cmap="magma_r"):
    all_expr = np.concatenate(
        (query_avg_expr.values.flatten(), target_avg_expr.values.flatten())
    )
    max_expr = np.max(all_expr)
    norm = pu.check_colornorm(0, max_expr)
    return ScalarMappable(norm, cmap=cmap)


def plot_colorbar_legend(cbar_legend, query_avg_expr, target_avg_expr, cmap="magma_r"):
    mappable = _get_mappable(query_avg_expr, target_avg_expr, cmap=cmap)
    mpl.colorbar.Colorbar(cbar_legend, mappable=mappable, orientation="horizontal")
    cbar_legend.yaxis.set_visible(False)
    cbar_legend.set_title("Mean expression\nin group", fontsize="small")
    cbar_legend.xaxis.set_tick_params(labelsize="small")
