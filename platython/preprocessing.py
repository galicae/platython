import pandas as pd
import numpy as np


def get_mtdna(rencken_loc, k1m_mito_loc, bonus_mtdna_loc):
    # query Simone's list
    tmp = pd.read_csv(rencken_loc, sep="\t")
    rencken_genes = tmp[["features", "BLAST_result_details"]]
    is_mito = rencken_genes["BLAST_result_details"].str.contains("mito")
    rencken_mito = rencken_genes["features"][is_mito]

    # additional mito entries from aligning to the mitochondrial genome
    k1m_mito_list = pd.read_csv(k1m_mito_loc, sep="\t")
    k1m_mito_candidates = (
        k1m_mito_list["Name"].str.replace("TRINITY_", "").str.replace("_i.*", "")
    )

    # bonus entries from the mmseqs2 annotation
    bonus_mtdna_list = pd.read_csv(bonus_mtdna_loc, sep="\t")
    bonus_mtdna_candidates = bonus_mtdna_list["gene"].str.replace("-", "_")

    # only keep unique IDs
    return np.unique(
        np.concatenate((rencken_mito, k1m_mito_candidates, bonus_mtdna_candidates))
    )


def get_rrna(rencken_loc):
    tmp = pd.read_csv(rencken_loc, sep="\t")
    rencken_genes = tmp[["features", "BLAST_result_details"]]
    is_ribo = rencken_genes["BLAST_result_details"].str.contains("RNA")
    return np.unique(rencken_genes["features"][is_ribo])


def add_percent_mtdna(adata, mito):
    # find which genes in the object are mitochondrial and add them as a slot
    _overlap, mito_genes, _mito_expressed = np.intersect1d(
        adata.var.index, mito, return_indices=True
    )
    is_mito = np.zeros(len(adata.var.index), dtype=bool)
    is_mito[mito_genes] = True
    adata.var["mito"] = is_mito
    # go over each cell and sum up the non-mtdna percent of reads
    umis_per_cell = np.asarray(np.sum(adata.X, axis=1)).flatten()
    mito_per_cell = np.asarray(np.sum(adata.X[:, adata.var["mito"]], axis=1)).flatten()
    percent_mtdna = mito_per_cell / umis_per_cell
    adata.obs["mtdna"] = percent_mtdna


def add_percent_rrna(adata, ribo):
    # find which genes in the object are ribosomal and add them as a slot
    _overlap, ribo_genes, _ribo_expressed = np.intersect1d(
        adata.var.index, ribo, return_indices=True
    )
    is_ribo = np.zeros(len(adata.var.index), dtype=bool)
    is_ribo[ribo_genes] = True
    adata.var["ribo"] = is_ribo
    # go over each cell and sum up the non-rrna percent of reads
    umis_per_cell = np.asarray(np.sum(adata.X, axis=1)).flatten()
    ribo_per_cell = np.asarray(np.sum(adata.X[:, adata.var["ribo"]], axis=1)).flatten()
    percent_rrna = ribo_per_cell / umis_per_cell
    adata.obs["rrna"] = percent_rrna


def add_percent_good_genes(adata):
    # mark non-ribo/mtdna genes as "good"
    adata.var["good_genes"] = ~(adata.var["mito"] | adata.var["ribo"])

    # now use the %ribo and %mito to calculate %good gene for each cell
    perc_ribo = 1 - adata.obs["rrna"]
    perc_mito = 1 - adata.obs["mtdna"]
    adata.obs["good_genes"] = (perc_ribo + perc_mito) - 1


def get_tidy_object(adata, mito_cutoff=0.25, ribo_cutoff=0.0):
    """
    Subset objects to only include cells with low mitochondrial content and genes that are not
    mitochondrial or ribosomal.
    """
    good_cells = (adata.obs["mtdna"] < mito_cutoff) & (adata.obs["rrna"] < ribo_cutoff)
    return adata[good_cells][:, adata.var["good_genes"]]


def add_count_stats(adata):
    """
    Count total UMIs and total genes expressed in a cell.
    """
    adata.obs["nCount_RNA"] = np.asarray(np.sum(adata.X, axis=1))[:, 0]
    adata.obs["nFeature_RNA"] = np.asarray(np.sum(adata.X > 0, axis=1))[:, 0]


def get_LUT(lut_loc="/g/arendt/npapadop/data/single_cell/10x/references/twolut_slim.txt"):
    """
    Get the look-up table with the emapper and MMSeqs2 annotation.
    """
    LUT = pd.read_csv(lut_loc, sep="\t")
    LUT["gene"] = LUT["gene"].str.replace("-", "_")
    LUT = LUT.set_index('gene')

    emapper = LUT.name_emapper.str.split("|", expand=True).loc[:, 1:]
    mmseqs2 = LUT.name_mmseqs2hit.str.split("|", expand=True).loc[:, 1:]

    best_name = emapper[1].str.strip().values
    best_name[best_name == "NA"] = emapper[2].str.strip()[best_name == "NA"]
    best_name[best_name == "NA"] = mmseqs2[1].str.strip()[best_name == "NA"]
    best_name[best_name == "no_name_found"] = "NA"
    to_plot = best_name != "NA"

    LUT["best"] = best_name + " [" + emapper.index.values + "]"
    LUT["plot"] = to_plot
    return LUT