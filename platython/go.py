import requests
import time
import pandas as pd
import numpy as np


def _post_query_revigo(go_list):
    """
    Submit GO terms to REVIGO and wait for job completion.

    Parameters
    ----------
    go_list : list of str
        GO terms with associated values formatted for REVIGO submission.

    Returns
    -------
    str
        REVIGO job identifier.
    """
    submission = "\n".join(go_list)

    payload = {
        "cutoff": "0.7",
        "valueType": "pvalue",
        "speciesTaxon": "0",
        "measure": "SIMREL",
        "goList": submission,
    }
    r = requests.post("http://revigo.irb.hr/StartJob", data=payload)

    jobid = r.json()["jobid"]

    # Check job status
    running = 1
    while running != 0:
        r = requests.get(f"http://revigo.irb.hr/QueryJob?jobid={jobid}&type=jstatus")
        running = r.json()["running"]
        time.sleep(1)
    return jobid


def _fetch_responses(jobid, namespaces=["1"], response_types=["RTreeMap"]):
    """
    Fetch response payloads from a completed REVIGO job.

    Parameters
    ----------
    jobid : str
        REVIGO job identifier.
    namespaces : list of str, default=["1"]
        REVIGO namespace identifiers to query.
    response_types : list of str, default=["RTreeMap"]
        REVIGO response types to retrieve.

    Returns
    -------
    dict
        Mapping ``(namespace, response_type)`` to ``requests.Response`` objects.
    """
    # Fetch results
    responses = {}
    for namespace in namespaces:
        for response_type in response_types:
            r = (
                requests.post(
                    f"http://revigo.irb.hr/QueryJob?jobid={jobid}&namespace={namespace}&type={response_type}"
                ),
            )
            responses[(namespace, response_type)] = r[0]

    return responses


def ask_revigo(go_list, namespaces=["1"], response_types=["RTreeMap"]):
    """
    Submit GO terms to REVIGO and collect selected result payloads.

    Parameters
    ----------
    go_list : list of str
        GO terms with associated values formatted for REVIGO submission.
    namespaces : list of str, default=["1"]
        REVIGO namespace identifiers to query.
    response_types : list of str, default=["RTreeMap"]
        REVIGO response types to retrieve.

    Returns
    -------
    dict
        Mapping ``(namespace, response_type)`` to ``requests.Response`` objects.
    """
    job_id = _post_query_revigo(go_list)
    responses = _fetch_responses(
        job_id, namespaces=namespaces, response_types=response_types
    )
    return responses


def write_revigo_treemap(response, title="revigo", out="treemap.R"):
    """
    Rewrite REVIGO treemap script output with custom title and PNG export settings.

    Parameters
    ----------
    response : requests.Response
        REVIGO response containing R script content in ``response.text``.
    title : str, default="revigo"
        Plot title written into the script.
    out : str, default="treemap.R"
        Output file path for the rewritten R script.

    Returns
    -------
    None
        Writes the modified script to disk.
    """
    lines = response.text.split("\n")
    for i, l in enumerate(lines):
        if "title =" in l:
            lines[i] = f'title = "{title}",\r'
        if "pdf" in l:
            lines[
                i
            ] = 'png(file="revigo_treemap.png", width=16, height=9, units="in", res=600)\r'
        if "bg.labels" in l:
            lines[i] = "#" + l

    with open(out, "w") as f:
        for l in lines:
            f.write(l + "\n")


def read_go_terms(go_loc, gene_id="gene_id", species_prefix=""):
    """
    Read a GO annotation table and normalize gene identifiers.

    Parameters
    ----------
    go_loc : str
        Path to a tab-separated GO annotation file.
    gene_id : str, default="gene_id"
        Column name containing gene identifiers.
    species_prefix : str, default=""
        Prefix prepended to each gene identifier.

    Returns
    -------
    pandas.DataFrame
        GO annotation table with normalized gene IDs.
    """
    go_terms = pd.read_csv(go_loc, sep="\t")
    go_terms[gene_id] = species_prefix + go_terms[gene_id]
    if "term" in go_terms.columns:
        go_terms.drop(columns=["term"], inplace=True)
    return go_terms


def prepare_go_analysis(
    go_terms, candidates, gene_id="gene_id", association_out="./association"
):
    """
    Build GOEA study/population sets and write a gene-to-GO association file.

    Parameters
    ----------
    go_terms : pandas.DataFrame
        GO annotation table with gene and GO term columns.
    candidates : array-like
        Candidate genes forming the study set.
    gene_id : str, default="gene_id"
        Column name containing gene identifiers.
    association_out : str, default="./association"
        Output path for the association file.

    Returns
    -------
    tuple
        ``(study, population, association_out)`` where ``study`` and ``population`` are sets.
    """
    keep = go_terms[gene_id].isin(candidates)
    study = set(go_terms[gene_id][keep])

    population = set(go_terms[gene_id])

    association = pd.DataFrame(
        go_terms.groupby(gene_id)["go_id"].apply(lambda x: ";".join(x))
    )
    association.reset_index().to_csv(
        association_out, header=False, index=False, sep="\t"
    )
    return study, population, association_out


def table_from_revigo(responses, namespace):
    """
    Parse a REVIGO table response into a DataFrame.

    Parameters
    ----------
    responses : dict
        Dictionary of REVIGO responses keyed by ``(namespace, type)``.
    namespace : str
        Namespace key used to select the ``"Table"`` response.

    Returns
    -------
    pandas.DataFrame or None
        Parsed table or ``None`` if REVIGO returned no rows.
    """
    table = responses[(namespace, "Table")].text.split("\n")[:-1]
    if len(table) == 1:
        return None
    for i, row in enumerate(table):
        table[i] = row.rstrip().split("\t")
        table[i][0] = table[i][0].replace('"', "")
        table[i][1] = table[i][1].replace('"', "")

    return pd.DataFrame(table[1:], columns=table[0])


def group_GO_terms(table, inplace=True):
    """
    Assign contiguous component identifiers to REVIGO table rows.

    Parameters
    ----------
    table : pandas.DataFrame
        REVIGO table containing a ``PC_0`` column.
    inplace : bool, default=True
        If ``True``, writes component IDs into ``table['components']``.

    Returns
    -------
    numpy.ndarray or None
        Component labels when ``inplace=False``; otherwise ``None``.
    """
    components = np.ones(table.shape[0], dtype=int) * -1
    for i, _ in enumerate(components):
        if i == 0:
            components[i] = i
        if table["PC_0"][i] == "null":
            components[i] = components[i - 1]
        else:
            components[i] = components[i - 1] + 1
    if inplace:
        table["components"] = components
    else:
        return components


def find_genes_by_go(terms, gene_map, adata, go_id="go_id", gene_id="gene_id"):
    """
    Return genes annotated to selected GO terms and present in an AnnData object.

    Parameters
    ----------
    terms : array-like
        GO terms to match.
    gene_map : pandas.DataFrame
        Mapping table with GO term and gene ID columns.
    adata : anndata.AnnData
        AnnData object used to restrict genes to observed features.
    go_id : str, default="go_id"
        Column name containing GO terms.
    gene_id : str, default="gene_id"
        Column name containing gene identifiers.

    Returns
    -------
    numpy.ndarray
        Gene IDs present in both the GO mapping and ``adata.var.index``.
    """
    keep = gene_map[go_id].isin(terms)
    genes = gene_map[gene_id][keep].values
    return np.intersect1d(genes, adata.var.index)


def get_go_enriched_genes(
    terms,
    query,
    target,
    target_species,
    query_go_terms,
    target_go_terms,
    celltype_from,
    celltype_to,
    max_genes=50,
):
    """
    Build paired query/target gene lists ranked within GO-enriched terms.

    Parameters
    ----------
    terms : array-like
        GO terms used to select genes.
    query : anndata.AnnData
        Query AnnData object with ranked genes in ``.uns['rank_genes_groups']``.
    target : anndata.AnnData
        Target AnnData object with ranked genes in ``.uns['rank_genes_groups']``.
    target_species : str
        Species prefix used for target gene IDs when missing.
    query_go_terms : pandas.DataFrame
        GO mapping table for query genes.
    target_go_terms : pandas.DataFrame
        GO mapping table for target genes.
    celltype_from : str
        Query cell type key in ranked-gene tables.
    celltype_to : str
        Target cell type key in ranked-gene tables.
    max_genes : int, default=50
        Maximum number of ranked genes retained per species.

    Returns
    -------
    numpy.ndarray
        Two-column array of paired query/target genes with ``None`` placeholders.
    """
    query_genes = find_genes_by_go(terms, query_go_terms, query)
    ranking = pd.DataFrame(query.uns["rank_genes_groups"]["names"])[celltype_from]
    ranking = ranking.reset_index().set_index(celltype_from).loc[query_genes]
    query_genes = ranking.sort_values(by="index")[:max_genes].index.values

    target_genes = find_genes_by_go(terms, target_go_terms, target)
    ranking = pd.DataFrame(target.uns["rank_genes_groups"]["names"])[celltype_to]
    if not ranking[0].startswith(target_species):
        ranking = target_species + "_" + ranking
    ranking = ranking.reset_index().set_index(celltype_to).loc[target_genes]
    target_genes = ranking.sort_values(by="index")[:max_genes].index.values

    query_genes = [[g, None] for g in query_genes]
    target_genes = [[None, g] for g in target_genes]
    go_connections = query_genes + target_genes

    return np.array(go_connections)


def go_plot_title(terms, godag):
    """
    Build a GO plot title from namespace and term name.

    Parameters
    ----------
    terms : array-like
        Ordered GO term identifiers.
    godag : dict-like
        GO DAG object keyed by GO term IDs.

    Returns
    -------
    str
        Title in the form ``"<namespace>/<term_name>"``.
    """
    bla = godag[terms[0]]
    title = bla.namespace + "/" + bla.name
    return title
