import requests
import time
import pandas as pd


def _post_query_revigo(go_list):
    submission = "\n".join(go_list)

    payload = {
        "cutoff": "0.7",
        "valueType": "pvalue",
        "speciesTaxon": "0",
        "measure": "SIMREL",
        "goList": submission,
    }
    r = requests.post("http://revigo.irb.hr/StartJob.aspx", data=payload)

    jobid = r.json()["jobid"]

    # Check job status
    running = 1
    while running != 0:
        r = requests.post(
            "http://revigo.irb.hr/QueryJob.aspx",
            data={"jobid": jobid, "type": "jstatus"},
        )
        running = r.json()["running"]
        time.sleep(1)
    return jobid


def _fetch_responses(jobid, namespaces=["1"], response_types=["RTreeMap"]):
    # Fetch results
    responses = {}
    for namespace in namespaces:
        for response_type in response_types:
            r = requests.post(
                "http://revigo.irb.hr/QueryJob.aspx",
                data={"jobid": jobid, "namespace": namespace, "type": response_type},
            )
            responses[(namespace, response_type)] = r

    return responses


def ask_revigo(go_list, namespaces=["1"], response_types=["RTreeMap"]):
    job_id = _post_query_revigo(go_list)
    responses = _fetch_responses(
        job_id, namespaces=namespaces, response_types=response_types
    )
    return responses


def write_revigo_treemap(response, title="revigo", out="treemap.R"):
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
    go_terms = pd.read_csv(go_loc, sep="\t")
    go_terms[gene_id] = species_prefix + go_terms[gene_id]
    if "term" in go_terms.columns:
        go_terms.drop(columns=["term"], inplace=True)
    return go_terms


def prepare_go_analysis(
    go_terms, candidates, gene_id="gene_id", association_out="./association"
):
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
