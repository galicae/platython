#!/usr/bin/env python

import numpy as np
import pandas as pd
import argparse


def annotate_k1m(k1m, index, freq, mrna):
    #     k1m, index, freq, ns = arg
    genes = mrna[index : (index + freq)]["gene_index"]
    possible_genes = mrna[index : (index + freq)]["gene_index"]
    unique_genes = np.unique(possible_genes)
    if (len(unique_genes) == 1) and unique_genes[0] != -1:
        return unique_genes[0]
    else:
        return k1m


def main(start, end, output):
    mrna_loc = (
        "/g/arendt/npapadop/repos/platython-notebook/genome/GMAP_Platy_tXOME_mapped.csv"
    )
    mRNA = pd.read_csv(mrna_loc, index_col=0)
    K1M_ids, indices, freq = np.unique(
        mRNA.trinity, return_index=True, return_counts=True
    )
    res = {}
    print("Summarising positions %d to %d" % (start, end))
    for k1m, i, f in zip(K1M_ids[start:end], indices[start:end], freq[start:end]):
        res[k1m] = annotate_k1m(k1m, i, f, mRNA)
    result = pd.DataFrame([res.keys(), res.values()]).T
    result.columns = ["k1m", "draft"]
    result.to_csv("%s/res_%d_%d.csv" % (output, start, end))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Map unique K1M IDs to the draft genome"
    )
    parser.add_argument(
        "-o",
        dest="output",
        metavar="output_dir/",
        type=str,
        nargs=1,
        help="location of the output",
    )
    parser.add_argument(
        "--from",
        dest="start",
        metavar="i",
        type=int,
        nargs=1,
        help="unique ID to start from",
    )
    parser.add_argument(
        "--to",
        dest="end",
        metavar="j",
        type=int,
        nargs=1,
        help="unique ID to end at",
    )

    args = parser.parse_args()
    output = args.output[0]
    start = args.start[0]
    end = args.end[0]
    main(start, end, output)