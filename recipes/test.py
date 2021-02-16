#!/usr/bin/env python

# first mute future warnings and only then import pandas
import warnings
import datetime

# from threadpoolctl import threadpool_limits

warnings.simplefilter(action="ignore", category=FutureWarning)

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

from platython import preprocessing as pre
from platython import plotting as pl
from platython import cluster as cl


def timestamp(detail=2, text=""):
    now = datetime.datetime.now()
    if detail == 1:
        print("## %d-%02d-%02d %s" % (now.year, now.month, now.day, text))
    elif detail == 2:
        print(
            "## %d-%02d-%02d, %02d:%02d %s"
            % (now.year, now.month, now.day, now.hour, now.minute, text)
        )
