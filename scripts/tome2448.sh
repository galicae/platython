#!/bin/bash -ex
#SBATCH -J TOME24-48
#SBATCH -t 0:60:00
#SBATCH -c 1
#SBATCH --mem=10G
#SBATCH -o /g/arendt/npapadop/cluster/TOME_%j.out
#SBATCH -e /g/arendt/npapadop/cluster/TOME_%j.err

# needed file list
SCRIPT="/g/arendt/npapadop/repos/platython/scripts/tome.py"

module load Anaconda3/2020.07
CONDA_BASE=$(conda info --base)
OUTPUT="/g/arendt/npapadop/data/single_cell/10x/TOME/pdum_24hpf_48hpf/"

source ${CONDA_BASE}/etc/profile.d/conda.sh
conda activate /g/arendt/npapadop/repos/condas/scanpy
which python
python ${SCRIPT} -o ${OUTPUT} --from /g/arendt/npapadop/repos/platython-notebook/write/SN005_scran_mitorrna_filter_lessstrict.h5ad --to /g/arendt/npapadop/repos/platython-notebook/write/SN006_scran_mitorrna_filter_low_rogue.h5ad --from-clust leiden --to-clust leiden_R --verbose

conda deactivate
module unload Anaconda3/2020.07
