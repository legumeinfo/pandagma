#!/bin/bash
#SBATCH   # Your ...
#SBATCH   # sbatch ...
#SBATCH   # commands ...
#SBATCH   # here ...
#SBATCH   # ...

set -o errexit
set -o nounset
set -o xtrace

date   # print timestamp

##########
## If using conda environment for dependencies:
module load miniconda
source activate pandagma

PDGPATH=$PWD
CONFIG=$PWD/config/family3_4_3.conf

echo "Config: $CONFIG"

export PATH=$PDGPATH/bin:$PATH
echo "PATH: $PATH"

#########
## Fetch relevant data files; e.g.
mkdir -p data
make -C data -j 2 -f $PDGPATH/get_data/family3_4_3.mk

#########
## Filter transposable elements
pandagma TEfilter -c $CONFIG

#########
## Run all main steps, assuming input data files exist in ./data or data_TEfilter
# Work directory will be ./work_pandagma
# Output will go to ./out_pandagma
 pandagma fam -c $CONFIG -d data_TEfilter

#########
## Run individual steps
# pandagma fam -c $CONFIG -s ingest -d data_TEfilter
# pandagma fam -c $CONFIG -s mmseqs
# pandagma fam -c $CONFIG -s filter
# pandagma fam -c $CONFIG -s dagchainer
# pandagma fam -c $CONFIG -s ks_calc
# pandagma fam -c $CONFIG -s ks_filter
# pandagma fam -c $CONFIG -s mcl
# pandagma fam -c $CONFIG -s consense
# pandagma fam -c $CONFIG -s cluster_rest
# pandagma fam -c $CONFIG -s add_extra
# pandagma fam -c $CONFIG -s tabularize
# pandagma fam -c $CONFIG -s align_protein
# pandagma fam -c $CONFIG -s model_and_trim
# pandagma fam -c $CONFIG -s calc_trees
# pandagma fam -c $CONFIG -s xfr_aligns_trees
# pandagma fam -c $CONFIG -s summarize

##########
## Optional work-directory cleanup steps
#  pandagma fam -c $CONFIG -s clean
#rm -rf ./work_pandagma

date   # print timestamp

