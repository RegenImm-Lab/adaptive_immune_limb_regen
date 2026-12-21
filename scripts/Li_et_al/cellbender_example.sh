#!/bin/bash
#SBATCH -p gpua100
#SBATCH -J cellbender
#SBATCH --nodes=1                                        # Number of cores job will run on
#SBATCH --time=3-00:00                                  # Time limit hrs:min:sec
#SBATCH -o %x_%j.out
#SBATCH -e %x_%j.err

set -euo pipefail

# Clean environment
module --force purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONUSERBASE
export PYTHONNOUSERSITE=1   # ignore user site-packages
hash -r

# Sanity check
nvidia-smi || { echo "GPU/driver not available on this node"; exit 1; }

# Paths 
DATA_HOST=/outs/
SIF=cellbender.sif
TMP_HOST=tmp_cb
PATCH="$(realpath estimation_fixed.py)"
SIF="$(realpath cellbender.sif)"

#control
apptainer exec --nv --cleanenv \
  --env PYTHONNOUSERSITE=1 \
  --bind "${DATA_HOST}:/data" \
  --bind "${TMP_HOST}:/tmp" \
  --bind "${PATCH}:/usr/local/lib/python3.12/site-packages/cellbender/remove_background/estimation.py" \
  "${SIF}" \
  cellbender remove-background \
    --cuda \
    #--learning-rate 0.0000125 \ #we only modified this to 0.0000125 for the control/0dpa sample all other samples were run with default settings
    --input /data/raw_feature_bc_matrix.h5 \
    --output /data/cellbender_out.h5

#html file may fail to output and this can be used to fix that
apptainer exec --cleanenv   --env PYTHONNOUSERSITE=1   --env JUPYTER_PATH=/work/cb_kernels/share/jupyter   --env INPUT_FILE=/data/raw_feature_bc_matrix.h5   --env OUTPUT_FILE=/data/cellbender_out.h5   --bind "${DATA_HOST}:/data"   --bind "$PWD:/work"   --bind "$PWD/report_fixed.py:/usr/local/lib/python3.12/site-packages/cellbender/remove_background/report.py"   --pwd /work   cellbender.sif   python -m jupyter nbconvert     --to notebook     --execute cellbender_report_fixed.ipynb     --ExecutePreprocessor.kernel_name=cellbender     --ExecutePreprocessor.timeout=1200     --output cellbender_report_executed.ipynb

apptainer exec --cleanenv   --env PYTHONNOUSERSITE=1   --bind "${DATA_HOST}:/data"   --bind "$PWD:/work"   --pwd /work   cellbender.sif   python -m jupyter nbconvert     --to html     cellbender_report_executed.ipynb     --output cellbender_out_report_fixed.html     --output-dir /data
