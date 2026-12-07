#!/bin/bash
#SBATCH --job-name=var_s01_rep
#SBATCH --time=36:00:00
#SBATCH --output=slurm-%x_%A_%a.out
#SBATCH --error=slurm-%x_%A_%a.err
#SBATCH --array=55004-55006
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=10000
#SBATCH --partition=broadwl

# Adds replicates 1-4 to selected Scenario 1 runs after the primary launcher
# has completed replicate 0. Submit from the repository root.
# Set REPO_DIR or SCRATCH_BASE before submission to override either location.

set -euo pipefail

module load gcc/6.1
module load python/cpython-3.7.0

file_prefix="sim"
repo_dir="${REPO_DIR:-${SLURM_SUBMIT_DIR}}"
scratch_base="${SCRATCH_BASE:-/scratch/midway2/${USER}/EcoEvoPathogenMultigeneFamilies}"
run_dir="${scratch_base}/scenario01_no_tradeoff/${file_prefix}_${SLURM_ARRAY_TASK_ID}"
model_dir="${run_dir}/model_source"
input_dir="${run_dir}/run_inputs"
build_dir="${run_dir}/run_models"
output_dir="${run_dir}/outputs"

if [[ ! -d "${run_dir}" || ! -x "${model_dir}/build.py" ]]; then
    echo "Primary Scenario 1 run directory not found: ${run_dir}" >&2
    exit 1
fi
for replicate in 1 2 3 4; do
    if [[ -e "${build_dir}/s${replicate}" ]]; then
        echo "Build directory already exists: ${build_dir}/s${replicate}" >&2
        exit 1
    fi
done

cd "${input_dir}/actualRuns"
python writeParameters.py \
    -p paramsNoTradeoff.csv \
    -i parameters-template.py \
    -n "${SLURM_ARRAY_TASK_ID}" \
    -r 4 \
    --rep-start 1 \
    -x "${file_prefix}" \
    -s \
    -o semi-open

for replicate in 1 2 3 4; do
    python "${model_dir}/build.py" \
        -p "${input_dir}/actualRuns/${file_prefix}_${SLURM_ARRAY_TASK_ID}_r${replicate}_input.py" \
        -d "${build_dir}/s${replicate}"
    cd "${output_dir}"
    "${build_dir}/s${replicate}/bin/varRdiv"
done

echo "Completed additional Scenario 1 replicates for task ${SLURM_ARRAY_TASK_ID}; output: ${output_dir}"

