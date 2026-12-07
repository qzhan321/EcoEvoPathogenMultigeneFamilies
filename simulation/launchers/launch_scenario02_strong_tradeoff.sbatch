#!/bin/bash
#SBATCH --job-name=var_s02_strong
#SBATCH --time=36:00:00
#SBATCH --output=slurm-%x_%A_%a.out
#SBATCH --error=slurm-%x_%A_%a.err
#SBATCH --array=60101-60128,60129-60156,60157-60190
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=15000
#SBATCH --partition=broadwl

# Midway2 launcher for the strong trade-off case of Scenario 2. Submit from the repository root.
# Set REPO_DIR or SCRATCH_BASE before submission to override either location.
# Add an account directive if required by the active Slurm allocation.

set -euo pipefail

module load gcc/6.1
module load python/cpython-3.7.0

file_prefix="sim"
repo_dir="${REPO_DIR:-${SLURM_SUBMIT_DIR}}"
scratch_base="${SCRATCH_BASE:-/scratch/midway2/${USER}/EcoEvoPathogenMultigeneFamilies}"
run_dir="${scratch_base}/scenario02_strong_tradeoff/${file_prefix}_${SLURM_ARRAY_TASK_ID}"
model_source="${repo_dir}/ABM/standard"
input_source="${repo_dir}/simulation/run_inputs"
model_dir="${run_dir}/model_source"
input_dir="${run_dir}/run_inputs"
build_dir="${run_dir}/run_models"
output_dir="${run_dir}/outputs"

if [[ ! -x "${model_source}/build.py" || ! -f "${input_source}/actualRuns/paramsFixedFitnessDiffAloneNoInnovationTimeSeries.csv" ]]; then
    echo "Repository files not found under ${repo_dir}. Submit from the repository root or set REPO_DIR." >&2
    exit 1
fi
if [[ -e "${run_dir}" ]]; then
    echo "Run directory already exists: ${run_dir}" >&2
    exit 1
fi

mkdir -p "${model_dir}" "${input_dir}" "${build_dir}" "${output_dir}"
cp -R "${model_source}/." "${model_dir}/"
cp -R "${input_source}/." "${input_dir}/"

cd "${input_dir}/actualRuns"
python writeParameters.py \
    -p paramsFixedFitnessDiffAloneNoInnovationTimeSeries.csv \
    -i parameters-template.py \
    -n "${SLURM_ARRAY_TASK_ID}" \
    -r 1 \
    -x "${file_prefix}" \
    -s \
    -o semi-open

python "${model_dir}/build.py" \
    -p "${input_dir}/actualRuns/${file_prefix}_${SLURM_ARRAY_TASK_ID}_r0_input.py" \
    -d "${build_dir}/s0"

cd "${output_dir}"
"${build_dir}/s0/bin/varRdiv"

echo "Completed Scenario 2 strong task ${SLURM_ARRAY_TASK_ID}; output: ${output_dir}"

