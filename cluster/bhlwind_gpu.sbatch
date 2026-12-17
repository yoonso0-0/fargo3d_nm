#!/bin/bash
# Run the bhlwind setup on the stellarai GPU nodes (B200).
#
# Submit from the repository root:   sbatch cluster/bhlwind_gpu.sbatch
# One MPI rank per GPU: change --ntasks and --gres=gpu:N together
# (or override on the command line: sbatch --ntasks=2 --gres=gpu:2 ...).
#
# QOS limits: gpu-test 30 min, gpu-short 4 h, gpu-medium 1 day, gpu-long unlimited.
#SBATCH --job-name=bhlwind-gpu
#SBATCH --account=fpretori
#SBATCH --partition=gpu
#SBATCH --qos=gpu-test
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=16G
#SBATCH --time=00:10:00
#SBATCH --output=slurm-%x-%j.out

set -eo pipefail                # no -u: the anaconda module reads an unset PS1

cd "$SLURM_SUBMIT_DIR"            # repository root: OutputDir is relative to it
source cluster/env.sh

echo "Host: $(hostname)   Job: $SLURM_JOB_ID   Ranks: $SLURM_NTASKS"
nvidia-smi --query-gpu=index,name,compute_cap --format=csv

# The binary is built with MPICUDA=1 (CUDA-aware MPI). That build must be
# started with mpirun, even for one rank, because it picks its GPU from
# OMPI_COMM_WORLD_LOCAL_RANK.
mpirun -np "$SLURM_NTASKS" ./fargo3d setups/bhlwind/bhlwind.par
