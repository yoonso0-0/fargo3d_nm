#!/bin/bash
# Run the bhlwind setup on the stellarai CPU nodes (96 cores each).
# Needs a CPU build: make SETUP=bhlwind PARALLEL=1 GPU=0 (see cluster/BHLWIND_GPU.md).
#
# Submit from the repository root:   sbatch cluster/bhlwind_cpu.sbatch
# Change the rank count with --ntasks (or: sbatch --ntasks=8 ...).
#
# QOS limits: test 30 min, short 4 h, medium 1 day, long unlimited.
#SBATCH --job-name=bhlwind-cpu
#SBATCH --account=fpretori
#SBATCH --partition=cpu
#SBATCH --qos=test
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=slurm-%x-%j.out

set -eo pipefail                # no -u: the anaconda module reads an unset PS1

cd "$SLURM_SUBMIT_DIR"            # repository root: OutputDir is relative to it
source cluster/env.sh

echo "Host: $(hostname)   Job: $SLURM_JOB_ID   Ranks: $SLURM_NTASKS"

mpirun -np "$SLURM_NTASKS" ./fargo3d setups/bhlwind/bhlwind.par
