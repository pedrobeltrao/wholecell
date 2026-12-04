#!/bin/bash
# Full next build of one cell as ONE Slurm job (single node; Snakemake runs the whole DAG inside the job):
#   sbatch --job-name=wc_jurkat_next --cpus-per-task=64 --mem=256G --time=24:00:00 --gpus=0 \
#          scripts/slurm/next_build.sbatch jurkat_next
#   sbatch --job-name=wc_yeast_next  --cpus-per-task=32 --mem=128G --time=12:00:00 \
#          scripts/slurm/next_build.sbatch yeast_next
# Run from a clean checkout of the build commit (scripts/build_isolated.sh refuses a dirty tree and freezes HEAD as a
# git worktree in <build>/_code). Output: <results_root>/<cell_id>/<build_id>/ (results_root of $WHOLECELL_SITE;
# site_next.yaml: data/derived/wholecell_builds). Submit from the repository root. A stopped job: scripts/resume_build.sh
# <build dir> (this script refuses an existing build dir). Partition / account lines: fill in for the cluster.
#SBATCH --output=%x-%j.out
#SBATCH --nodes=1
#SBATCH --ntasks=1
##SBATCH --partition=TBD
##SBATCH --account=TBD
set -euo pipefail
CELL=${1:?usage: sbatch ... next_build.sbatch <cell config> [tag]}
TAG=${2:-}
W=${W:-/cluster/work/beltrao/pbeltrao/agentic_ai/workspaces/virtualcell}
export WHOLECELL_SITE=${WHOLECELL_SITE:-$W/release/site_next.yaml}
export PYTHONHASHSEED=0 FOREGROUND=1
REPO=${REPO:-${SLURM_SUBMIT_DIR:-$(pwd)}}       # submit from the repository root (sbatch runs a spooled copy of this file)
CORES=${SLURM_CPUS_PER_TASK:-16}
echo "job ${SLURM_JOB_ID:-none} on $(hostname): cell $CELL tag '$TAG' cores $CORES repo $REPO commit $(git -C "$REPO" rev-parse --short HEAD)"
exec "$REPO/scripts/build_isolated.sh" "$CELL" "$TAG" "$CORES"
