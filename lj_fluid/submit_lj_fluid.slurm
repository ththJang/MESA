#!/bin/bash
# submission of mesa_path_ljfluid.py runs: all four end/path combinations,
# modify for your own environment
#SBATCH tags
#SBATCH --array=0-19

set -eo pipefail
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1

PY=/path/to/python3 # conda env (with OpenMM)
ENDS=(gauss gauss  r12    r12)
PATHS=(mesa linear mesa beutler)
NSEED=5
COMBO=$(( SLURM_ARRAY_TASK_ID / NSEED ))
SEED=$(( SLURM_ARRAY_TASK_ID % NSEED + 1 ))
if (( COMBO > 3 )); then
    echo "array index $SLURM_ARRAY_TASK_ID out of range for NSEED=$NSEED" >&2
    exit 1
fi
END=${ENDS[$COMBO]}
PTH=${PATHS[$COMBO]}
OUT=mesa_${END}_${PTH}_seed${SEED}.out

if [[ -e $OUT ]]; then
    echo "$OUT already exists; refusing to overwrite" >&2
    exit 1
fi

echo "job ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID} on $(hostname): end=$END path=$PTH seed=$SEED threads=$SLURM_CPUS_PER_TASK"
$PY -u mesa_path_ljfluid.py --end "$END" --path "$PTH" --ps 2000 \
    --threads "$SLURM_CPUS_PER_TASK" --seed "$SEED" > "$OUT"
