#!/bin/bash
# One-time job: build the MH/AH common-ancestor and archaic-human genome FASTAs
# from hg19 by byte-level SNV patching.
#   common_ancestor.fa : hg19 with MH-derived variants reverted der -> anc
#   archaic_human.fa   : common ancestor with archaic-derived variants ref -> alt
#
# The work is mostly I/O (copies 3.3 GB twice -> needs ~10 GB free in output dir)
# and is single-threaded with tiny RAM, so a small request is plenty.
#
# Usage:
#   bash submit_create_ancestor_and_ah.sh
#   QUEUE=long MEM_MB=16000 bash submit_create_ancestor_and_ah.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRIPT_PATH="$SCRIPT_DIR/create_ancestor_and_ah.py"

MEM_MB=${MEM_MB:-8000}
LOG_DIR=${LOG_DIR:-/home/labs/davidgo/itamarn/log/create_ancestor_and_ah_log}
QUEUE=${QUEUE:-short}
CONDA_ENV=${CONDA_ENV:-mpra_model_env}
CONDA_SH=${CONDA_SH:-$HOME/miniconda3/etc/profile.d/conda.sh}

mkdir -p "$LOG_DIR"

JOB_NAME="create_ancestor_and_ah"

echo "Submitting common-ancestor + archaic-human FASTA build job"
echo "  Script         : $SCRIPT_PATH"
echo "  Output dir     : $SCRIPT_DIR/output"
echo "  Memory request : ${MEM_MB} MB"
echo "  Queue          : $QUEUE"

JOB_SCRIPT=$(mktemp "${LOG_DIR}/${JOB_NAME}.XXXXXX.sh")
cat > "$JOB_SCRIPT" << EOF
#!/bin/bash
source "$CONDA_SH" && conda activate "$CONDA_ENV" &&
export LD_LIBRARY_PATH="\$CONDA_PREFIX/lib:\${LD_LIBRARY_PATH:-}" &&
cd "$SCRIPT_DIR" &&
python "$SCRIPT_PATH"
EOF

bsub -J "$JOB_NAME" \
    -q "$QUEUE" \
    -n 1 \
    -R "rusage[mem=${MEM_MB}]" \
    -o "${LOG_DIR}/${JOB_NAME}.%J.o" \
    -e "${LOG_DIR}/${JOB_NAME}.%J.e" \
    bash "$JOB_SCRIPT"

echo "Job submitted. Logs: ${LOG_DIR}/${JOB_NAME}.<jobid>.{o,e}"
echo "Output will be in: $SCRIPT_DIR/output"
