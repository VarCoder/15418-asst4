#!/usr/bin/env bash
#SBATCH --partition=RM
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=128
#SBATCH --time=00:45:00
#SBATCH --job-name=wr_curve
#SBATCH --output=curve_%j.out
# If required, add your account directive here, for example:
##SBATCH --account=YOUR_GRANT

set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd "$SCRIPT_DIR"

module load openmpi
make clean
make

NPS="1 2 4 8 16 32 64 128" \
BS="1 4 16" \
REPS=2 \
bash ./run_table.sh