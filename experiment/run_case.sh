#!/bin/bash
# Run the experiment test case.
#
#   experiment/run_case.sh NAME [NP] [NTHREADS] [extra nextsim options...]
#
# Runs from the nextsim root with NP MPI ranks (default 1) and NTHREADS OpenMP
# threads per rank (default 1). Writes everything to experiment/output/NAME/:
# a final restart (restart/field_*, mesh_*), log.txt, and time.txt
# (wall-clock seconds). Run length: DURATION env var in days (default 1),
# e.g. DURATION=0.125 experiment/run_case.sh short 4
# NEXTSIM_EXEC selects another nextsim.exec (default: model/bin/nextsim.exec of
# this tree), e.g. a build of an older commit to compare against.
set -e
NAME=$1; NP=${2:-1}; NT=${3:-1}; shift; shift || true; shift || true

ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"
source ./env_compile_macos.bash > /dev/null
export NEXTSIM_MESH_DIR=$ROOT/experiment/mesh
export NEXTSIM_DATA_DIR=$ROOT/experiment/data
export OMP_NUM_THREADS=$NT

OUT=experiment/output/$NAME
rm -rf "$OUT"; mkdir -p "$OUT"

START=$(python3 -c 'import time; print(time.time())')
mpirun --bind-to none -np "$NP" "${NEXTSIM_EXEC:-$ROOT/model/bin/nextsim.exec}" \
    --config-files=experiment/nextsim.cfg \
    --output.exporter_path="$OUT" \
    --simul.duration=${DURATION:-1} \
    --restart.write_initial_restart=false \
    --restart.write_interval_restart=false \
    --restart.write_final_restart=true \
    "$@" > "$OUT/log.txt" 2>&1
python3 -c "import time; print(f'{time.time()-$START:.2f}')" > "$OUT/time.txt"
echo "$NAME: np=$NP threads=$NT wall=$(cat $OUT/time.txt)s regrids=$(grep -o 'nb regrid total = [0-9]*' $OUT/log.txt | awk '{print $NF}')"
