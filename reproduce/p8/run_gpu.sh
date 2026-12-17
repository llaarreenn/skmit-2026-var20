#!/bin/bash
#BSUB -q short
#BSUB -x
#BSUB -n 2
#BSUB -m "polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -R "span[hosts=1]"
#BSUB -gpu "num=2:mode=shared"
#BSUB -W 30
#BSUB -J p8_gpu
#BSUB -o gpu.%J.out
#BSUB -e gpu.%J.err
set -eo pipefail
SECONDS=0
source /polusfs/setenv/setup.SMPI
export OMPI_CC=gcc OMPI_CXX=g++ OMP_NUM_THREADS=1 LC_ALL=C

out="$PWD/job_${LSB_JOBID:?}"
bin="$PWD/build_$LSB_JOBID"
mkdir "$out"
cp solver_cuda*.cu build_fast.h detail.h Makefile run_gpu.sh series.sh stats.awk sources.sha256 "$out/"
cd "$out"
mkdir timing profile
for arch in sm_35 sm_60; do
    make gpu ARCH="$arch" HOST_COMP=mpicc BIN="$bin" 2>&1 | tee -a build.log
done
{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
    ppc64_cpu --smt || true
    nvidia-smi -L || true
    nvidia-smi --query-gpu=index,pci.bus_id,memory.free,memory.total --format=csv || true
    nvcc --version
    mpiexec --version
    sha256sum *.cu *.h Makefile *.sh stats.awk "$bin"/*
} > metadata.txt
cat metadata.txt
source ./series.sh
launch() {
    local mode=$1 v=$2 k=$3 p=$4 t=$5 m=$6 n=$7 log=$8
    local map=()
    if (( p==2 )); then map=(--map-by ppr:1:socket); fi
    mpiexec -np "$p" "${map[@]}" --bind-to core --report-bindings \
        "$bin/cuda_${v}_${k}_sm_60" "$m" "$n" > "$log.out" 2> "$log.err"
}

# Профили хранятся отдельно. Время под nvprof в stats.csv не попадает.
profile() {
    local p=$1 v=$2 r=$3 monitor log rc=0
    local f="profile/cuda_${v}_12000x18000_k14_p${p}_t1_g${p}_r$r"
    local map=() logs=()
    if (( p==2 )); then map=(--map-by ppr:1:socket); fi
    if (( SECONDS>1660 )); then progress "SKIP $f (time)"; failed=1; return 0; fi
    progress "RUN  $f"
    nvidia-smi --query-gpu=timestamp,index,pci.bus_id,utilization.gpu,memory.used,memory.total \
        --format=csv --loop-ms=200 > "$f.gpu.csv" 2> "$f.gpu.err" &
    monitor=$!
    mpiexec -np "$p" "${map[@]}" --bind-to core --report-bindings \
        nvprof --print-summary --log-file "$f.%p.log" --export-profile "$f.%p.nvprof" \
        "$bin/cuda_${v}_14_sm_60" 12000 18000 > "$f.out" 2> "$f.err" || rc=$?
    kill "$monitor" 2>/dev/null || true
    wait "$monitor" || true
    logs=("$f".*.log)
    if (( ${#logs[@]}!=p )); then rc=1; fi
    for log in "${logs[@]}"; do
        [[ -s ${log%.log}.nvprof ]] && grep -q 'GPU activities:' "$log" || rc=1
    done
    grep -q 'MiB' "$f.gpu.csv" && [[ ! -s $f.gpu.err ]] || rc=1
    grep -qx 'status=fixed_steps' "$f.out" && grep -qx 'iterations=14' "$f.out" || rc=1
    if (( rc==0 )); then progress "OK   $f"; else progress "FAIL $f"; failed=1; fi
}

for v in fast base; do
    for p in 1 2; do series 12000 18000 14 cuda "$p" 1 "$v"; done
done
if command -v nvprof >/dev/null; then
    for r in 1 2 3; do
        for v in base fast; do
            for p in 1 2; do profile "$p" "$v" "$r"; done
        done
    done
else
    progress "SKIP nvprof (not installed)"
    failed=1
fi
for v in fast base; do
    for p in 1 2; do
        series 400 600 conv cuda "$p" 1 "$v"
        series 800 1200 conv cuda "$p" 1 "$v"
        series 12000 18000 20 cuda "$p" 1 "$v"
    done
done
finish_job
