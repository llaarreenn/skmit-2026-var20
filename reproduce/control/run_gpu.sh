#!/bin/bash
#BSUB -q short
#BSUB -W 5
#BSUB -x
#BSUB -n 2
#BSUB -m "polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -R "span[hosts=1]"
#BSUB -gpu "num=2:mode=shared"
#BSUB -J cuda_fields
#BSUB -o gpu.%J.out
#BSUB -e gpu.%J.err
set -eo pipefail

source /polusfs/setenv/setup.SMPI
export OMPI_CC=gcc OMPI_CXX=g++ OMP_NUM_THREADS=1 LC_ALL=C

out="gpu_${LSB_JOBID:?}"
mkdir "$out"
cp -R cuda run_gpu.sh read_run.awk "$out/"
grep -E '  (cuda/|run_gpu\.sh$|read_run\.awk$)' SHA256SUMS > "$out/sources.sha256"
cd "$out"
sha256sum -c sources.sha256

{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
    ppc64_cpu --smt || true
    nvidia-smi -L
    nvidia-smi --query-gpu=index,pci.bus_id,name,memory.total --format=csv
    nvcc --version
    gcc --version
    mpiexec --version
} > metadata.txt
[[ $(grep -c '^GPU [0-9].*P100' metadata.txt) == 2 ]] ||
    { echo "Для контроля нужны две P100" >&2; exit 1; }

for arch in sm_35 sm_60; do
    make -C cuda -B ARCH="$arch" HOST_COMP=mpicc >> build.log 2>&1
done
sha256sum cuda/solver_cuda_sm_35 cuda/solver_cuda_sm_60 > binaries.sha256

echo 'M,N,processes,status,iterations,restarts,step_norm,true_residual,J_true,solve_seconds' > runs.csv
field() {
    local n=$1 p=$2 log="80x${1}_p${2}"
    local map=()
    if (( p == 2 )); then map=(--map-by ppr:1:socket); fi
    echo "$(date +%T) RUN $log" >> progress.log
    mpiexec -np "$p" "${map[@]}" --bind-to core --report-bindings \
        ./cuda/solver_cuda_sm_60 80 "$n" "$log.csv" > "$log.out" 2> "$log.err"
    awk -v m=80 -v n="$n" -v p="$p" -v label="$p" -f read_run.awk "$log.out" >> runs.csv
    # В CSV идут все узлы прямоугольника, включая внешнюю рамку.
    awk -F, -v n="$n" '
        NR==1 {if ($0!="i,j,x,y,u,in_D") exit 1; next}
        NF!=6 || $1!=(NR-2)%81 || $2!=int((NR-2)/81) ||
        $5 !~ /^-?[0-9]+([.][0-9]+)?([eE][+-]?[0-9]+)?$/ {exit 1}
        END {if (NR!=1+81*(n+1)) exit 1}
    ' "$log.csv"
    echo "$(date +%T) OK  $log" >> progress.log
}

field 80 1
field 80 2
field 40 2
sha256sum 80x80_p1.csv 80x80_p2.csv 80x40_p2.csv > fields.sha256
cat runs.csv
make -C cuda clean >> build.log 2>&1
echo COMPLETE >> progress.log
