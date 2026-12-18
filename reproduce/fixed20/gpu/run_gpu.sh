#!/bin/bash
#BSUB -q short
#BSUB -x
#BSUB -n 2
#BSUB -m "polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -R "span[hosts=1]"
#BSUB -gpu "num=2:mode=shared"
#BSUB -W 25
#BSUB -J gpu_fixed
#BSUB -o gpu.%J.out
#BSUB -e gpu.%J.err
set -eo pipefail
SECONDS=0
source /polusfs/setenv/setup.SMPI
export OMPI_CC=gcc OMPI_CXX=g++ OMP_NUM_THREADS=1 LC_ALL=C

out=job_${LSB_JOBID:?}
mkdir "$out"
mkdir "$out/timing" "$out/profile"
cp solver_cuda.cu solver_original.cu Makefile run_gpu.sh ../stats.awk "$out/"
echo '03ab451aaed325f43f340cb71498218f236395b55b45b38cf5f3202016c3b479  solver_original.cu' | sha256sum -c -
make -B ARCH=sm_35 HOST_COMP=mpicc
make -B ARCH=sm_60 HOST_COMP=mpicc
{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
    ppc64_cpu --smt || true
    nvidia-smi -L || true
    nvidia-smi --query-gpu=index,pci.bus_id,memory.free,memory.total --format=csv || true
    nvcc --version
    mpiexec --version
    sha256sum solver_{cuda,original}.cu Makefile run_gpu.sh ../stats.awk build/solver_{cuda,original}_sm_{35,60}
} > "$out/metadata.txt"
cat "$out/metadata.txt"

run() {
    local p=$1 file=$2
    shift 2
    local map=()
    if (( p == 2 )); then map=(--map-by ppr:1:socket); fi
    echo "=== $file ==="
    "${limit[@]}" mpiexec -np "$p" "${map[@]}" --bind-to core --report-bindings \
        "$@" > "$file.out" 2> "$file.err"
}

fixed=./build/solver_cuda_sm_60
original=./build/solver_original_sm_60
limit=()
echo 'M,N,program,processes,threads,metric,r1,r2,r3,min,median,max' > "$out/stats.csv"
failed=0
for p in 1 2; do
    prefix="$out/timing/12000x18000_p$p"
    for r in 1 2 3; do
        if ! run "$p" "${prefix}_r$r" "$fixed" 12000 18000; then
            echo "Ошибка измерения ${prefix}_r$r" >&2
            failed=1
            continue 2
        fi
    done
    if ! awk -v mode=cuda -v p="$p" -v tasks=1 -f ../stats.awk "${prefix}"_r{1,2,3}.out \
            | sort >> "$out/stats.csv"; then
        echo "Серия на $p GPU неполна" >&2
        failed=1
    fi
done

profile() {
    local m=$1 n=$2 p=$3 program=$4
    local file="$out/profile/${m}x${n}_p$p" monitor rc=0 log
    local remaining=$((25 * 60 - SECONDS - 45))
    if (( remaining < 60 )); then
        echo "Пропуск $file, мало времени" >&2
        return
    fi
    if command -v timeout >/dev/null; then limit=(timeout -k 10 "$remaining"); fi
    nvidia-smi --query-gpu=timestamp,index,pci.bus_id,utilization.gpu,memory.used,memory.total \
        --format=csv --loop-ms=200 > "$file.gpu.csv" 2> "$file.gpu.err" &
    monitor=$!
    run "$p" "$file" nvprof --print-summary --log-file "$file.%p.log" \
        --export-profile "$file.%p.nvprof" "$program" "$m" "$n" || rc=$?
    kill "$monitor" 2>/dev/null || true
    wait "$monitor" || true
    if ! grep -q 'MiB' "$file.gpu.csv" || [[ -s $file.gpu.err ]]; then
        echo "Проверьте мониторинг $file.gpu.err и $file.gpu.csv" >&2
    fi
    local logs=("$file".*.log)
    if (( rc == 0 )); then
        if (( ${#logs[@]} != p )); then rc=1; fi
        for log in "${logs[@]}"; do
            [[ -s ${log%.log}.nvprof ]] && grep -q 'GPU activities:' "$log" || rc=1
        done
    fi
    if (( rc != 0 )); then
        echo "Ошибка профилирования $file, код $rc. Обычные замеры сохранены." >&2
    fi
}

if command -v nvprof >/dev/null; then
    for p in 1 2; do profile 12000 18000 "$p" "$fixed"; done
    for p in 1 2; do profile 400 600 "$p" "$original"; done
else
    echo "Профилирование пропущено, нет nvprof" >&2
fi
exit "$failed"
