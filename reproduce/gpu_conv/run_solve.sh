#!/bin/bash
#BSUB -q short
#BSUB -x
#BSUB -n 2
#BSUB -m "polus-c2-ib.bmc.hpc.cs.msu.ru polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -R "span[hosts=1]"
#BSUB -gpu "num=2:mode=shared"
#BSUB -W 15
#BSUB -J cuda_solve
#BSUB -o solve.%J.out
#BSUB -e solve.%J.err
set -e
SECONDS=0

source /polusfs/setenv/setup.SMPI
export OMPI_CC=gcc
export OMPI_CXX=g++
export OMP_NUM_THREADS=1
export LC_ALL=C

program=./build/solver_cuda_sm_60
out=job_${LSB_JOBID:?}
mkdir "$out"
mkdir "$out/control" "$out/timing" "$out/profile"
cp solver_cuda.cu Makefile run_solve.sh "$out/"
{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
    ppc64_cpu --smt || true
    nvidia-smi -L || true
    sha256sum solver_cuda.cu Makefile run_solve.sh "$program"
} > "$out/metadata.txt"
cat "$out/metadata.txt"

limit=()
run() {
    local ranks=$1 file=$2
    shift 2
    local map=()
    if (( ranks == 2 )); then map=(--map-by ppr:1:socket); fi
    echo "=== $file ==="
    "${limit[@]}" mpiexec -np "$ranks" "${map[@]}" --bind-to core --report-bindings \
        "$@" > "$file.out" 2> "$file.err" || return 1

    # Полное время каждого процесса включает MPI_Init и MPI_Finalize.
    awk -F= -v p="$ranks" '
        /^rank_[0-9]+_total_seconds=/ { t[$1] = $2 }
        END {
            for (i = 0; i < p; ++i) {
                s = t["rank_" i "_total_seconds"]
                if (s + 0 <= 0) exit 1
                if (s + 0 > max) max = s
            }
            print "total_seconds=" max
        }' "$file.out" >> "$file.out"
}

for p in 1 2; do
    file="$out/control/80x80_p$p"
    run "$p" "$file" "$program" 80 80 "$file.csv"
done

for size in "400 600" "800 1200"; do
    read -r m n <<< "$size"
    for p in 1 2; do
        for r in 1 2 3; do
            run "$p" "$out/timing/${m}x${n}_p${p}_r$r" "$program" "$m" "$n"
        done
    done
done
echo "Основные расчёты завершены."

if ! command -v nvprof >/dev/null; then
    echo "Профилирование пропущено, nvprof не найден."
    exit 0
fi

for p in 1 2; do
    # Оставляем 30 секунд до лимита LSF и не начинаем профиль с запасом меньше минуты.
    remaining=$((15 * 60 - SECONDS - 30))
    if (( remaining < 60 )); then
        echo "Недостаточно времени для профилирования на $p GPU."
        break
    fi
    if command -v timeout >/dev/null; then limit=(timeout -k 10 "$remaining"); fi
    file="$out/profile/800x1200_p$p"
    nvidia-smi --query-gpu=timestamp,index,pci.bus_id,utilization.gpu,memory.used,memory.total \
        --format=csv --loop-ms=500 > "$file.gpu.csv" 2> "$file.gpu.err" &
    monitor=$!
    if ! run "$p" "$file" nvprof --print-summary --log-file "$file.%p.log" \
            --export-profile "$file.%p.nvprof" "$program" 800 1200; then
        echo "Ошибка профилирования на $p GPU, см. $file.err" >&2
    fi
    kill "$monitor" 2>/dev/null || true
    wait "$monitor" || true
done
