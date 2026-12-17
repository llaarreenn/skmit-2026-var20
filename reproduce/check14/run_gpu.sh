#!/bin/bash
#BSUB -q short
#BSUB -x
#BSUB -n 2
#BSUB -m "polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -R "span[hosts=1]"
#BSUB -gpu "num=2:mode=shared"
#BSUB -W 30
#BSUB -J gpu_check
#BSUB -o gpu.%J.out
#BSUB -e gpu.%J.err
set -eo pipefail
SECONDS=0
source /polusfs/setenv/setup.SMPI
export OMPI_CC=gcc OMPI_CXX=g++ OMP_NUM_THREADS=1 LC_ALL=C

out="$PWD/job_${LSB_JOBID:?}"
bin="$PWD/build_$LSB_JOBID"
mkdir "$out"
cp solver_cuda.cu solver_original.cu build_fast.h Makefile run_gpu.sh stats.awk "$out/"
cd "$out"
mkdir timing control profile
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
    sha256sum *.cu build_fast.h Makefile run_gpu.sh stats.awk "$bin"/*
} > metadata.txt
cat metadata.txt
echo 'M,N,program,version,steps,processes,threads,gpus,metric,r1,r2,r3,min,median,max' > stats.csv
cp stats.csv control/stats.csv

limit=()
run() {
    local p=$1 file=$2
    shift 2
    local map=()
    if (( p == 2 )); then map=(--map-by ppr:1:socket); fi
    echo "=== $file ==="
    "${limit[@]}" mpiexec -np "$p" "${map[@]}" --bind-to core --report-bindings \
        "$@" > "$file.out" 2> "$file.err"
}

# Сравниваем все узлы, включая внешнюю рамку и фиктивную область.
fields() {
    awk -F, -v count="$3" '
        FNR == 1 {next}
        NF != 6 || tolower($5) ~ /nan|inf/ {bad=1}
        NR == FNR {u[FNR]=$5; coord[FNR]=$1 FS $2 FS $3 FS $4 FS $6; ++n; next}
        {
            if (coord[FNR] != ($1 FS $2 FS $3 FS $4 FS $6)) bad=1
            d = $5 - u[FNR]; if (d < 0) d = -d
            if (d > max) {max=d; i=$1; j=$2}
            ++m
        }
        END {
            printf "%s nodes=%d max_abs=%.17g i=%d j=%d\n", FILENAME, m, max, i, j
            if (bad || m != count || n != count) exit 1
        }' "$1" "$2" | tee -a control/fields.log
    if ! cmp -s "$1" "$2"; then
        echo "CHECK Различаются поля $1 и $2" | tee -a control/fields.log >&2
    fi
}

series() {
    local dir=$1 m=$2 n=$3 k=$4 p=$5 r v file
    local tag="${m}x${n}_k${k}_p${p}_t1_g$p" stats=stats.csv
    local versions=(base fast) csv=()
    if [[ $dir == control ]]; then stats=control/stats.csv; fi
    for r in 1 2 3; do
        if [[ $dir == timing && $k == conv ]]; then
            versions=(fast)
        elif (( (r+p) % 2 == 0 )); then
            versions=(base fast)
        else
            versions=(fast base)
        fi
        for v in "${versions[@]}"; do
            file="$dir/cuda_${v}_${tag}_r$r"
            if [[ $dir == control ]]; then csv=("$file.csv"); fi
            run "$p" "$file" "$bin/${v}_${k}_sm_60" "$m" "$n" "${csv[@]}"
        done
        if [[ $dir == control ]]; then
            fields "control/cuda_base_${tag}_r$r.csv" "control/cuda_fast_${tag}_r$r.csv" "$(((m+1)*(n+1)))"
        fi
        if (( ${#versions[@]} == 2 )); then
            local keys='^(status|iterations|attempts|restarts|step_norm|true_residual|J_true)='
            if ! diff -u <(grep -E "$keys" "$dir/cuda_base_${tag}_r$r.out") \
                         <(grep -E "$keys" "$dir/cuda_fast_${tag}_r$r.out") >> pairs.diff; then
                echo "CHECK Показатели различаются, ${tag}_r$r" >&2
            fi
        fi
    done
    for v in "${versions[@]}"; do
        awk -v mode=cuda -v version="$v" -v k="$k" -v p="$p" -v threads=1 -v m="$m" -v n="$n" \
            -f stats.awk "$dir/cuda_${v}_${tag}"_r{1,2,3}.out | sort >> "$stats"
    done
}

series control 80 80 conv 1
series control 80 80 conv 2
series control 80 40 conv 2
for k in 14 20; do
    for p in 1 2; do series timing 12000 18000 "$k" "$p"; done
done
for p in 1 2; do
    series timing 400 600 conv "$p"
    series timing 800 1200 conv "$p"
done

profile() {
    local m=$1 n=$2 k=$3 p=$4 monitor log rc=0
    local file="profile/cuda_fast_${m}x${n}_k${k}_p${p}_t1_g$p"
    local remaining=$((1800 - SECONDS - 45))
    if (( remaining < 90 )); then
        echo "SKIP $file, мало времени" | tee -a profile/status.log >&2
        return
    fi
    if command -v timeout >/dev/null; then limit=(timeout -k 10 "$remaining"); fi
    nvidia-smi --query-gpu=timestamp,index,pci.bus_id,utilization.gpu,memory.used,memory.total \
        --format=csv --loop-ms=200 > "$file.gpu.csv" 2> "$file.gpu.err" &
    monitor=$!
    run "$p" "$file" nvprof --print-summary --log-file "$file.%p.log" \
        --export-profile "$file.%p.nvprof" "$bin/fast_${k}_sm_60" "$m" "$n" || rc=$?
    kill "$monitor" 2>/dev/null || true
    wait "$monitor" || true
    if ! grep -q 'MiB' "$file.gpu.csv" || [[ -s $file.gpu.err ]]; then
        echo "CHECK мониторинг $file" | tee -a profile/status.log >&2
    fi
    local logs=("$file".*.log)
    if (( rc == 0 )); then
        if (( ${#logs[@]} != p )); then rc=1; fi
        for log in "${logs[@]}"; do
            [[ -s ${log%.log}.nvprof ]] && grep -q 'GPU activities:' "$log" || rc=1
        done
    fi
    if (( rc != 0 )); then
        echo "FAIL $file, код $rc" | tee -a profile/status.log >&2
    else
        echo "OK $file" >> profile/status.log
    fi
}

if command -v nvprof >/dev/null; then
    for p in 1 2; do profile 12000 18000 14 "$p"; done
    for p in 1 2; do profile 400 600 conv "$p"; done
    for p in 1 2; do profile 800 1200 conv "$p"; done
    for p in 1 2; do profile 12000 18000 20 "$p"; done
else
    echo "SKIP профили, нет nvprof" | tee -a profile/status.log >&2
fi
