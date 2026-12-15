#!/usr/bin/env bash
set -euo pipefail

: "${LSB_JOBID:?Run only through LSF}"

cd "$(dirname "$0")"

HOST="$(hostname -s)"

if [ "$HOST" != "polus-c2-ib" ]; then
    echo "ERROR: Expected polus-c2-ib, got $HOST"
    exit 1
fi

make -C ../seq solver_seq
make solver_omp omp_thread_probe

export LC_ALL=C
export OMP_DYNAMIC=FALSE

OUT="experiments/job_${LSB_JOBID}_seq_openmp"

if [ -e "$OUT" ]; then
    echo "ERROR: Results directory exists: $OUT"
    exit 1
fi

mkdir -p "$OUT"

{
    echo "Date: $(date -Is)"
    echo "Host: $HOST"
    echo "LSF job: $LSB_JOBID"
    echo "LSF hosts: ${LSB_HOSTS:-unknown}"
    echo "LSF slots: ${LSB_DJOB_NUMPROC:-unknown}"
    echo "OMP_DYNAMIC: $OMP_DYNAMIC"
    echo "OMP_WAIT_POLICY: ${OMP_WAIT_POLICY:-unset}"
    echo "OMP_PROC_BIND: ${OMP_PROC_BIND:-unset}"
    echo
    g++ --version | head -n 1
    echo
    sha256sum ../seq/solver_seq.cpp solver_omp.cpp
    echo
    lscpu
} > "$OUT/metadata.txt"

echo 'M,N,program,threads,repeat,status,iterations,restarts,step_norm,true_residual,J_true,solve_seconds,host,probe_threads' \
> "$OUT/summary.csv"

get_value() {
    awk -F= -v key="$2" '$1 == key {print $2; exit}' "$1"
}

run_test() {
    local program="$1"
    local m="$2"
    local n="$3"
    local threads="$4"
    local rep="$5"

    local name="${program}_${m}x${n}_t${threads}_r${rep}"
    local file="$OUT/${name}.out"
    local err="$OUT/${name}.err"
    local actual="1"

    echo "START $name"

    if [ "$program" = "seq" ]; then
        ../seq/solver_seq "$m" "$n" > "$file" 2> "$err"
    else
        actual=$(
            OMP_NUM_THREADS="$threads" \
            OMP_DYNAMIC=FALSE \
            ./omp_thread_probe
        )

        if [ "$actual" != "$threads" ]; then
            echo "ERROR: OpenMP expected $threads, got $actual"
            exit 1
        fi

        OMP_NUM_THREADS="$threads" \
        OMP_DYNAMIC=FALSE \
        ./solver_omp "$m" "$n" > "$file" 2> "$err"
    fi

    local status
    local iters
    local restarts
    local step
    local residual
    local functional
    local seconds

    status="$(get_value "$file" status)"
    iters="$(get_value "$file" iterations)"
    restarts="$(get_value "$file" restarts)"
    step="$(get_value "$file" step_norm)"
    residual="$(get_value "$file" true_residual)"
    functional="$(get_value "$file" J_true)"
    seconds="$(get_value "$file" solve_seconds)"

    if [ "$status" != "converged_step" ]; then
        echo "ERROR: Convergence failed: $name, status=$status"
        exit 1
    fi

    for value in "$iters" "$restarts" "$step" \
                 "$residual" "$functional" "$seconds"; do
        if [ -z "$value" ]; then
            echo "ERROR: Missing result: $name"
            exit 1
        fi
    done

    echo "$m,$n,$program,$threads,$rep,$status,$iters,$restarts,$step,$residual,$functional,$seconds,$HOST,$actual" \
    >> "$OUT/summary.csv"

    echo "DONE $name, time=${seconds}s"
}

for rep in 1 2 3; do

    echo "========== REPEAT $rep =========="

    run_test seq 20 20 1 "$rep"
    run_test seq 40 40 1 "$rep"
    run_test seq 80 80 1 "$rep"

    run_test omp 80 80 1 "$rep"
    run_test omp 80 80 4 "$rep"
    run_test omp 80 80 16 "$rep"

    run_test seq 400 600 1 "$rep"

    for t in 2 4 8 16; do
        run_test omp 400 600 "$t" "$rep"
    done

    run_test seq 800 1200 1 "$rep"

    for t in 4 8 16 32; do
        run_test omp 800 1200 "$t" "$rep"
    done

done

echo "ALL 48 RUNS COMPLETED"
echo "Results: $OUT/summary.csv"
echo "Finished: $(date -Is)" >> "$OUT/metadata.txt"
