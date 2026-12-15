#!/bin/bash
# Запускается внутри уже выделенного задания LSF.
set -eo pipefail
mode=$1
case "$mode" in
    c2|two|smt|field) ;;
    *) echo 'Usage: bash run_benchmark.sh c2|two|smt|field' >&2; exit 1 ;;
esac
root=$(cd "$(dirname "$0")" && pwd)
source /polusfs/setenv/setup.SMPI
export OMPI_CXX=g++ OMP_NUM_THREADS=1 LC_ALL=C

read -r host1 slots1 host2 slots2 extra <<< "$LSB_MCPU_HOSTS"
if [[ $mode == c2 || $mode == smt ]]; then
    [[ $host1 == polus-c2-* && $slots1 == 20 && -z $host2 ]] ||
        { echo 'Expected 20 allocated slots on C2' >&2; exit 1; }
else
    [[ $slots1 == 16 && $slots2 == 16 && -z $extra &&
        ( ( $host1 == polus-c2-* && $host2 == polus-c3-* ) ||
          ( $host1 == polus-c3-* && $host2 == polus-c2-* ) ) ]] ||
        { echo 'Expected 16 slots on each of C2 and C3' >&2; exit 1; }
fi
out="$root/experiments/job_${LSB_JOBID:?LSF job required}_$mode"
mkdir -p "$root/experiments"
mkdir "$out"
binary="$out/solver_mpi"
trap 'rm -f "$binary"' EXIT
mpicxx -std=c++11 -O2 "$root/solver_mpi.cpp" -o "$binary"
{
    date
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    mpicxx --version
    mpicxx -show
    sha256sum "$root/solver_mpi.cpp" "$binary"
} > "$out/metadata.txt"

binding=(--map-by core --bind-to core --report-bindings)
if [[ $mode == smt ]]; then
    binding=(--oversubscribe --use-hwthread-cpus --map-by core --bind-to hwthread --report-bindings)
fi
echo 'M,N,processes,repeat,status,iterations,restarts,step_norm,true_residual,J_true,solve_seconds' > "$out/summary.csv"
run() {
    local m=$1 n=$2 p=$3 rep=$4
    local name="$out/mpi_${m}x${n}_p${p}_r${rep}"
    local field=()
    if [[ $m == 80 || $mode == field ]]; then field=("$name.csv"); fi
    mpiexec -np "$p" "${binding[@]}" "$binary" "$m" "$n" "${field[@]}" > "$name.out" 2> "$name.err"
    awk -F= -v m="$m" -v n="$n" -v p="$p" -v rep="$rep" '
        { a[$1]=$2 }
        END {
            if (a["M"]!=m || a["N"]!=n || a["processes"]!=p || a["status"]!="converged" ||
                a["solve_seconds"]=="" || a["iterations"]=="" || a["restarts"]=="" ||
                a["step_norm"]=="" || a["true_residual"]=="" || a["J_true"]=="") exit 1
            print m "," n "," p "," rep "," a["status"] "," a["iterations"] "," a["restarts"] "," \
                  a["step_norm"] "," a["true_residual"] "," a["J_true"] "," a["solve_seconds"]
        }' "$name.out" >> "$out/summary.csv"
}
case "$mode" in
    c2)
        for p in 1 2 4; do run 80 80 "$p" 1; done
        for rep in 1 2 3; do
            for p in 2 4 8 16; do run 400 600 "$p" "$rep"; done
            for p in 4 8 16; do run 800 1200 "$p" "$rep"; done
        done ;;
    two|smt) for rep in 1 2 3; do run 800 1200 32 "$rep"; done ;;
    field) run 800 1200 32 1 ;;
esac
