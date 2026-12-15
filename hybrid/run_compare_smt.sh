#!/bin/bash
set -eo pipefail
export LC_ALL=C

if [[ $1 == mpi_rank ]]; then
    mapfile -t cpus < "$2"
    shift 2
    cpu=${cpus[$OMPI_COMM_WORLD_RANK]}
    taskset -pc "$cpu" $$ >/dev/null
    echo "rank=$OMPI_COMM_WORLD_RANK cpu=$(awk '/^Cpus_allowed_list:/{print $2}' /proc/self/status)" >&2
    exec "$@"
fi

root=$(cd "$(dirname "$0")" && pwd)
mpi_src="$root/../mpi/solver_mpi.cpp"

source /polusfs/setenv/setup.SMPI
export OMPI_CXX=g++ OMP_DYNAMIC=FALSE

out="$root/experiments/job_${LSB_JOBID}_compare_smt"
mkdir -p "$root/experiments"
mkdir "$out"

{
    echo "$LSB_MCPU_HOSTS"
    lscpu
    mpicxx --version
    mpicxx -show
    sha256sum "$mpi_src" "$root/solver_hybrid.cpp"
} > "$out/metadata.txt"

if [[ $(lscpu | awk -F: '/^Thread\(s\) per core:/{print $2+0}') != 8 ]]; then
    echo "Expected SMT8" >&2
    exit 1
fi

mpicxx -std=c++11 -O2 "$mpi_src" -o "$out/solver_mpi"

make -B -C "$out" -f "$root/Makefile" VPATH="$root" solver_hybrid

sha256sum "$out/solver_mpi" "$out/solver_hybrid" >> "$out/metadata.txt"

for r in 1 2 3; do
    export OMP_NUM_THREADS=8

    mpiexec -np 4 \
        --map-by ppr:2:socket:pe=5 \
        --bind-to core --report-bindings \
        -x OMP_NUM_THREADS -x OMP_DYNAMIC \
        /bin/bash "$root/run_smt.sh" rank \
        "$out/solver_hybrid" 800 1200 \
        > "$out/hybrid_${r}.out" 2> "$out/hybrid_${r}.err"

    awk -F'thread_cpus=' 'NF==2 {
        n=split($2,a," ")
        for(i=1;i<=n;i++) if(a[i]~/^[0-9]+$/) print a[i]
    }' "$out/hybrid_${r}.err" | sort -n -u > "$out/cpus_${r}.txt"

    [[ $(wc -l < "$out/cpus_${r}.txt") == 32 ]]
    cmp "$out/cpus_1.txt" "$out/cpus_${r}.txt"

    export OMP_NUM_THREADS=1

    mpiexec -np 32 --oversubscribe --use-hwthread-cpus \
        --map-by slot --bind-to none \
        -x OMP_NUM_THREADS \
        /bin/bash "$root/run_compare_smt.sh" mpi_rank \
        "$out/cpus_${r}.txt" "$out/solver_mpi" 800 1200 \
        > "$out/mpi_${r}.out" 2> "$out/mpi_${r}.err"
done

for mode in mpi hybrid; do
    echo "$mode"
    awk -F= '$1=="solve_seconds"{print $2}' "$out"/${mode}_*.out \
        | sort -g | sed -n '2p'
done > "$out/medians.txt"
