#!/bin/bash
set -eo pipefail
export LC_ALL=C

if [[ $1 == rank ]]; then
    shift
    mask=$(awk '/^Cpus_allowed_list:/{print $2}' /proc/self/status)
    cpus=$(lscpu -p=CPU,CORE,SOCKET | awk -F, -v mask="$mask" '
        BEGIN {
            n=split(mask,groups,",")
            for(i=1;i<=n;i++) {
                k=split(groups[i],ends,"-")
                for(c=ends[1]+0;c<=ends[k]+0;c++) allowed[c]=1
            }
        }
        !/^#/ && ($1 in allowed) {
            key=$3 SUBSEP $2
            if(++seen[key]==1) first[++a]=$1
            else if(seen[key]==2) second[++b]=$1
        }
        END {
            if(a!=5 || b<3) exit 1
            for(i=1;i<=5;i++) printf "%s ",first[i]
            for(i=1;i<=3;i++) printf "%s ",second[i]
        }')
    unset OMP_PLACES OMP_PROC_BIND OMP_THREAD_LIMIT
    export GOMP_CPU_AFFINITY="$cpus"
    echo "$(hostname) rank=$OMPI_COMM_WORLD_RANK mask=$mask thread_cpus=$cpus" >&2
    exec "$@"
fi

root=$(cd "$(dirname "$0")" && pwd)
source /polusfs/setenv/setup.SMPI
export OMPI_CXX=g++
export OMP_DYNAMIC=FALSE
export OMP_NUM_THREADS=8

out="$root/experiments/job_${LSB_JOBID}_smt"
mkdir -p "$root/experiments"
mkdir "$out"

make -B -C "$out" -f "$root/Makefile" VPATH="$root" solver_hybrid

{
    echo "$LSB_MCPU_HOSTS"
    lscpu
    mpiexec --version
    mpicxx -show
    sha256sum "$root/solver_hybrid.cpp" "$out/solver_hybrid"
} > "$out/metadata.txt"

for r in 1 2 3; do
    mpiexec -np 4 \
        --map-by ppr:2:socket:pe=5 \
        --bind-to core --report-bindings \
        -x OMP_NUM_THREADS -x OMP_DYNAMIC \
        /bin/bash "$root/run_smt.sh" rank \
        "$out/solver_hybrid" 800 1200 \
        > "$out/run_${r}.out" 2> "$out/run_${r}.err"
done

awk -F= '$1=="solve_seconds"{print $2}' "$out"/run_*.out \
    | sort -g | sed -n '2p' > "$out/median.txt"
