#!/bin/bash
#BSUB -q short
#BSUB -W 30
#BSUB -x
#BSUB -n 20
#BSUB -m polus-c2-ib.bmc.hpc.cs.msu.ru
#BSUB -R "span[hosts=1]"
#BSUB -J p8_cpu
#BSUB -o cpu.%J.out
#BSUB -e cpu.%J.err
set -eo pipefail
SECONDS=0
export LC_ALL=C

# Одна строка cores.txt соответствует одному физическому ядру.
if [[ $1 == rank ]]; then
    cpus=$(awk -v r="${OMPI_COMM_WORLD_RANK:?}" 'NR == r + 1 {print}' "$2")
    if (( OMP_NUM_THREADS == 1 )); then cpus=${cpus%% *}; fi
    shift 2
    export GOMP_CPU_AFFINITY="$cpus"
    exec taskset -c "${cpus// /,}" "$@"
fi

source /polusfs/setenv/setup.SMPI
export LC_ALL=C
export OMPI_CC=gcc OMPI_CXX=g++ OMP_DYNAMIC=FALSE
unset OMP_PLACES OMP_PROC_BIND OMP_THREAD_LIMIT GOMP_CPU_AFFINITY
read -r host slots other <<< "${LSB_MCPU_HOSTS:?}"
[[ $host == polus-c2-* && $slots == 20 && -z $other ]] || { echo "Нужны 20 слотов на C2" >&2; exit 1; }

out="$PWD/job_${LSB_JOBID:?}"
bin="$PWD/build_$LSB_JOBID"
mkdir "$out"
mkdir "$out/timing"
cp solver_*.cpp affinity.h build_fast.h detail.h Makefile run_cpu.sh series.sh stats.awk sources.sha256 "$out/"
cd "$out"
allowed=$(awk '/^Cpus_allowed_list:/{print $2}' /proc/self/status)
lscpu -b -p=CPU,CORE,SOCKET > "$out/topology.csv"
{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    echo "Cpus_allowed_list=$allowed"
    lscpu
    grep -E "^(MemTotal|MemAvailable):" /proc/meminfo
    ppc64_cpu --smt || true
    g++ --version
    mpicxx -show
    mpiexec --version
} > "$out/metadata.txt"

# Учитываем только доступные аппаратные нити каждого ядра.
awk -F, -v mask="$allowed" '
    BEGIN {
        n = split(mask, groups, ",")
        for (i = 1; i <= n; ++i) {
            k = split(groups[i], ends, "-")
            for (j = ends[1]+0; j <= ends[k]+0; ++j) allowed[j] = 1
        }
    }
    !/^#/ && ($1 in allowed) {
        if (seen[$1]++) bad = 1
        key = $3 ":" $2
        if (++count[key] == 1) {
            core[++cores] = key
            if (++socket[$3] == 1) ++sockets
        }
        list[key] = (count[key] == 1 ? $1 : list[key] " " $1)
    }
    END {
        if (bad || sockets != 2 || cores != 20) exit 1
        for (s in socket) if (socket[s] != 10) exit 1
        for (i = 1; i <= cores; ++i) {
            print list[core[i]]
        }
    }' "$out/topology.csv" > "$out/cores.txt" || { echo "Нет двух сокетов по 10 доступных ядер" >&2; exit 1; }

make cpu BIN="$bin" 2>&1 | tee build.log
sha256sum *.cpp *.h Makefile *.sh stats.awk "$bin"/* >> metadata.txt
source ./series.sh

launch() {
    local mode=$1 v=$2 k=$3 p=$4 t=$5 m=$6 n=$7 log=$8
    export OMP_NUM_THREADS=$t
    mpiexec -np "$p" --map-by slot --bind-to none -x OMP_NUM_THREADS -x OMP_DYNAMIC \
        /bin/bash "$PWD/run_cpu.sh" rank "$out/cores.txt" "$bin/${mode}_${v}_$k" "$m" "$n" \
        > "$log.out" 2> "$log.err" || return 1
    awk -v p="$p" -v t="$t" '
        /^rank=/ && $NF=="affinity=OK" {
            if (NF!=t+2 || rank[$1]++) exit 1
            sub(/^cpus=/, "", $2)
            for (i=2; i<NF; ++i) if (used[$i]++) exit 1
            ++nr
        }
        END {if (nr!=p) exit 1}
    ' "$log.err"
}
smt8=0
if awk 'NF!=8 {exit 1}' cores.txt; then smt8=1; fi
cpu_set() {
    local m=$1 n=$2 k=$3 v=$4
    series "$m" "$n" "$k" mpi 20 1 "$v"
    if (( smt8 )); then
        series "$m" "$n" "$k" hybrid 20 8 "$v"
    else
        progress "SKIP hybrid $m $n $k $v (SMT8 unavailable)"
        failed=1
    fi
}
for v in fast base; do cpu_set 12000 18000 14 "$v"; done
for v in fast base; do
    cpu_set 400 600 conv "$v"
    cpu_set 800 1200 conv "$v"
    cpu_set 12000 18000 20 "$v"
done
finish_job
