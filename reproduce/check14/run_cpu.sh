#!/bin/bash
#BSUB -q short
#BSUB -W 30
#BSUB -x
#BSUB -n 20
#BSUB -m polus-c2-ib.bmc.hpc.cs.msu.ru
#BSUB -R "span[hosts=1]"
#BSUB -J cpu_check_14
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
export OMPI_CXX=g++ OMP_DYNAMIC=FALSE
unset OMP_PLACES OMP_PROC_BIND OMP_THREAD_LIMIT GOMP_CPU_AFFINITY
read -r host slots other <<< "${LSB_MCPU_HOSTS:?}"
[[ $host == polus-c2-* && $slots == 20 && -z $other ]] || { echo "Нужны 20 слотов на C2" >&2; exit 1; }

out="$PWD/job_${LSB_JOBID:?}"
bin="$PWD/build_$LSB_JOBID"
mkdir "$out"
mkdir "$out/timing"
cp solver_*.cpp affinity.h build_fast.h Makefile run_cpu.sh stats.awk "$out/"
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

one_per_core=$(awk '{print $1}' "$out/cores.txt" | paste -sd ' ' -)
all_cpus=$(paste -sd ' ' "$out/cores.txt")
make cpu BIN="$bin" 2>&1 | tee build.log
sha256sum solver_*.cpp affinity.h build_fast.h Makefile run_cpu.sh stats.awk "$bin"/* >> metadata.txt
echo 'M,N,program,version,steps,processes,threads,gpus,metric,r1,r2,r3,min,median,max' > stats.csv

series() {
    local mode=$1 version=$2 p=$3 t=$4 rep log cpus
    local prefix="timing/${mode}_${version}_12000x18000_k14_p${p}_t${t}_g0"
    local program="$bin/solver_$mode"
    if [[ $version == fast ]]; then program="${program}_fast"; fi
    export OMP_NUM_THREADS=$t
    for rep in 1 2 3; do
        log="${prefix}_r$rep"
        echo "Запуск $log"
        if (( p == 1 )); then
            case "$t" in
                1) cpus=${one_per_core%% *} ;;
                20) cpus=$one_per_core ;;
                160) cpus=$all_cpus ;;
            esac
            GOMP_CPU_AFFINITY="$cpus" taskset -c "${cpus// /,}" \
                "$program" 12000 18000 > "$log.out" 2> "$log.err"
        else
            mpiexec -np "$p" --map-by slot --bind-to none -x OMP_NUM_THREADS -x OMP_DYNAMIC \
                /bin/bash "$PWD/run_cpu.sh" rank "$out/cores.txt" "$program" 12000 18000 \
                > "$log.out" 2> "$log.err"
        fi
        # Каждая нить должна работать на своём логическом CPU.
        awk -v p="$p" -v t="$t" '
            /^rank=/ && $NF == "affinity=OK" {
                if (NF != t + 2 || rank[$1]++) exit 1
                sub(/^cpus=/, "", $2)
                for (i = 2; i < NF; ++i) if (used[$i]++) exit 1
                ++ranks
            }
            END {if (ranks != p) exit 1}
        ' "$log.err" || { echo "Проверьте $log.err" >&2; exit 1; }
    done
    awk -v m=12000 -v n=18000 -v mode="$mode" -v version="$version" -v k=14 \
        -v p="$p" -v threads="$t" -f stats.awk "${prefix}"_r{1,2,3}.out | sort >> stats.csv
}

smt8=0
if awk 'NF != 8 {exit 1}' cores.txt; then smt8=1; fi
series seq base 1 1
series omp base 1 20
series mpi base 20 1
if (( smt8 )); then
    series hybrid base 20 8
    series omp base 1 160
else
    echo "SKIP hybrid 20x8 и omp 160. Доступны не все нити SMT8." | tee -a metadata.txt
fi

# На дополнительную тройку оставляем не менее 150 с вместе с запасом.
if (( 1800 - SECONDS >= 170 )); then
    make cpu_fast BIN="$bin" 2>&1 | tee -a build.log
    sha256sum "$bin"/solver_*_fast >> metadata.txt
    series mpi fast 20 1
    if (( smt8 && 1800 - SECONDS >= 150 )); then
        series hybrid fast 20 8
    else
        echo "SKIP hybrid fast. Нет SMT8 или мало времени." | tee -a metadata.txt
    fi
else
    echo "SKIP mpi fast и hybrid fast. Мало времени." | tee -a metadata.txt
fi
