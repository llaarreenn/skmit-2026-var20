#!/bin/bash
#BSUB -q normal
#BSUB -W 45
#BSUB -x
#BSUB -n 20
#BSUB -m polus-c2-ib.bmc.hpc.cs.msu.ru
#BSUB -R "span[hosts=1]"
#BSUB -J cpu_compare
#BSUB -o cpu.%J.out
#BSUB -e cpu.%J.err
set -eo pipefail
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

out="$PWD/experiments/job_${LSB_JOBID:?}"
mkdir -p experiments
mkdir "$out"
allowed=$(awk '/^Cpus_allowed_list:/{print $2}' /proc/self/status)
lscpu -b -p=CPU,CORE,SOCKET > "$out/topology.csv"
{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    echo "Cpus_allowed_list=$allowed"
    lscpu
    ppc64_cpu --smt || true
    g++ --version
    mpicxx -show
    mpiexec --version
} > "$out/metadata.txt"

# Требуются два сокета по 10 ядер, у каждого ядра все 8 аппаратных нитей.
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
            if (count[core[i]] != 8) exit 1
            print list[core[i]]
        }
    }' "$out/topology.csv" > "$out/cores.txt" || { echo "Нет 20 доступных ядер SMT8" >&2; exit 1; }

one_per_core=$(awk '{print $1}' "$out/cores.txt" | paste -sd ' ' -)
all_cpus=$(paste -sd ' ' "$out/cores.txt")
make -B
cp solver_{seq,omp,mpi,hybrid}.cpp affinity.h Makefile run_cpu.sh "$out/"
sha256sum solver_{seq,omp,mpi,hybrid}{.cpp,} affinity.h Makefile run_cpu.sh >> "$out/metadata.txt"

echo 'M,N,program,processes,threads,repeat,status,iterations,restarts,step_norm,true_residual,J_true,init_seconds,solve_seconds,finish_seconds,total_seconds,mpi_halo_seconds,mpi_allreduce_seconds' > "$out/runs.csv"
echo 'M,N,program,processes,threads,metric,min,median,max' > "$out/stats.csv"

series() {
    local m=$1 n=$2 mode=$3 p=$4 t=$5 rep log cpus
    local prefix="$out/${mode}_${m}x${n}_p${p}_t$t"
    export OMP_NUM_THREADS=$t
    for rep in 1 2 3; do
        log="${prefix}_r$rep"
        echo "Запуск ${log##*/}"
        if (( p == 1 )); then
            case "$t" in
                1) cpus=${one_per_core%% *} ;;
                20) cpus=$one_per_core ;;
                160) cpus=$all_cpus ;;
            esac
            GOMP_CPU_AFFINITY="$cpus" taskset -c "${cpus// /,}" \
                "./solver_$mode" "$m" "$n" > "$log.out" 2> "$log.err"
        else
            # Привязку каждого ранга выполняет taskset перед запуском решателя.
            mpiexec -np "$p" --map-by slot --bind-to none -x OMP_NUM_THREADS -x OMP_DYNAMIC \
                /bin/bash "$PWD/run_cpu.sh" rank "$out/cores.txt" "$PWD/solver_$mode" "$m" "$n" \
                > "$log.out" 2> "$log.err"
            awk -F= -v p="$p" '
                /^rank_[0-9]+_total_seconds=/ {time[$1] = $2}
                END {
                    for (i = 0; i < p; ++i) {
                        v = time["rank_" i "_total_seconds"]
                        if (v + 0 <= 0) exit 1
                        if (v + 0 > max) max = v
                    }
                    print "total_seconds=" max
                }' "$log.out" >> "$log.out"
        fi
        # CPU разных рангов не должны пересекаться.
        awk -v p="$p" -v t="$t" '
            /^rank=/ && $NF == "affinity=OK" {
                if (NF != t + 2 || rank[$1]++) exit 1
                sub(/^cpus=/, "", $2)
                for (i = 2; i < NF; ++i) if (used[$i]++) exit 1
                ++ranks
            }
            END {if (ranks != p) exit 1}
        ' "$log.err" || { echo "Проверьте $log.err" >&2; exit 1; }
        awk -F= -v m="$m" -v n="$n" -v mode="$mode" -v p="$p" -v t="$t" -v r="$rep" '
            {a[$1] = $2}
            END {
                if (a["M"] != m || a["N"] != n || (p > 1 && a["processes"] != p) ||
                    a["status"] !~ /^(converged|converged_step|exact_residual)$/ ||
                    a["iterations"] < 1 || a["solve_seconds"] + 0 <= 0 || a["total_seconds"] + 0 <= 0 ||
                    a["init_seconds"] == "" || a["finish_seconds"] == "" ||
                    (p > 1 && (a["mpi_halo_seconds"] == "" || a["mpi_allreduce_seconds"] == ""))) exit 1
                OFS = ","
                print m,n,mode,p,t,r,a["status"],a["iterations"],a["restarts"],a["step_norm"],
                      a["true_residual"],a["J_true"],a["init_seconds"],a["solve_seconds"],
                      a["finish_seconds"],a["total_seconds"],a["mpi_halo_seconds"],a["mpi_allreduce_seconds"]
            }' "$log.out" >> "$out/runs.csv"
    done

    # Для трёх повторов медиана равна среднему по порядку значению.
    awk -F= -v label="$m,$n,$mode,$p,$t" '
        /_seconds=/ && !/^rank_/ {v[$1, ++count[$1]] = $2}
        END {
            for (key in count) {
                if (count[key] != 3) exit 1
                a = v[key,1]; b = v[key,2]; c = v[key,3]
                if (a+0 > b+0) {x = a; a = b; b = x}
                if (b+0 > c+0) {x = b; b = c; c = x}
                if (a+0 > b+0) {x = a; a = b; b = x}
                print label "," key "," a "," b "," c
            }
        }' "${prefix}"_r{1,2,3}.out | sort >> "$out/stats.csv"
}

for size in "400 600" "800 1200"; do
    read -r m n <<< "$size"
    series "$m" "$n" seq    1  1
    series "$m" "$n" omp    1  20
    series "$m" "$n" omp    1  160
    series "$m" "$n" mpi    20 1
    series "$m" "$n" hybrid 20 8
done
echo "Готовы 30 запусков. Результаты в $out"
