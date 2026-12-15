#!/bin/bash
# bsub -q short -x -n 20 -m polus-c2-ib.bmc.hpc.cs.msu.ru -R 'span[hosts=1]' bash run_benchmark.sh one
# bsub -q short -x -n 32 -m 'polus-c2-ib.bmc.hpc.cs.msu.ru polus-c3-ib.bmc.hpc.cs.msu.ru' -R 'span[ptile=16]' bash run_benchmark.sh two
set -eo pipefail
export LC_ALL=C

# Spectrum MPI задаёт маску ранга. Для libgomp выбираем один CPU на физическое ядро.
if [[ $1 == rank ]]; then
    shift
    mask=$(awk '/^Cpus_allowed_list:/{print $2}' /proc/self/status)
    cpus=$(lscpu -p=CPU,CORE,SOCKET | awk -F, -v mask="$mask" '
        BEGIN {
            n = split(mask, groups, ",")
            for (i = 1; i <= n; ++i) {
                parts = split(groups[i], ends, "-")
                for (cpu = ends[1]+0; cpu <= ends[parts]+0; ++cpu) allowed[cpu] = 1
            }
        }
        !/^#/ && ($1 in allowed) && !seen[$3,$2]++ {printf "%s ", $1}
    ')
    read -ra cores <<< "$cpus"
    if (( ${#cores[@]} != OMP_NUM_THREADS )); then
        echo "Unexpected CPU mask $mask for $OMP_NUM_THREADS threads" >&2
        exit 1
    fi
    unset OMP_PLACES OMP_PROC_BIND OMP_THREAD_LIMIT
    export GOMP_CPU_AFFINITY="${cores[*]}"
    echo "$(hostname) rank=$OMPI_COMM_WORLD_RANK mask=$mask thread_cpus=$GOMP_CPU_AFFINITY" >&2
    exec "$@"
fi

root=$(cd "$(dirname "$0")" && pwd)
source /polusfs/setenv/setup.SMPI
export OMPI_CXX=g++ OMP_DYNAMIC=FALSE
mode=$1
read -ra allocation <<< "${LSB_MCPU_HOSTS:?Run inside LSF}"
case "$mode" in
    one) [[ ${#allocation[@]} == 2 && ${allocation[1]} == 20 ]] ;;
    two) [[ ${#allocation[@]} == 4 && ${allocation[1]} == 16 && ${allocation[3]} == 16 ]] ;;
    *) echo "Usage: bash run_benchmark.sh one|two" >&2; exit 1 ;;
esac || { echo "Unexpected LSF allocation: $LSB_MCPU_HOSTS" >&2; exit 1; }

out="$root/experiments/job_${LSB_JOBID:?}_$mode"
mkdir -p "$root/experiments"
mkdir "$out"
make -B -C "$out" -f "$root/Makefile" VPATH="$root" solver_hybrid
{
    echo "$LSB_MCPU_HOSTS"
    mpiexec --version
    mpicxx -show
    sha256sum "$root/solver_hybrid.cpp" "$out/solver_hybrid"
} > "$out/metadata.txt"
echo 'M,N,processes,threads,repeat,status,iterations,restarts,step_norm,true_residual,J_true,solve_seconds' > "$out/runs.csv"
echo 'M,N,processes,threads,median_solve_seconds' > "$out/medians.csv"

series() {
    local m=$1 n=$2 p=$3 t=$4 repeats=$5 rep log median
    local mapping="ppr:1:socket:pe=$t"
    local field=() times=()
    if (( p == 1 )); then mapping="socket:pe=$t"; fi
    export OMP_NUM_THREADS=$t
    for ((rep=1; rep<=repeats; ++rep)); do
        log="$out/${m}x${n}_p${p}_t${t}_r${rep}"
        field=()
        if (( m == 80 || (m == 800 && t == 8 && rep == 1) )); then field=("$log.csv"); fi
        mpiexec -np "$p" --map-by "$mapping" --bind-to core --report-bindings \
            -x OMP_NUM_THREADS -x OMP_DYNAMIC /bin/bash "$root/run_benchmark.sh" rank \
            "$out/solver_hybrid" "$m" "$n" "${field[@]}" > "$log.out" 2> "$log.err"
        awk -F= -v m="$m" -v n="$n" -v p="$p" -v t="$t" -v rep="$rep" '
            {v[$1]=$2}
            END {
                if (v["status"]!="converged" || v["M"]!=m || v["N"]!=n || v["processes"]!=p ||
                    v["solve_seconds"]+0<=0 || v["iterations"]+0<=0) exit 1
                OFS=","
                print m,n,p,t,rep,v["status"],v["iterations"],v["restarts"],v["step_norm"],v["true_residual"],v["J_true"],v["solve_seconds"]
            }' "$log.out" >> "$out/runs.csv"
        times+=("$(awk -F= '$1=="solve_seconds"{print $2}' "$log.out")")
    done
    if (( repeats == 3 )); then
        median=$(printf '%s\n' "${times[@]}" | sort -g | sed -n '2p')
        echo "$m,$n,$p,$t,$median" >> "$out/medians.csv"
    fi
}

if [[ $mode == one ]]; then
    series 80 80 1 4 1
    series 80 80 2 4 1
    for t in 1 2 4 8; do series 400 600 2 "$t" 3; done
else
    for t in 1 2 4 8; do series 800 1200 4 "$t" 3; done
fi
