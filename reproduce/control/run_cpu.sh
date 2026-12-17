#!/bin/bash
#BSUB -q normal
#BSUB -W 40
#BSUB -x
#BSUB -n 20
#BSUB -m polus-c2-ib.bmc.hpc.cs.msu.ru
#BSUB -R "span[hosts=1]"
#BSUB -J seq_pair
#BSUB -o cpu.%J.out
#BSUB -e cpu.%J.err
set -eo pipefail

source /polusfs/setenv/setup.SMPI
unset OMP_PLACES OMP_PROC_BIND OMP_THREAD_LIMIT
export LC_ALL=C OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE GOMP_CPU_AFFINITY=0

out="cpu_${LSB_JOBID:?}"
mkdir "$out"
cp -R seq cpu_conv run_cpu.sh read_run.awk "$out/"
grep -E '  (seq/|cpu_conv/|run_cpu\.sh$|read_run\.awk$)' SHA256SUMS > "$out/sources.sha256"
cd "$out"
sha256sum -c sources.sha256

compiler=$(command -v g++)
lscpu -b -p=CPU,CORE,SOCKET > topology.csv
{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    grep '^Cpus_allowed_list:' /proc/self/status
    lscpu
    ppc64_cpu --smt
    echo "CXX=$compiler OMP_NUM_THREADS=$OMP_NUM_THREADS GOMP_CPU_AFFINITY=$GOMP_CPU_AFFINITY"
    "$compiler" --version
} > metadata.txt
read -r host slots other <<< "$LSB_MCPU_HOSTS"
[[ $host == polus-c2-* && $slots == 20 && -z $other ]] && grep -qx 'SMT=8' metadata.txt ||
    { echo "Нужен один C2 с 20 ядрами и SMT8" >&2; exit 1; }

for v in seq cpu_conv; do
    make -C "$v" -B CXX="$compiler" solver_seq >> build.log 2>&1
done
sha256sum seq/solver_seq cpu_conv/solver_seq > binaries.sha256

echo 'M,N,version,repeat,position,status,iterations,restarts,step_norm,true_residual,J_true,solve_seconds' > runs.csv
order=(seq cpu_conv)
for size in "400 600" "800 1200"; do
    read -r m n <<< "$size"
    for r in 1 2 3; do
        position=0
        for v in "${order[@]}"; do
            position=$((position + 1))
            log="${v}_${m}x${n}_r$r"
            echo "$(date +%T) RUN $log" >> progress.log
            # Перед exec фиксируем маску, которую унаследует решатель.
            taskset -c 0 /bin/bash -c '
                grep "^Cpus_allowed_list:" /proc/$$/status >&2
                exec "$@"
            ' _ "./$v/solver_seq" "$m" "$n" > "$log.out" 2> "$log.err"
            grep -Eq '^Cpus_allowed_list:[[:space:]]*0$' "$log.err"
            if [[ $v == cpu_conv ]]; then grep -qx 'rank=0 cpus=0 affinity=OK' "$log.err"; fi
            awk -v m="$m" -v n="$n" -v label="$v,$r,$position" -f read_run.awk "$log.out" >> runs.csv
            echo "$(date +%T) OK  $log" >> progress.log
        done
        order=("${order[1]}" "${order[0]}")
    done
done

# В числителе — время версии с таймерами, в знаменателе — исходной Seq.
awk -F, '
    function median(a,b,c, x) {
        if (a>b) {x=a; a=b; b=x}
        if (b>c) b=c
        return (a>b ? a : b)
    }
    NR>1 {time[$1,$3,$4] = $12+0}
    END {
        print "M,N,seq_median_s,cpu_conv_median_s,ratio_of_medians,ratio_r1,ratio_r2,ratio_r3"
        for (m=400; m<=800; m+=400) {
            for (r=1; r<=3; ++r) {
                a[r]=time[m,"seq",r]
                b[r]=time[m,"cpu_conv",r]
                if (a[r]<=0 || b[r]<=0) exit 1
            }
            x=median(a[1],a[2],a[3])
            y=median(b[1],b[2],b[3])
            printf "%d,%d,%.17g,%.17g,%.10g,%.10g,%.10g,%.10g\n", m,3*m/2,x,y,y/x,b[1]/a[1],b[2]/a[2],b[3]/a[3]
        }
    }' runs.csv > summary.csv
cat summary.csv
for v in seq cpu_conv; do make -C "$v" clean >> build.log 2>&1; done
echo COMPLETE >> progress.log
