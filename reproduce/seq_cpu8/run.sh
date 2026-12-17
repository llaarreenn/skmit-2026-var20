#!/bin/bash
set -eo pipefail
case $1 in
    1) m=800; n=1200; fixed=k14 ;;
    2) m=400; n=600;  fixed=k20 ;;
    *) exit 1 ;;
esac

out="job_${LSB_JOBID:?}"
bin="$PWD/build_$LSB_JOBID"
mkdir "$out" "$bin"
echo "$(date +%T) START job=$LSB_JOBID group=$1" > "$out/progress.log"
trap 'if [[ $? != 0 ]]; then echo "$(date +%T) FAILED" >> "$out/progress.log"; fi' EXIT
sha256sum -c SHA256SUMS > "$out/verify.log"
cp SHA256SUMS reference.csv "$out/"

export LC_ALL=C
source /polusfs/setenv/setup.SMPI
unset OMP_PLACES OMP_PROC_BIND OMP_THREAD_LIMIT
export OMPI_CXX=g++ OMP_DYNAMIC=FALSE OMP_NUM_THREADS=1 GOMP_CPU_AFFINITY=8

allowed=$(awk '/^Cpus_allowed_list:/{print $2}' /proc/self/status)
lscpu -b -p=CPU,CORE,SOCKET > "$out/topology.csv"
{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    echo "Cpus_allowed_list=$allowed"
    lscpu
    ppc64_cpu --smt
    echo "OMP_NUM_THREADS=$OMP_NUM_THREADS GOMP_CPU_AFFINITY=$GOMP_CPU_AFFINITY"
    command -v g++
    g++ --version
} > "$out/metadata.txt"
read -r host slots other <<< "$LSB_MCPU_HOSTS"
[[ $host == polus-c2-ib.bmc.hpc.cs.msu.ru && $slots == 20 && -z $other &&
   $allowed == 0-159 ]] && grep -qx 'SMT=8' "$out/metadata.txt" &&
    grep -qx '8,1,0' "$out/topology.csv" ||
    { echo "Нужен C2 с 20 слотами, SMT8 и CPU 8 на ядре 1 сокета 0" >&2; exit 1; }
grep -Fq 'g++ (GCC) 4.8.5 20150623 (Red Hat 4.8.5-16)' "$out/metadata.txt" ||
    { echo "Изменилась версия g++" >&2; exit 1; }

# Как в исходных заданиях, компилируем каждый solver_seq.cpp отдельно.
for v in conv "$fixed"; do
    mkdir "$bin/$v"
    cp "$v/solver_seq.cpp" affinity.h "$bin/$v/"
    (
        cd "$bin/$v"
        echo "$PWD"
        set -x
        g++ -O2 -std=c++11 -Wall -Wextra solver_seq.cpp -o solver_seq
    ) >> "$out/build.log" 2>&1
    (cd "$bin" && sha256sum "$v/solver_seq") >> "$out/binaries.sha256"
    expected=$(awk -F, -v v="$v" '$1==v {print $NF; exit}' reference.csv)
    echo "$expected  $v/solver_seq" | (cd "$bin" && sha256sum -c -) >> "$out/verify.log"
done

series() {
    local mode=$1 x=$2 y=$3 r prefix log
    prefix="$out/${mode}_${x}x${y}"
    for r in 1 2 3; do
        log="${prefix}_r$r"
        echo "$(date +%T) RUN ${log##*/}" >> "$out/progress.log"
        taskset -c 8 "$bin/$mode/solver_seq" "$x" "$y" > "$log.out" 2> "$log.err"
        # Сам решатель вызывает sched_getaffinity после окончания замера.
        grep -qx 'rank=0 cpus=8 affinity=OK' "$log.err" ||
            { echo "Проверьте привязку в $log.err" >&2; exit 1; }
        echo "$(date +%T) OK  ${log##*/}" >> "$out/progress.log"
    done
    awk -v mode="$mode" -v m="$x" -v n="$y" -v stats="$out/stats.csv" \
        -f stats.awk reference.csv "${prefix}"_r{1,2,3}.out >> "$out/runs.csv"
    echo "$(date +%T) MATCH $mode ${x}x${y}" >> "$out/progress.log"
}

series conv "$m" "$n"
series "$fixed" 12000 18000
cat "$out/stats.csv"
echo COMPLETE >> "$out/progress.log"
