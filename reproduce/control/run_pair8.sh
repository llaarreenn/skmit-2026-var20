#!/bin/bash
#BSUB -q short
#BSUB -W 30
#BSUB -x
#BSUB -n 20
#BSUB -m polus-c2-ib.bmc.hpc.cs.msu.ru
#BSUB -R "span[hosts=1]"
#BSUB -J pair8
#BSUB -o pair8.%J.out
#BSUB -e pair8.%J.err
set -eo pipefail
SECONDS=0
src="$PWD"
out="$PWD/pair8_${LSB_JOBID:?}"
mkdir "$out"
cd "$out"
progress() { printf '%s %s\n' "$(date +%T)" "$*" | tee -a progress.log; }
trap 'rc=$?; if (( rc != 0 )); then progress "FAILED rc=$rc"; fi' EXIT
progress "START job=$LSB_JOBID"
source /polusfs/setenv/setup.SMPI
unset OMP_PLACES OMP_PROC_BIND OMP_THREAD_LIMIT
export LC_ALL=C OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
cp -R "$src/seq" "$src/cpu_conv" .
cp "$src/read_run.awk" .
cat > source.sha256 <<'SUM'
c8f8706010128b1ae8ad6e73adece93476a67cfac8d4feb7590daec70356a159  seq/Makefile
a0c8e7984b8c25e25f8c7abba6f1661501a9c2d8531335df267f372d56a1daf2  seq/solver_seq.cpp
aae2f924b3399700411cf10fc99524ea2632681d77609c18be88c7f9f651c0f2  cpu_conv/affinity.h
c1f3c1f30ab16ef03b46daa13f78640aae0565067be4e25017fa4f901f9b9df8  cpu_conv/Makefile
a03408fb5f0b94426b049ddf7857a0fba6bb76021ed9d9b52a2f9b4fc716f2eb  cpu_conv/solver_seq.cpp
c53a2e5092d46d3c3d88ca3fd5f569fbb99b20543755ffea04b84b5b332f4e20  read_run.awk
SUM
sha256sum -c source.sha256 > verify.log
{
    hostname
    echo "$LSB_MCPU_HOSTS"
    lscpu
    ppc64_cpu --smt
    /usr/bin/g++ --version
} > metadata.txt
read -r host slots other <<< "$LSB_MCPU_HOSTS"
[[ "$host" == polus-c2-* && "$slots" == 20 && -z "$other" ]] || exit 2
grep -qx 'SMT=8' metadata.txt
lscpu -b -p=CPU,CORE,SOCKET > topology.csv
grep -qx '8,1,0' topology.csv
for v in seq cpu_conv; do
    make -C "$v" -B CXX=/usr/bin/g++ solver_seq >> build.log 2>&1
done
sha256sum seq/solver_seq cpu_conv/solver_seq > binaries.sha256
sha256sum -c - >> verify.log <<'SUM'
178d9baec3975e80334fe97b46aa0b5ca9d2950255d494a0a2a4dcc993efb658  seq/solver_seq
ececb3ed5c3f83386a4d3134ad670907509c5e003cb439a3b859e860d0a755fd  cpu_conv/solver_seq
SUM

echo 'M,N,cpu,version,repeat,position,status,iterations,restarts,step_norm,true_residual,J_true,solve_seconds,wall_seconds,user_seconds,sys_seconds' > runs.csv
TIMEFORMAT='%3R,%3U,%3S'
run_one() {
    local cpu=$1 v=$2 r=$3 pos=$4 row log
    log="cpu${cpu}_${v}_r$r"
    export GOMP_CPU_AFFINITY="$cpu"
    progress "RUN $log"
    { time taskset -c "$cpu" /bin/bash -c '
        grep "^Cpus_allowed_list:" /proc/$$/status >&2
        exec "$@"
    ' _ "./$v/solver_seq" 400 600 > "$log.out" 2> "$log.err"; } 2> "$log.time"
    grep -Eq "^Cpus_allowed_list:[[:space:]]*$cpu$" "$log.err"
    if [[ $v == cpu_conv ]]; then grep -qx "rank=0 cpus=$cpu affinity=OK" "$log.err"; fi
    row=$(awk -v m=400 -v n=600 -v label="$cpu,$v,$r,$pos" -f read_run.awk "$log.out")
    printf '%s,%s\n' "$row" "$(cat "$log.time")" >> runs.csv
    [[ "$row" == *,converged_step,1446,0,9.8986656729012885e-10,8.3775736428767228e-05,-379975087.47939086,* ]] || exit 3
    progress "OK $log solve=${row##*,} wall,user,sys=$(cat "$log.time")"
}
pair() {
    run_one "$1" "$3" "$2" 1
    run_one "$1" "$4" "$2" 2
}
pair 8 1 seq cpu_conv
pair 8 2 cpu_conv seq
pair 8 3 seq cpu_conv
awk -F, '
function med(a,b,c,t) {
    if (a>b) {t=a;a=b;b=t}
    if (b>c) b=c
    return (a>b?a:b)
}
NR>1 && $3==8 {
    if (NF!=16 || $13<=0 || $14<=0 || seen[$4,$5]++) bad=1
    s[$4,$5]=$13; w[$4,$5]=$14
}
END {
    if (bad || NR!=7) exit 1
    for (r=1;r<=3;r++) {
        a[r]=s["seq",r]; b[r]=s["cpu_conv",r]
        if (a[r]<=0 || b[r]<=0) exit 1
    }
    x=med(a[1],a[2],a[3]); y=med(b[1],b[2],b[3])
    print "cpu,seq_s,timed_s,ratio,r1_ratio,r2_ratio,r3_ratio,seq_wall_s,timed_wall_s"
    printf "8,%.9f,%.9f,%.6f,%.6f,%.6f,%.6f,%.3f,%.3f\n",x,y,y/x,b[1]/a[1],b[2]/a[2],b[3]/a[3],med(w["seq",1],w["seq",2],w["seq",3]),med(w["cpu_conv",1],w["cpu_conv",2],w["cpu_conv",3])
}' runs.csv > summary.csv
cat summary.csv
progress 'CPU8 COMPLETE'
# Одна контрольная пара в том же задании, отдельно от медиан CPU 8.
if (( SECONDS < 1380 )); then
    pair 0 1 cpu_conv seq
else
    progress 'CPU0 SKIP (time)'
fi
progress COMPLETE
