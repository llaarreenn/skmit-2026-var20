#!/bin/bash
#BSUB -q short
#BSUB -W 25
#BSUB -x
#BSUB -n 20
#BSUB -m polus-c2-ib.bmc.hpc.cs.msu.ru
#BSUB -R "span[hosts=1]"
#BSUB -J seq_diag
#BSUB -o seq_diag.%J.out
#BSUB -e seq_diag.%J.err
set -eo pipefail

source /polusfs/setenv/setup.SMPI
export LC_ALL=C
unset OMP_PLACES OMP_PROC_BIND OMP_NUM_THREADS OMP_THREAD_LIMIT OMP_DYNAMIC
unset GOMP_CPU_AFFINITY KMP_AFFINITY KMP_HW_SUBSET KMP_PLACE_THREADS XLSMPOPTS
unset MP_BINDPROC MP_TASK_AFFINITY OMPI_MCA_hwloc_base_binding_policy

out="seq_diag_${LSB_JOBID:?}"
mkdir "$out"
mkdir "$out"/{nov,dec,logs}
cp run.sh summary.awk "$out/"
cp solver_seq.cpp "$out/dec/"
cd "$out"

allowed=$(awk '/^Cpus_allowed_list:/{print $2}' /proc/self/status)
lscpu -b -p=CPU,CORE,SOCKET > topology.csv
{
    hostname
    echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
    echo "Cpus_allowed_list=$allowed"
    lscpu
    ppc64_cpu --smt
    /usr/bin/g++ --version
} > metadata.txt
read -r host slots other <<< "$LSB_MCPU_HOSTS"
[[ $host == polus-c2-* && $(hostname -s) == polus-c2-* && $slots == 20 && -z $other &&
   $allowed == 0-159 ]] && grep -qx 'SMT=8' metadata.txt ||
    { echo "Нужен C2 с 20 слотами, SMT8 и доступом к CPU 0-159" >&2; exit 1; }

# На C2 восемь соседних номеров CPU относятся к одному физическому ядру.
awk -F, '!/^#/ {
    if ($1 != n || $2 != int(n/8) || $3 != int(n/80)) bad=1
    ++n
} END {exit (bad || n!=160)}' topology.csv ||
    { echo "Проверьте нумерацию ядер и сокетов в topology.csv" >&2; exit 1; }

original="$HOME/Larionov_614_var20_stage1_v3/seq_v3"
cp "$original" nov/solver_seq
cmp "$original" nov/solver_seq
sha256sum dec/solver_seq.cpp nov/solver_seq run.sh summary.awk > hashes.sha256
sha256sum -c - <<'HASHES'
a0c8e7984b8c25e25f8c7abba6f1661501a9c2d8531335df267f372d56a1daf2  dec/solver_seq.cpp
0d4f2ec695069ce7bc87a759df5ee01f6ef473c2659f227ab90906aca67e117c  nov/solver_seq
HASHES
(
    cd dec
    set -x
    /usr/bin/g++ -O2 -std=c++11 -Wall -Wextra solver_seq.cpp -o solver_seq
) > build.log 2>&1
sha256sum dec/solver_seq >> hashes.sha256
echo '178d9baec3975e80334fe97b46aa0b5ca9d2950255d494a0a2a4dcc993efb658  dec/solver_seq' | sha256sum -c -

for v in nov dec; do
    objcopy -O binary --only-section=.text "$v/solver_seq" "$v/text.bin"
    test -s "$v/text.bin"
    sha256sum "$v/text.bin" >> hashes.sha256
    readelf -p .comment "$v/solver_seq" > "$v/compiler.txt" || :
    objdump -d -C -j .text "$v/solver_seq" > "$v/text.asm" || echo "Нет дизассемблирования $v" >&2
done
if cmp nov/text.bin dec/text.bin > text_comparison.txt; then
    echo '.text identical' > text_comparison.txt
else
    [[ $? == 1 ]] || exit 1
    echo '.text different' >> text_comparison.txt
fi
cat text_comparison.txt

# Раз в секунду читаем маску и последний CPU самого решателя. Наблюдатель на ядре 19.
echo 'run,pid,sample,allowed,cpu,state,cpuinfo_cur_freq_kHz,scaling_cur_freq_kHz' > samples.csv
echo 'run,repeat,version,binding,status,iterations,restarts,step_norm,true_residual,J_true,solve_seconds' > runs.csv
run=0
for r in 1 2 3; do
    case $r in
        1) bindings="free 0 8 80" ;;
        2) bindings="8 80 free 0" ;;
        3) bindings="80 8 0 free" ;;
    esac
    for bind in $bindings; do
        # В каждой паре меняем порядок от повтора к повтору.
        versions=(nov dec)
        if [[ $bind == free || $bind == 8 ]]; then versions=(dec nov); fi
        if [[ $r == 2 ]]; then versions=("${versions[1]}" "${versions[0]}"); fi
        for v in "${versions[@]}"; do
            run=$((run + 1))
            log="logs/${run}_${v}_${bind}_r$r"
            echo "$(date +%T) $log" >> progress.log
            cmd=("./$v/solver_seq" 400 600)
            if [[ $bind != free ]]; then cmd=(taskset -c "$bind" "${cmd[@]}"); fi
            "${cmd[@]}" > "$log.out" 2> "$log.err" &
            pid=$!
            taskset -c 152 /bin/bash -c '
                sample=0
                while sleep 1; do
                    read -ra st 2>/dev/null < "/proc/$1/stat" || break
                    [[ ${st[1]} == "(solver_seq)" && ${st[2]} != Z ]] || break
                    cpu=${st[38]}
                    mask=
                    while read -r key value; do
                        if [[ $key == Cpus_allowed_list: ]]; then mask=$value; break; fi
                    done 2>/dev/null < "/proc/$1/status" || break
                    [[ -n $mask ]] || break
                    dir="/sys/devices/system/cpu/cpu$cpu/cpufreq"
                    read -r actual 2>/dev/null < "$dir/cpuinfo_cur_freq" || actual=NA
                    read -r driver 2>/dev/null < "$dir/scaling_cur_freq" || driver=NA
                    sample=$((sample + 1))
                    echo "$2,$1,$sample,$mask,$cpu,${st[2]},$actual,$driver"
                done
            ' _ "$pid" "$run" >> samples.csv
            wait "$pid"
            awk -F, -v run="$run" -v bind="$bind" '$1==run {
                ++n
                if (NF!=8 || $5!~/^[0-9]+$/ || $5>159) bad=1
                if (bind=="free" ? $4!="0-159" : ($4!=bind || $5!=bind)) bad=1
            } END {exit (bad || !n)}' samples.csv ||
                { echo "Проверьте привязку запуска $run в samples.csv" >&2; exit 1; }
            awk -F= -v label="$run,$r,$v,$bind" '
                {if ($1 in a) bad=1; a[$1]=$2}
                END {
                    if (bad || a["M"]!=400 || a["N"]!=600) exit 1
                    print label "," a["status"] "," a["iterations"] "," a["restarts"] "," \
                          a["step_norm"] "," a["true_residual"] "," a["J_true"] "," a["solve_seconds"]
                }' "$log.out" >> runs.csv
        done
    done
done
awk -f summary.awk runs.csv > summary.csv
cat summary.csv
echo COMPLETE >> progress.log
