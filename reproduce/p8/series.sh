# Общая часть двух LSF-заданий. Один запуск на один лог, статистика только после тройки.
echo 'M,N,program,version,steps,processes,threads,gpus,metric,r1,r2,r3,min,median,max' > stats.csv
: > progress.log
failed=0
progress() { echo "$(date +%T) $*" | tee -a progress.log; }

series() {
    local m=$1 n=$2 k=$3 mode=$4 p=$5 t=$6 v=$7
    local g=0 r log prefix bad=0
    if [[ $mode == cuda ]]; then g=$p; fi
    prefix="timing/${mode}_${v}_${m}x${n}_k${k}_p${p}_t${t}_g$g"
    for r in 1 2 3; do
        log="${prefix}_r$r"
        if (( SECONDS > 1660 )); then progress "SKIP $log (time)"; failed=1; return 0; fi
        progress "RUN  $log"
        if launch "$mode" "$v" "$k" "$p" "$t" "$m" "$n" "$log"; then
            progress "OK   $log"
        else
            progress "FAIL $log"
            bad=1; failed=1
        fi
    done
    if (( bad )); then return 0; fi
    if awk -v mode="$mode" -v version="$v" -v k="$k" -v p="$p" -v threads="$t" \
        -v m="$m" -v n="$n" -f stats.awk "${prefix}"_r{1,2,3}.out | sort > "$prefix.csv"; then
        cat "$prefix.csv" >> stats.csv
        progress "TRIO $prefix"
    else
        progress "FAIL stats $prefix"
        failed=1
    fi
}

finish_job() {
    if (( failed )); then progress "INCOMPLETE"; exit 1; fi
    progress "COMPLETE"
}
