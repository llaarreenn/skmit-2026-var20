# Входные файлы — три независимых запуска одной конфигурации.
BEGIN { FS = "="; OFS = ","; mpi = (mode == "cuda" || p > 1) }
FNR == 1 { ++run }
/^rank=/ { next }
NF == 2 {
    if (($1,run) in value) bad = 1
    value[$1,run] = $2
    if ($1 ~ /_seconds$/ && $1 !~ /^rank_/ ||
        $1 ~ /^(iterations|attempts|restarts|step_norm|true_residual|J_true)$/)
        metric[$1] = 1
}
END {
    if (bad || run != 3) exit 1
    split("iterations attempts restarts step_norm true_residual J_true init_seconds solve_seconds finish_seconds total_seconds", required, " ")
    for (i in required) metric[required[i]] = 1
    if (mpi) metric["mpi_halo_seconds"] = metric["mpi_allreduce_seconds"] = 1
    for (r = 1; r <= 3; ++r) {
        if (value["M",r] != 12000 || value["N",r] != 18000 ||
            value["status",r] != "fixed_steps" || value["iterations",r] != 20 ||
            value["attempts",r] != 20 + value["restarts",r]) exit 1
        # Каждый ранг вывел своё полное время после MPI_Finalize.
        if (mpi) {
            if (value["processes",r] != p) exit 1
            for (i = 0; i < p; ++i) {
                t = value["rank_" i "_total_seconds",r]
                if (t + 0 <= 0) exit 1
                if (t + 0 > value["total_seconds",r] + 0) value["total_seconds",r] = t
            }
        }
        for (key in metric)
            if (value[key,r] !~ /^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/) exit 1
        if (value["step_norm",r] <= 0 || value["solve_seconds",r] <= 0 ||
            value["total_seconds",r] < value["solve_seconds",r]) exit 1
    }
    for (key in metric) {
        a = value[key,1]; b = value[key,2]; c = value[key,3]
        if (a+0 > b+0) {x = a; a = b; b = x}
        if (b+0 > c+0) {x = b; b = c; c = x}
        if (a+0 > b+0) {x = a; a = b; b = x}
        print 12000,18000,mode,p,tasks,key,value[key,1],value[key,2],value[key,3],a,b,c
    }
}
