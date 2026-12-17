# Один вызов обрабатывает три повтора одной конфигурации.
BEGIN {
    FS = "="; OFS = ","
    mpi = (mode == "cuda" || p > 1)
    gpus = (mode == "cuda" ? p : 0)
}
FNR == 1 { ++run; if (seen[FILENAME]++) bad = 1 }
/^rank=/ { next }
NF == 2 {
    if (($1,run) in value) bad = 1
    value[$1,run] = $2
    if ($1 ~ /_seconds$/ && $1 !~ /^rank_/) metric[$1] = 1
}
END {
    if (bad || run != 3) exit 1
    split("iterations restarts step_norm true_residual J_true init_seconds solve_seconds finish_seconds total_seconds", required, " ")
    for (i in required) metric[required[i]] = 1
    if (k != "conv") metric["attempts"] = 1
    if (mpi) metric["mpi_halo_seconds"] = metric["mpi_allreduce_seconds"] = 1
    if (mode == "cuda") metric["build_seconds"] = 1
    for (r = 1; r <= 3; ++r) {
        if (value["M",r] != m || value["N",r] != n) exit 1
        status = value["status",r]
        if (k == "conv") {
            if (status == "converged_step") {
                if (value["step_norm",r] <= 0 || value["step_norm",r] >= 1e-9) exit 1
            } else if (status != "exact_residual" || value["true_residual",r] != 0) exit 1
        } else if (status != "fixed_steps" || value["iterations",r] != k ||
                   value["attempts",r] != k + value["restarts",r] || value["step_norm",r] <= 0) exit 1

        # Сначала максимум полного времени по рангам внутри одного запуска.
        if (mpi) {
            if (value["processes",r] != p) exit 1
            value["total_seconds",r] = 0
            for (i = 0; i < p; ++i) {
                t = value["rank_" i "_total_seconds",r]
                if (t !~ /^[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/ || t + 0 <= 0) exit 1
                if (t + 0 > value["total_seconds",r] + 0) value["total_seconds",r] = t
            }
        }
        for (key in metric)
            if (value[key,r] !~ /^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/) exit 1
        if (value["solve_seconds",r] <= 0 || value["total_seconds",r] < value["solve_seconds",r]) exit 1
        if (mode == "cuda" && value["build_seconds",r] > value["init_seconds",r]) exit 1
    }
    for (key in metric) {
        a = value[key,1]; b = value[key,2]; c = value[key,3]
        if (a+0 > b+0) {x = a; a = b; b = x}
        if (b+0 > c+0) {x = b; b = c; c = x}
        if (a+0 > b+0) {x = a; a = b; b = x}
        print m,n,mode,version,k,p,threads,gpus,key,value[key,1],value[key,2],value[key,3],a,b,c
    }
}
