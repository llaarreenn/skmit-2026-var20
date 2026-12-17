# Три независимых запуска одной конфигурации. Файлы *.out подаются в порядке r1,r2,r3.
BEGIN {
    FS = "="; OFS = ","; CONVFMT = OFMT = "%.17g"
    gpus = (mode == "cuda" ? p : 0)
    num = "^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$"
    # Порядок значений определён в detail.h.
    names = "mpi_init mpi_world_query mpi_cart_create mpi_cart_query mpi_split mpi_local_query mpi_allgather mpi_local_free"
    names = names " mpi_barrier mpi_halo mpi_allreduce mpi_final_allreduce mpi_reduce mpi_comm_free mpi_finalize build final_local"
    count = split(names, tag, " ")
    split("iterations restarts step_norm true_residual J_true init_seconds solve_seconds finish_seconds total_seconds", core, " ")
    for (i in core) metric[core[i]] = 1
    if (k != "conv") metric["attempts"] = 1
}
function fail(s) {print "Invalid " FILENAME " " s > "/dev/stderr"; bad=1; exit 1}
function maximum(key, x) {
    metric[key] = 1
    if (!((key,r) in peak) || x+0 > peak[key,r]+0) peak[key,r] = x
}
FNR == 1 {++r; if (seen[FILENAME]++) fail("duplicate log")}
/^rank=/ {
    split($0,w,/ +/); split(w[1],id,"="); split(w[5],bus,"=")
    if (!gpus || id[2] !~ /^[0-9]+$/ || id[2]>=p || bus[2]=="" ||
        device[r,id[2]]++ || pci[r,bus[2]]++) fail("GPU mapping")
    next
}
/^p8 / {
    if (split($0,raw,/ +/) != count+2 || raw[2] !~ /^[0-9]+$/ || raw[2]>=p || logged[r,raw[2]]++) fail("rank")
    service=0
    for (i=1;i<=count;++i) {
        v=raw[i+2]
        if (v !~ num || v<0) fail(tag[i])
        if (!gpus && i>=5 && i<=8) continue
        maximum(tag[i] "_seconds",v)
        if (i<=15 && i!=10 && i!=11) service += v
    }
    # Складываем интервалы одного процесса до максимума по процессам.
    inside=raw[12]+raw[13]
    maximum("mpi_pcg_seconds",inside)
    maximum("mpi_outside_pcg_seconds",service)
    maximum("mpi_all_calls_seconds",service+inside)
    next
}
NF==2 {
    if (($1,r) in data) fail("duplicate " $1)
    data[$1,r]=$2
    if ($1 ~ /_seconds$/ && $1 !~ /^rank_/) metric[$1]=1
    next
}
NF {fail("unrecognized line")}
END {
    if (bad) exit 1
    if (r != 3) fail("three runs required")
    for (r=1;r<=3;++r) {
        if (data["M",r]!=m || data["N",r]!=n || data["processes",r]!=p) fail("dimensions")
        status=data["status",r]
        if (k=="conv") {
            if (status=="converged" || status=="converged_step") {
                if (!(data["step_norm",r]>0 && data["step_norm",r]<1e-9) &&
                    !(status=="converged" && data["true_residual",r]==0)) fail("convergence")
            } else if (status!="exact_residual" || data["true_residual",r]!=0) fail("status")
        } else if (status!="fixed_steps" || data["iterations",r]!=k ||
                   data["attempts",r]!=k+data["restarts",r] || data["step_norm",r]<=0) fail("fixed steps")
        total=0
        for (i=0;i<p;++i) {
            if (!logged[r,i] || (gpus && !device[r,i])) fail("missing rank")
            t=data["rank_" i "_total_seconds",r]
            if (t !~ num || t+0<=0) fail("rank time")
            if (t+0>total+0) total=t
        }
        data["total_seconds",r]=total
        for (key in metric) {
            if ((key,r) in peak) {
                if ((key,r) in data && data[key,r]+0 != peak[key,r]+0) fail("MPI_MAX " key)
                data[key,r]=peak[key,r]
            }
            if (data[key,r] !~ num) fail(key)
        }
        if (data["solve_seconds",r]<=0 || total<data["solve_seconds",r]) fail("solve time")
    }
    for (key in metric) {
        a=data[key,1]; b=data[key,2]; c=data[key,3]
        if (a+0>b+0) {x=a; a=b; b=x}
        if (b+0>c+0) {x=b; b=c; c=x}
        if (a+0>b+0) {x=a; a=b; b=x}
        print m,n,mode,version,k,p,threads,gpus,key,data[key,1],data[key,2],data[key,3],a,b,c
    }
}
