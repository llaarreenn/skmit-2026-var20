# Аргументы: reference.csv и три исходных журнала одной конфигурации.
BEGIN {
    FS="[,=]"; OFS=","; CONVFMT=OFMT="%.17g"
    metrics="status iterations attempts restarts step_norm true_residual J_true"
    times="init_seconds solve_seconds finish_seconds total_seconds"
    times=times " precondition_seconds rz_seconds direction_seconds apply_seconds pap_seconds"
    times=times " update_seconds energy_seconds restore_seconds final_apply_seconds final_dots_seconds"
    count=split(metrics " " times,key," ")
}
function fail(msg) {
    print mode, FILENAME, msg > "/dev/stderr"
    bad=1
    exit 1
}
NR==FNR {
    if ($1==mode && $2==m && $3==n) {
        if (job || NF!=12) fail("invalid reference")
        job=$4
        for (i=1; i<=7; ++i) ref[key[i]]=$(i+4)
    }
    next
}
FNR==1 {
    if (seen[FILENAME]++) fail("duplicate log")
    ++r
}
{
    if (NF!=2 || ($1,r) in value) fail("invalid field " $1)
    value[$1,r]=$2
}
END {
    if (bad) exit 1
    if (!job || r!=3) fail("need reference and three runs")
    if (mode=="conv") {
        header=metrics " " times
        gsub(/ /,",",header)
        print "mode,M,N,source_job,cpu,repeat," header
        print "mode,M,N,source_job,cpu,metric,r1,r2,r3,min,median,max" >> stats
    }
    for (r=1; r<=3; ++r) {
        if (value["M",r]!=m || value["N",r]!=n) fail("wrong grid r" r)
        if (mode=="conv" && !(("attempts",r) in value)) value["attempts",r]="NA"
        line=mode "," m "," n "," job ",8," r
        for (i=1; i<=count; ++i) {
            k=key[i]; x=value[k,r]
            # Тот же бинарник и порядок операций. Сравниваем все напечатанные разряды.
            if (i<=7 && ("v" x)!=("v" ref[k]))
                fail("r" r " " k " got " x " expected " ref[k])
            if (i>7 && x !~ /^[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/)
                fail("r" r " invalid " k)
            line=line "," x
        }
        if (value["solve_seconds",r]+0<=0 || value["total_seconds",r]+0<value["solve_seconds",r]+0)
            fail("wrong time r" r)
        print line
    }
    for (i=2; i<=count; ++i) {
        k=key[i]
        if (k=="attempts" && mode=="conv") continue
        a=value[k,1]; b=value[k,2]; c=value[k,3]
        if (a+0>b+0) {x=a; a=b; b=x}
        if (b+0>c+0) {x=b; b=c; c=x}
        if (a+0>b+0) {x=a; a=b; b=x}
        print mode,m,n,job,8,k,value[k,1],value[k,2],value[k,3],a,b,c >> stats
    }
}
