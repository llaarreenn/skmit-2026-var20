# Сводка по трём независимым запускам каждой версии при одной привязке.
BEGIN { FS=","; split("free 0 8 80", bind, " ") }
function number(x) { return x ~ /^-?[0-9]+([.][0-9]+)?([eE][+-]?[0-9]+)?$/ }
NR==1 { next }
{
    if (NF!=11 || $1!=NR-1 || $2!~/^[123]$/ || $3!~/^(nov|dec)$/ || $4!~/^(free|0|8|80)$/ ||
        $5!~/^(converged_step|exact_residual)$/ || $6!~/^[0-9]+$/ || $7!~/^[0-9]+$/ ||
        !number($8) || !number($9) || !number($10) || !number($11) || $11+0<=0 ||
        seen[$3,$4,$2]++) bad=1
    t[$3,$4,$2]=$11+0
    values=$5 "," $6 "," $7 "," $8 "," $9 "," $10
    if (NR==2) first=values
    if (values!=first) different=1
}
function stats(v,b, x,y,z,u) {
    x=t[v,b,1]; y=t[v,b,2]; z=t[v,b,3]
    if (x>y) {u=x; x=y; y=u}
    if (y>z) {u=y; y=z; z=u}
    if (x>y) {u=x; x=y; y=u}
    med[v,b]=y
    return sprintf("%.9f,%.9f,%.9f",x,y,z)
}
END {
    if (bad || NR!=25) {
        print "Нужны 24 корректных запуска. Проверьте runs.csv" > "/dev/stderr"
        exit 1
    }
    if (different) print "Численные показатели различаются. Сверьте runs.csv" > "/dev/stderr"
    for (i=1; i<=4; ++i) {
        b=bind[i]
        nov[b]=stats("nov",b)
        dec[b]=stats("dec",b)
    }
    print "binding,nov_min_s,nov_median_s,nov_max_s,dec_min_s,dec_median_s,dec_max_s,dec_over_nov,nov_over_free,dec_over_free,nov_over_cpu0,dec_over_cpu0"
    for (i=1; i<=4; ++i) {
        b=bind[i]
        x=med["nov",b]; y=med["dec",b]
        printf "%s,%s,%s,%.8f,%.8f,%.8f,%.8f,%.8f\n",b,nov[b],dec[b],y/x, \
               x/med["nov","free"],y/med["dec","free"],x/med["nov","0"],y/med["dec","0"]
    }
}
