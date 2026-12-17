# Берём из журнала только общие показатели двух Seq и MPI+CUDA.
BEGIN { FS = "=" }
function number(s) { return s ~ /^-?[0-9]+([.][0-9]+)?([eE][+-]?[0-9]+)?$/ }
/^(M|N|processes|status|iterations|restarts|step_norm|true_residual|J_true|solve_seconds)=/ {
    if (NF != 2 || $1 in a) bad = 1
    a[$1] = $2
}
END {
    if (bad || a["M"] != m || a["N"] != n || (p && a["processes"] != p) ||
        a["status"] !~ /^(converged_step|exact_residual)$/ ||
        a["iterations"] !~ /^[0-9]+$/ || a["restarts"] !~ /^[0-9]+$/ ||
        !number(a["step_norm"]) || !number(a["true_residual"]) ||
        !number(a["J_true"]) || !number(a["solve_seconds"]) || a["solve_seconds"]+0 <= 0) {
        print "Проверьте журнал " FILENAME > "/dev/stderr"
        exit 1
    }
    print m "," n "," label "," a["status"] "," a["iterations"] "," a["restarts"] "," \
          a["step_norm"] "," a["true_residual"] "," a["J_true"] "," a["solve_seconds"]
}
