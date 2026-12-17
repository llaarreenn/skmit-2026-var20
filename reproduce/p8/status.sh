#!/bin/bash
cd "$(dirname "$0")" || exit 1
date
ids=$(sed -n 's/^Job <\([0-9][0-9]*\)>.*/\1/p' submitted.txt)
if [[ -z $ids ]]; then echo "Нет номеров заданий в submitted.txt"; exit 1; fi
for id in $ids; do
    echo "=== $id ==="
    row=$(bjobs -a "$id" 2>/dev/null)
    if awk -v id="$id" '$1==id {ok=1} END{exit !ok}' <<< "$row"; then
        echo "$row"
    else
        bhist -l "$id" | tail -18
    fi
    d="job_$id"
    if [[ -s "$d/progress.log" ]]; then
        awk '$2=="TRIO" {n++} $2=="OK" && $3~/^profile\// {p++}
            $2=="FAIL" || $2=="SKIP" {print}
            END {print "Готово троек измерений",n+0,"из 16"; if(p)print "Профилей GPU",p,"из 12"}' "$d/progress.log"
        tail -2 "$d/progress.log"
    fi
done
