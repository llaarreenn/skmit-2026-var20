#!/bin/bash
# Запуск на Polus после завершения обоих заданий.
set -eo pipefail
cd "$(dirname "$0")"
mapfile -t ids < <(sed -n 's/^Job <\([0-9][0-9]*\)>.*/\1/p' submitted.txt)
(( ${#ids[@]}==2 )) || { echo 'Проверьте submitted.txt'; exit 1; }
names=(submitted.txt SHA256SUMS)
i=0
for kind in gpu cpu; do
    id=${ids[$i]}
    [[ -s $kind.$id.out && -e $kind.$id.err ]] || { echo "Сначала дождитесь журналов LSF для $id"; exit 1; }
    names+=("$kind.$id.out" "$kind.$id.err")
    if [[ -d job_$id ]]; then names+=("job_$id"); fi
    i=$((i+1))
done
tar -czf "p8_${ids[0]}_${ids[1]}.tar.gz" "${names[@]}"
ls -lh "p8_${ids[0]}_${ids[1]}.tar.gz"
