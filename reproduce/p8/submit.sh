#!/bin/bash
set -eo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
if [[ -e submitted.txt || -e .sending ]]; then
    echo "Подача уже выполнялась. Повтор отменён, проверьте bjobs -a."
    if [[ -f submitted.txt ]]; then cat submitted.txt; fi
    exit 1
fi
command -v bsub >/dev/null || { echo "Выполняйте на Polus в оболочке с LSF"; exit 1; }
sha256sum -c --quiet SHA256SUMS
for f in run_cpu.sh run_gpu.sh series.sh; do bash -n "$f"; done
mkdir .sending
for kind in gpu cpu; do
    echo "$kind"
    bsub < "run_${kind}.sh" | tee -a submitted.txt
done
bash status.sh
