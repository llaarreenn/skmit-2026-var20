#!/bin/bash
#BSUB -q short
#BSUB -W 30
#BSUB -x
#BSUB -n 20
#BSUB -m polus-c2-ib.bmc.hpc.cs.msu.ru
#BSUB -R "span[hosts=1]"
#BSUB -J cpu_fixed_seq
#BSUB -o cpu.%J.out
#BSUB -e cpu.%J.err
exec /bin/bash ./run_cpu.sh seq
