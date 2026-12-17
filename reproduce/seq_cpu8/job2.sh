#!/bin/bash
#BSUB -q short
#BSUB -W 30
#BSUB -x
#BSUB -n 20
#BSUB -m polus-c2-ib.bmc.hpc.cs.msu.ru
#BSUB -R "span[hosts=1]"
#BSUB -J seq8_2
#BSUB -o seq8.%J.out
#BSUB -e seq8.%J.err
exec /bin/bash ./run.sh 2
