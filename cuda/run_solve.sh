#!/bin/bash
#BSUB -q short
#BSUB -x
#BSUB -n 2
#BSUB -m "polus-c2-ib.bmc.hpc.cs.msu.ru polus-c3-ib.bmc.hpc.cs.msu.ru polus-c4-ib.bmc.hpc.cs.msu.ru"
#BSUB -R "span[hosts=1]"
#BSUB -gpu "num=2:mode=shared"
#BSUB -W 5
#BSUB -J cuda_solve
#BSUB -o solve.%J.out
#BSUB -e solve.%J.err
set -e

source /polusfs/setenv/setup.SMPI
export OMPI_CC=gcc
export OMPI_CXX=g++
export OMP_NUM_THREADS=1

hostname
echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
ppc64_cpu --smt || true
nvidia-smi -L

program=./build/solver_cuda_sm_60
sha256sum solver_cuda.cu Makefile run_solve.sh "$program"

echo "=== 80x80, 1 GPU ==="
mpiexec -np 1 --bind-to core --report-bindings "$program" 80 80 --solve 80x80_p1.csv

echo "=== 80x80, 2 GPU, rows ==="
mpiexec -np 2 --map-by ppr:1:socket \
    --bind-to core --report-bindings "$program" 80 80 --solve 80x80_p2.csv

echo "=== 80x40, 2 GPU, columns ==="
mpiexec -np 2 --map-by ppr:1:socket \
    --bind-to core --report-bindings "$program" 80 40 --solve 80x40_p2.csv
