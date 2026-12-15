#!/bin/bash
set -e

source /polusfs/setenv/setup.SMPI
export OMPI_CC=gcc
export OMPI_CXX=g++
export OMP_NUM_THREADS=1

cd "$HOME/Larionov_614_var20_stage4_cuda/probe"

echo "=== HOST ==="
hostname
date
echo "LSB_MCPU_HOSTS=$LSB_MCPU_HOSTS"
echo "CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"

echo "=== CPU ==="
lscpu
ppc64_cpu --smt || true

echo "=== GPU ==="
nvidia-smi
nvidia-smi topo -m

echo "=== MPI+CUDA TEST ==="
mpiexec -np 2 --map-by ppr:1:socket \
    --bind-to core --report-bindings ./probe

echo "=== PROFILER TEST ==="
mpiexec -np 1 --bind-to core nvprof ./probe
