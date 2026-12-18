# Задача Дирихле · MPI + CUDA

[Все реализации](https://github.com/llaarreenn/skmit-2026-var20/tree/main) · [Исходный код](cuda/solver_cuda_conv.cu) · [Отчёт за этапы 1–4](report/report.pdf) · [Эксперименты](https://github.com/llaarreenn/skmit-2026-var20/tree/experiments)

Пример для Open MPI и двух Tesla P100 на «Полюсе». На каждую карту приходится один процесс.

~~~bash
cd cuda
make ARCH=sm_60
mpiexec -np 2 --map-by ppr:1:socket --bind-to core ./solver_cuda_sm_60 80 80
~~~

Первые два аргумента задают число интервалов по каждой координате. Третьим аргументом можно указать имя CSV-файла для записи решения.
