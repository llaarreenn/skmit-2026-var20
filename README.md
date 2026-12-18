# Задача Дирихле · MPI + OpenMP

[Все реализации](https://github.com/llaarreenn/skmit-2026-var20/tree/main) · [Исходный код](hybrid/solver_hybrid.cpp) · [Отчёт за этапы 1–3](https://github.com/llaarreenn/skmit-2026-var20/blob/main/report/report.pdf) · [Эксперименты](https://github.com/llaarreenn/skmit-2026-var20/tree/experiments)

Пример для Open MPI.

~~~bash
cd hybrid
make
export OMP_NUM_THREADS=4
mpiexec -np 2 --bind-to none -x OMP_NUM_THREADS ./solver_hybrid 80 80
~~~

Первые два аргумента задают число интервалов по каждой координате. Третьим аргументом можно указать имя CSV-файла для записи решения.
