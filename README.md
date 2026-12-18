# Задача Дирихле · MPI

[Все реализации](https://github.com/llaarreenn/skmit-2026-var20/tree/main) · [Исходный код](mpi/solver_mpi.cpp) · [Отчёт за этапы 1–3](https://github.com/llaarreenn/skmit-2026-var20/blob/main/report/report.pdf) · [Эксперименты](https://github.com/llaarreenn/skmit-2026-var20/tree/experiments)

Пример для Open MPI.

~~~bash
cd mpi
make
mpiexec -np 2 ./solver_mpi 80 80
~~~

Первые два аргумента задают число интервалов по каждой координате. Третьим аргументом можно указать имя CSV-файла для записи решения.
