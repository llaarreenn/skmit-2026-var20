# Задача Дирихле · OpenMP

[Все реализации](https://github.com/llaarreenn/skmit-2026-var20/tree/main) · [Исходный код](openmp/solver_omp.cpp) · [Отчёт за этапы 1–3](https://github.com/llaarreenn/skmit-2026-var20/blob/main/report/report.pdf) · [Эксперименты](https://github.com/llaarreenn/skmit-2026-var20/tree/experiments)

Для сборки нужен GCC с поддержкой OpenMP.

~~~bash
cd openmp
make
OMP_NUM_THREADS=4 ./solver_omp 80 80
~~~

Первые два аргумента задают число интервалов по каждой координате. Третьим аргументом можно указать имя CSV-файла для записи решения.
