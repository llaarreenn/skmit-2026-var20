# Метод фиктивных областей · Вариант 20

Ларионов Никита Сергеевич, группа 614, ВМК МГУ<br>
СКМиТ, задание № 1

[**Итоговый отчёт (PDF)**](https://github.com/llaarreenn/skmit-2026-var20/blob/mpi-cuda/report/report.pdf) · [Отчёт за этапы 1–3 (PDF)](report/report.pdf)

## Решение на сетке 800 × 1200

<p align="center">
  <img src="https://raw.githubusercontent.com/llaarreenn/skmit-2026-var20/experiments/figures/seq.png" width="54%" alt="Значения решения в области, последовательная версия">
  <img src="https://raw.githubusercontent.com/llaarreenn/skmit-2026-var20/experiments/figures/hybrid_surface.png" width="40%" alt="Поверхность решения MPI+OpenMP">
</p>

Слева — поле решения последовательной программы. Справа — результат MPI + OpenMP на «Полюсе» при четырёх процессах и восьми потоках на процесс.

Для задачи Дирихле в криволинейной области построена разностная схема на прямоугольной сетке. Полученная система решается методом сопряжённых градиентов с диагональным предобусловливанием.

## Исходный код

- [Последовательная версия](https://github.com/llaarreenn/skmit-2026-var20/tree/sequential)
- [OpenMP](https://github.com/llaarreenn/skmit-2026-var20/tree/openmp)
- [MPI](https://github.com/llaarreenn/skmit-2026-var20/tree/mpi)
- [MPI + OpenMP](https://github.com/llaarreenn/skmit-2026-var20/tree/hybrid)
- [MPI + CUDA](https://github.com/llaarreenn/skmit-2026-var20/tree/mpi-cuda)

[Версии с таймерами и сценарии экспериментов](https://github.com/llaarreenn/skmit-2026-var20/tree/experiments)
