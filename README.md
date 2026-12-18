# Задача Дирихле для уравнения Пуассона

**Ларионов Никита Сергеевич** · ВМК МГУ · группа 614  
Суперкомпьютерное моделирование и технологии · Задание № 1 · Вариант 20

[**Полный отчёт с MPI+CUDA**](https://github.com/llaarreenn/skmit-2026-var20/blob/mpi-cuda/report/report.pdf) · [Отчёт за этапы 1–3](report/report.pdf) · [Вычислительные эксперименты](https://github.com/llaarreenn/skmit-2026-var20/tree/experiments)

Методом фиктивных областей задача сведена к системе на прямоугольной сетке. Для решения использован метод сопряжённых градиентов с диагональным предобусловливанием.

## Реализации

| Этап | Ветка | Способ вычислений |
| :---: | :--- | :--- |
| — | [sequential](https://github.com/llaarreenn/skmit-2026-var20/tree/sequential) | Последовательная версия для сравнения времени |
| 1 | [openmp](https://github.com/llaarreenn/skmit-2026-var20/tree/openmp) | OpenMP на одном узле |
| 2 | [mpi](https://github.com/llaarreenn/skmit-2026-var20/tree/mpi) | MPI с обменом граничными значениями |
| 3 | [hybrid](https://github.com/llaarreenn/skmit-2026-var20/tree/hybrid) | MPI между процессами, OpenMP внутри процесса |
| 4 | [mpi-cuda](https://github.com/llaarreenn/skmit-2026-var20/tree/mpi-cuda) | MPI между процессами, CUDA на видеокартах |

## Решение на сетке 800 × 1200

<p align="center">
  <img src="https://raw.githubusercontent.com/llaarreenn/skmit-2026-var20/experiments/figures/seq.png" width="54%" alt="Значения решения в области, последовательная версия">
  <img src="https://raw.githubusercontent.com/llaarreenn/skmit-2026-var20/experiments/figures/hybrid_surface.png" width="40%" alt="Поверхность решения MPI+OpenMP">
</p>

Слева — поле решения последовательной программы. Справа — поверхность, полученная на «Полюсе» при четырёх процессах MPI и восьми потоках OpenMP на процесс. Обе версии выполнили 2822 итерации.
