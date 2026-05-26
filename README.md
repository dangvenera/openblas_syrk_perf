# OpenBLAS SYRK performance lab

Проект для лабораторной работы: реализация функционала `syrk` из BLAS Level 3 и тестирование производительности по сравнению с OpenBLAS.

## Что реализовано

- Собственная реализация `my_cblas_ssyrk` для `float`.
- Собственная реализация `my_cblas_dsyrk` для `double`.
- Поддержка `CblasRowMajor` и `CblasColMajor`.
- Поддержка `CblasUpper` и `CblasLower`.
- Поддержка `CblasNoTrans` и `CblasTrans`.
- Поддержка коэффициентов `alpha` и `beta`.
- Функциональные тесты сравнивают результат собственной реализации с OpenBLAS.
- Тесты производительности запускают свою реализацию и OpenBLAS 10 раз, без учета времени создания входных массивов.
- Скрипт производительности запускается для 1, 2, 4, 8 и 16 потоков через `OPENBLAS_NUM_THREADS`.

## Установка зависимостей

```bash
sudo apt update
sudo apt install -y git build-essential gfortran make python3
```

## Сборка OpenBLAS

```bash
cd ~
git clone https://github.com/OpenMathLib/OpenBLAS.git
cd OpenBLAS
make -j4
make PREFIX=$HOME/openblas install
```

## Сборка и функциональные тесты

```bash
cd ~/openblas_syrk_perf
export LD_LIBRARY_PATH=$HOME/openblas/lib:$LD_LIBRARY_PATH
make OPENBLAS_PREFIX=$HOME/openblas clean
make OPENBLAS_PREFIX=$HOME/openblas test
```

## Тесты производительности

Быстрый тест:

```bash
export LD_LIBRARY_PATH=$HOME/openblas/lib:$LD_LIBRARY_PATH
N=1200 K=1200 RUNS=10 make OPENBLAS_PREFIX=$HOME/openblas perf
```

Для зачета размер `N` и `K` нужно подобрать так, чтобы тест на конкретном компьютере выполнялся не менее 1 минуты. Например:

```bash
N=1800 K=1800 RUNS=10 make OPENBLAS_PREFIX=$HOME/openblas perf
```

Сводка по среднему геометрическому:

```bash
python3 scripts/summarize_perf.py build/performance_results.csv
```

## GitHub

```bash
git init
git branch -M main
git add .
git commit -m "Add SYRK implementation and performance tests"
git remote add origin https://github.com/USERNAME/openblas_syrk_perf.git
git push -u origin main
```
