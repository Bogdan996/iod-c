# iod-c

**Методы начального определения орбиты (IOD) только по углам на языке C.**

Маленькая автономная библиотека на C99, реализующая методы начального
определения орбиты только по измерениям азимута и угла места (Az/El):
классическую группу A (Гаусс, Гудинг, Лаплас, Эскобал/Double-R, Circular),
методы на N наблюдений (FG-Series, MultiLaplace, Допустимые области,
Систематический диапазон, KI-Link-2) и несколько расширенных методов IOD
(Baker-Jacoby, Der-Gauss, Gooding-N, Mossotti). Также Included минимальный
слой поддержки: векторная / 3×3 / 6×6 линейная алгебра, распространение по
универсальной переменной Кеплера, топоцентрическая геометрия Az/El.

В библиотеке **только методы IOD**. Уточнение орбиты (OD), которое не
является IOD — Batch Least Squares, EKF, UKF, фильтр Калмана, коррекция
конечными разностями и модель шума фазированной антенной решётки —
умышленно исключены (см. исходный проект `monte_iod` и
`docs/Methods_Verification.md`).

---

## Что включено

| Файл | Метод | Наблюдений |
|------|-------|------------|
| `src/gauss.c` | Гаусс (классический angles-only IOD) | 3 |
| `src/gooding.c` | Гудинг | 3 |
| `src/laplace.c` | Лаплас | 3 |
| `src/escobal.c` | Эскобал / Double-R | 3 |
| `src/doubleR.c` | Double-R Wallado (устойчивый вариант) | 3 |
| `src/circular.c` | Гипотеза круговой орбиты (e ≈ 0) | 3 |
| `src/fg_series.c` | FG-Series (f/g 5-го порядка) | N |
| `src/multilaplace.c` | MultiLaplace (полином 8-го порядка) | N |
| `src/admissible.c` | Допустимые области | N |
| `src/sysrange.c` | Систематический диапазон (rho, rhodot) | N |
| `src/ki_link2.c` | KI-Link-2 | N |
| `src/baker_jacoby.c` | Baker-Jacoby (расширенный) | 4 |
| `src/der_gauss.c` | Der-Gauss + Der-Gauss_4 | 3 / 4 |
| `src/gooding_n.c` | Gooding-N | N |
| `src/mossotti.c` | Mossotti (топоцентрический) | 4 |
| `src/iodx.c` | Общие хелперы для расширенных IOD | — |
| `src/linalg.c`, `src/kepler.c`, `src/coords.c` | Слой поддержки | — |

Все методы имеют единый C API, объявленный в `include/iod.h`:

```c
iod_status_t iod_<name>(const azel_t obs[], const vec3_t site[],
                        double mu, orbit_state_t* result);
```

`iod_status_t` возвращает `IOD_SUCCESS (0)` при успехе или отрицательный
код ошибки (`IOD_ERR_SINGULAR_MATRIX`, `IOD_ERR_NEGATIVE_RANGE`,
`IOD_ERR_ITERATIONS` и т. д.).

---

## Сборка

### С GNU make

```bash
make            # статическая библиотека build/libiod.a + тесты
make dll        # разделяемая библиотека build/libiod.dll (Windows) / libiod.so (Unix)
make run-tests  # собрать и запустить все тесты из tests/
make clean
```

### Без `make` (прямой gcc)

```bash
# разделяемая библиотека (Windows/MinGW)
gcc -O2 -Iinclude -std=c99 -shared src\*.c -o build\libiod.dll -lm

# статическая библиотека
gcc -O2 -Iinclude -std=c99 -c src\*.c
ar rcs build\libiod.a build\*.o
```

Требуются только компилятор C99 и математическая библиотека (`-lm`).
Внешних зависимостей нет.

---

## Пример использования (C)

```c
#include "iod.h"
#include <stdio.h>

int main(void) {
    /* 3 измерения только по углам: (timestamp_s, azimuth_rad, elevation_rad) */
    azel_t obs[3] = {
        {  0.0,  45.0 * IOD_DEG2RAD, 25.0 * IOD_DEG2RAD},
        {120.0,  47.5 * IOD_DEG2RAD, 32.0 * IOD_DEG2RAD},
        {240.0,  50.0 * IOD_DEG2RAD, 30.0 * IOD_DEG2RAD},
    };
    /* Позиции станции в ECI в три эпокхи (км). */
    vec3_t site[3] = {
        {4200.0, 2500.0, 4600.0},
        {4195.0, 2508.0, 4603.0},
        {4190.0, 2516.0, 4606.0},
    };

    orbit_state_t state;
    iod_status_t rc = iod_doubleR(obs, site, IOD_MU_EARTH, &state);
    if (rc != IOD_SUCCESS) {
        printf("IOD failed: %s\n", iod_status_string(rc));
        return 1;
    }

    printf("r = (%.2f, %.2f, %.2f) km\n",
           state.position.x, state.position.y, state.position.z);
    printf("v = (%.4f, %.4f, %.4f) km/s\n",
           state.velocity.x, state.velocity.y, state.velocity.z);
    return 0;
}
```

Компиляция и линковка:

```bash
gcc -O2 -Iinclude example.c build\libiod.dll -o example -lm
```

---

## Тестирование

Два набора тестов:

* `tests/test_all.c` — дымовый тест сборки: проверяет Гаусса, Гудинга, Лапласа
  и Эскобала на синтетических измерениях (компилируется и линкуется с
  библиотекой, что подтверждает работу публичного API).
* `tests/test_realistic_ctypes.py` — функциональный тест из Python через
  `ctypes`. Генерирует физически консистентные двухтелевые измерения Кеплера
  (пролёт LEO на высоте ~500 км над Москвой, 7 наблюдений на дуге 720 с) и
  проверяет, восстанавливает ли каждый метод IOD состояние спутника в
  средней эпокхе.

Запуск функционального теста:

```bash
python tests/test_realistic_ctypes.py
```

### Результаты теста (репрезентативный прогон, допуск 100 км)

| Метод | Результат | Ошибка позиции |
|-------|-----------|----------------|
| `iod_doubleR` | PASS | 0.00 км |
| `iod_circular` | PASS | 4.36 км |
| `iod_multilaplace` | PASS | 7.39 км |
| `iod_gauss` | PASS | 0.01 км |
| `iod_gooding` | PASS | 0.01 км |
| `iod_laplace` | PASS | 0.01 км |
| `iod_escobal` | PASS | 0.01 км |
| `iod_escobal_true` | PASS | 0.01 км |
| `iod_der_gauss` | FAIL | 584.89 км |
| `iod_fg_series` | FAIL | 13530.68 км |
| `iod_admissible` | FAIL | не сошёлся |
| `iod_sysrange` | FAIL | 1599.35 км |
| `iod_ki_link2` | FAIL | нет вещественного решения |
| `iod_baker_jacoby` | FAIL | 912.74 км |
| `iod_der_gauss_4` | FAIL | 1036.31 км |
| `iod_mossotti` | FAIL | вырожденная матрица |

**8 из 16 методов восстанавливают орбиту в пределах допуска 100 км на
данной тестовой дуге.**

---

## Важно: сходимость методов

Это набор исследовательских реализаций angles-only IOD. Не каждый метод
сходится на любой дуге:

* **Методы класса Гаусса** (`iod_gauss`, `iod_gooding`, `iod_escobal`,
  `iod_laplace`) определяют средний радиус `r2` из условия согласованности
  `F(r2) = |R2 + rho2(r2)·L2| − r2 = 0`. Классическая итерация с фиксированной
  точкой `r2 ← |R2 + rho2(r2)·L2|` является расширяющим отображением и может
  расходиться; здесь корень ищется устойчивым решателем «скан за сменой знака +
  бисекция» (`iodx_gauss_solve_r2` в `src/iodx.c`), который надёжно сходится на
  физически корректных дугах. Порядок коэффициентов Лагранжа `f`/`g`, используемый
  решателем, должен совпадать с порядком формул вывода метода (4-й порядок для
  семейства Escobal/Double-R) — смешение порядков даёт несогласованный и менее
  точный результат. На идеальных дугах Keplerовой (двух тел) задачи семейство 4-го порядка
  сходится до ~0.01 км.
* `iod_doubleR` (устойчивый вариант Double-R на базе Гиббса / Гаррика-Гиббса и
  золотого сечения) сошёлся точно на тестовой дуге.
* `iod_circular` точен, когда истинная орбита близка к круговой.
* `iod_multilaplace` устойчив на тестовой дуге с N наблюдениями.
* Расширенные/специализированные методы (`iod_der_gauss`, `iod_fg_series`,
  `iod_admissible`, `iod_sysrange`, `iod_ki_link2`, `iod_baker_jacoby`,
  `iod_der_gauss_4`, `iod_mossotti`) чувствительнее к геометрии и не
  восстанавливают орбиту на этой короткой тестовой дуге; они рассчитаны на
  другие классы орбит и геометрии сенсора (см. `docs/Methods_Verification.md`).

Перед использованием метода в production проверьте сходимость на
репрезентативной дуге для вашего класса орбит и геометрии сенсора, а также
проверяйте возвращаемый `iod_status_t`. Все методы проверяют физическую
правдоподобие (положительная дистанция, положительная большая полуось,
эксцентриситет < 1).

---

## Справочник API

Полные объявления — в `include/iod.h`. Основные типы:

* `azel_t` — одно измерение: `timestamp`, `azimuth` (рад), `elevation` (рад).
* `vec3_t` — вектор из 3 компонент `(x, y, z)`.
* `orbit_state_t` — `position`, `velocity` (км / км/с), `epoch`.
* `keplerian_t` — классические орбитальные элементы.
* `iod_status_t` — код возврата; `IOD_SUCCESS == 0`.

Константы: `IOD_MU_EARTH` (398600.4418 км³/с²), `IOD_EARTH_RADIUS`
(6378.137 км), `IOD_DEG2RAD`, `IOD_RAD2DEG`.

---

## Отношение к исходному проекту

Библиотека выделена из каталога `clib/` проекта `monte_iod` (Монте-Карло
начальное определение орбиты только по углам). Перенесены только методы
angles-only IOD и их слой поддержки; не-IOD код уточнения орбиты
(BLS / EKF / UKF / Калман / конечные разности / шум) оставлен позади.

---

## Лицензия

MIT — см. `LICENSE`.
