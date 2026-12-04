# IMPLEMENTATION_LOG_SORET — учёт термодиффузии (Soret) в kineticTheoryTransport

База: коммит `c2e9e82` (2026-12-01). Все правки — в рабочем дереве, не
закоммичены.

Формат записи: **файл → место (строка/функция) → что внесено → зачем**.
Строки указаны по состоянию после правок (файлы после `wmake libso`).
Обозначения: `+` добавлено, `~` изменено, `!` — важное ограничение.

Итого: 9 изменённых файлов, 1 новый заголовок, ~1060 строк.

---

## 0. Новые файлы

### 0.1 `mixtures/kineticTheoryMulticomponentMixture/MMCollisionIntegralTables.H` (281 строка)

| место | что |
|---|---|
| `namespace Foam::MMCollisionIntegralTables` | таблицы Monchick–Mason: `delta[8] = {0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5}`, `tstar[39] = {0.0, 0.1, …, 100, 500}`, `astar[312]`, `bstar[312]`, `cstar[312]` (по 39 значений T\* × 8 значений $\delta^*$, построчно, как `astar_table[39*8]` в `MMCollisionInt.cpp` Cantera) |
| `quadInterp(x0, x, y)` | квадратичная интерполяция по трём узлам (аналог `quadInterp` Cantera) |
| `deltaInterp(row, d)` | выбор строки $T^*$ = i+1 и квадратичная интерполяция по 8 столбцам $\delta^*$ |
| `tableValue(table, Tstar, d)` | полная выборка A\*/B\*/C\* по $T^*$ и $\delta^*$; узлы по $T^*$ — 0.1…100 K, вне диапазона — зажим на края |

Зачем: в $D_i^T$ (Dixon–Lewis) входят отношения интегралов столкновений
$A^*$, $B^*$, $C^*$; в `kineticTheoryMulticomponentMixture.C` был только
$\Omega^{(1,1)*}$ для `Djk`.

---

## 1. `mixtures/kineticTheoryMixture/kineticTheoryMixture.H`

| место | что |
|---|---|
| после `#include "typeInfo.H"` (~строка 46) | `+ #include "scalarField.H"` — в сигнатурах появился `scalarField` |
| после `virtual scalar Djk(...) const = 0;` (~строки 81-98) | `+ virtual void DTi(scalarField& dt, const scalarField& y, const scalar p, const scalar T) const = 0;` и `+ virtual scalar DTi(const label i, const scalarField& y, const scalar p, const scalar T) const = 0;` |

Зачем: транспортные модели держат `thermo()` как `fluidMulticomponentThermo`
и не знают тип смеси. Чисто виртуальный интерфейс позволяет вызвать
`dynamicCast<const kineticTheoryMixture>(this->thermo()).DTi(...)` без
шаблонного параметра.

---

## 2. `mixtures/kineticTheoryMulticomponentMixture/kineticTheoryMulticomponentMixture.H`

| место | что |
|---|---|
| private, после `mutable transportMixtureType transportMixture_;` (~строки 150-162) | `+ void pairParams(const label i, const label j, scalar& epsilon, scalar& sigma, scalar& deltastar) const;` |
| public, после объявления `Djk` (~строки 214-236) | `+ void DTi(scalarField& dt, const scalarField& y, const scalar p, const scalar T) const;` и `+ scalar DTi(const label i, const scalarField& y, const scalar p, const scalar T) const;` |

Зачем: `pairParams` — общий расчёт параметров пары (LJ/Штокмайер) для
`Djk` и для $A^*,B^*,C^*$; `DTi` — публичный вход для моделей. `y`
передаётся явно: $D_i^T$ зависит от состава, в отличие от `Djk`.

---

## 3. `mixtures/kineticTheoryMulticomponentMixture/kineticTheoryMulticomponentMixture.C`

| место | что |
|---|---|
| ~строки 27-28 | `+ #include "scalarMatrices.H"` (solve для `scalarSquareMatrix`), `+ #include "MMCollisionIntegralTables.H"` |
| `pairParams()` — строка 226 | `~` код расчёта пары вынесен из `Djk`: $\varepsilon_{kj}=\sqrt{\varepsilon_k\varepsilon_j}$ (Kee 12.36), $\sigma_{kj}=\tfrac12(\sigma_k+\sigma_j)$ (Kee 12.35), приведённый дипольный момент, полярная поправка Штокмайера (Kee 12.37–12.42), оба полярных → $\delta^*=0$. Подготовка к переиспользованию. |
| `Djk()` — ~строки 320-357 | `~` теперь: `pairParams(k,j,epsilonkj,sigmakj,deltastar)`, дальше без изменений — `pSafe`, `TSafe`, `Wkj`, `Tstar`, $\Omega^{(1,1)*}$ (Kee 12.114, коэффициенты `a[6] = {1.0548, 0.15504, 0.55909, 2.1705, 0.093193, 1.5}`), формула `3/16*sqrt(2*NA*(kB*T)^3/(pi*Wkj/1000))/(p*sigma^2*Omega)`. Поведение `Djk` не изменилось. |
| `DTi(dt,y,p,T)` — строки 359-680 | `+` новый метод, порт `MultiTransport::getThermalDiffCoeffs` (Cantera 3.0, Kee 12.126 / Dixon–Lewis) |

### 3.1 Что делает `DTi`

1. `dt.setSize(nsp); dt = 0;` (для `nsp < 2` — возврат).
2. $R_u = 1000\,N_A k_B$ — **важно**: `W()` в OpenFOAM в кг/кмоль, а
   `constant::physicoChemical::NA` — на моль; без множителя 1000 матрица
   получалась в 1000 раз неверной (именно эта ошибка давала $D^T$ в ~15 раз
   больше Cantera).
3. Массовые доли → мольные: $x_i = (y_i/W_i)/\sum_j (y_j/W_j)$.
4. **Активный набор**: `act[n++] = k` для $x_k > 10^{-12}$, иначе в матрице
   остаются нулевые строки и `solve` бросает `Singular Matrix` (в свежей
   CH$_4$/воздушной смеси присутствуют 3–4 вида из 53).
5. На каждый активный вид: `mu(p,T)`, `cinternal = Cp*W/Ru - 2.5`,
   `crot = 0 (atom) / 1 (linear) / 1.5 (non-linear)`, `rotrelax =
   max(1, Zrot(T))`.
6. `Astar/Bstar/Cstar` — `MMCollisionIntegralTables::tableValue` по
   $T^* = \max(T k_B/\varepsilon_{ij}, 10^{-3})$ и $\delta^*$ пары.
7. `bdiff` — матрица $p\,D$ (единицы Pa·m²/s, как `m_bdiff` Cantera):
   диагональ $1.2 R_u T \mu_i A^*_{ii}/W_i$, вне диагонали $p\,D_{jk}(i,j)$.
8. Сборка блочной матрицы $3n\times3n$ (все блоки Dixon–Lewis):
   - $L_{00,00}$: префактор $16T/25$, $L_{ij} = \text{pref}\,x_j(W_j S_i
     + x_i/pD_{ij})$, $S_i = (-\sum_k x_k/pD_{ik})/W_i$, диагональ 0;
   - $L_{00,10}$: префактор $1.6T$, элемент
     $-\text{pref}\,x_i x_j W_i(1.2C^*_{ji}-1)/((W_j+W_i)pD_{ji})$,
     к диагонали блока добавляется сумма;
   - $L_{10,00}$ = транспонирование $L_{00,10}$;
   - $L_{10,10}$: префактор $16T/25$, $5/(3\pi)$ в скобке с
     $c_{rot}/Z_{rot}$; коэффициенты 13.75, 7.5, 6.25, 3, 4;
   - $L_{10,01}$: префактор $32T/(5\pi)$, только для видов с
     $c_{internal}>0.001$; $L_{01,10}$ — транспонирование;
   - $L_{01,01}$: $4T x_i/c_{internal}$ и
     $12 W_i c_{rot}/(5\pi c_{internal} Z_{rot})$, диагональ
     $-\frac{8}{\pi}W_i x_i^2 c_{rot}/(c_{internal}^2 R_u \mu_i Z_{rot})
     - \text{const1}\sum_k x_k/pD_{ik}$; для видов без внутренних степеней
     — единица на диагонали;
   - блоки $L_{00,01}=L_{01,00}=L_{01,00}=0$ (не заполняются).
9. Правая часть: $b[k]=0$, $b[k+n]=x_k$, $b[k+2n]=x_k$ (или 0 при
   отсутствии внутренних мод); `solve(L, a)`.
10. $D_i^T = \frac{1.6}{R_u} W_i x_i a_i$ для активных видов; для
    неактивных остаётся 0.

! Явного «дожатия» $\sum_i D_i^T = 0$ в коде нет: система симметрична и
нулевая сумма получается из самой теории (в замере $\sum D_i^T = -6.6\cdot
10^{-23}$).

| место | что |
|---|---|
| `DTi(i, ...)` — строка 682 | `+` скалярная обёртка: вызывает общую и возвращает `dt[i]` (удобно для тестов/диагностики) |

---

## 4. `thermophysicalTransport/kineticTheoryFickianFourier/kineticTheoryFickianFourier.H`

| место | что |
|---|---|
| private, после `PtrList<volScalarField> Dm_;` (~строки 86-93) | `+ Switch thermalDiffusion_;` и `+ mutable PtrList<volScalarField> DT_;` |
| private (~строки 101-108) | `+ void updateDT() const;` и `+ const PtrList<volScalarField>& DT() const;` (ленивый геттер по образцу `Dm()`) |
| public, перед `q()` (~строки 169-185) | `+` объявления переопределений `j(const volScalarField&)`, `j(const volScalarField&, label)`, `divj(volScalarField&)` |

Зачем: базовая `unityLewisFourier` не переопределяет `j`/`divj` в этой
модели, поэтому Soret-поток нужно добавить здесь.

---

## 5. `thermophysicalTransport/kineticTheoryFickianFourier/kineticTheoryFickianFourier.C`

| место | что |
|---|---|
| `updateDT()` — строки ~171-256 | `+` новый метод: один вызов `mixture.DTi(dt, y, p, T)` на ячейку (сразу все виды) и на каждый граничный фейс; поля `DT_` создаются `IOobject("DT_"+Y[i].name(), time.name(), ..., NO_READ, NO_WRITE, false)`, размерность `dimDynamicViscosity` (= kg/(m·s)) |
| `DT()` — строка 257 | `+` ленивый геттер: если пусто — `updateDT()` |
| конструктор — строка 284 | `~` `+ thermalDiffusion_(false)` |
| `read()` — строка 298 | `~` `thermalDiffusion_ = this->typeDict().template lookupOrDefault<Switch>("thermalDiffusion", false);` и `+ DT_.clear()` |
| `j(Yi)` — строки ~371-395 | `+` при `!thermalDiffusion_` — возврат базовой; иначе базовая минус `fvc::interpolate(DT()[i])*fvc::snGrad(T)/fvc::interpolate(T)` |
| `j(Yi, patchi)` — строки ~400-421 | `+` то же на патче: `- DT()[i].boundaryField()[patchi]*T.boundaryField()[patchi].snGrad()/T.boundaryField()[patchi]` |
| `divj(Yi)` — строки ~424-448 | `+` базовая минус `fvc::div(fvc::interpolate(DT()[i])*fvc::snGrad(T)/fvc::interpolate(T)*T.mesh().magSf())` |
| `predict()` — строка 648 | `+ if (thermalDiffusion_) updateDT();` |
| `topoChange` / `mapMesh` / `distribute` | `+ DT_.clear()` (по аналогии с `Dm_.clear()`) |

Форма потока: $\mathbf{j}_i = -\rho D_{i,m}\nabla Y_i
- D_i^T\frac{\nabla T}{T}$; энергия $q$ и `divq` не менялись — они и так
суммируют $j_i$ (исключая `defaultSpecie`), а $\sum_i D_i^T=0$, поэтому
баланс массы сохраняется.

---

## 6. `thermophysicalTransport/kineticTheoryHirschfelderCurtiss/kineticTheoryHirschfelderCurtiss.H`

| место | что |
|---|---|
| private (~строки 114-121) | `+ Switch thermalDiffusion_;` и `+ mutable PtrList<volScalarField> DT_;` |
| private (~строки 135-143) | `+ void updateDT() const;` и `+ const PtrList<volScalarField>& DT() const;` |

Публичные `j`/`divj` уже объявлены в базовом классе — дополнительных
объявлений нет.

---

## 7. `thermophysicalTransport/kineticTheoryHirschfelderCurtiss/kineticTheoryHirschfelderCurtiss.C`

| место | что |
|---|---|
| `updateDT()` — строки ~233-315 | `+` как в Fickian (один решатель на ячейку/грань, ленивые поля) |
| `DT()` — строка 317 | `+` ленивый геттер |
| конструктор — строка 344 | `~` `+ thermalDiffusion_(false)` |
| `read()` — строка 359 | `~` чтение `thermalDiffusion` из `typeDict()` + `DT_.clear()` |
| `j(Yi)` — строки ~443-482 | `~` результат обёрнут в `tmp<surfaceScalarField> tj(...)`; при `thermalDiffusion_` `+ tj.ref() -= fvc::interpolate(DT()[i])*fvc::snGrad(T)/fvc::interpolate(T);` |
| `j(Yi, patchi)` — строки ~488-511 | `~` аналогично: `tmp<scalarField> tj(...)`, `+ tj.ref() -= DT()[i].boundaryField()[patchi]*T.boundaryField()[patchi].snGrad()/T.boundaryField()[patchi];` |
| `divj(Yi)` — строки ~532-548 | `+` в конце: `tDivj.ref() -= fvc::div(...)` с тем же выражением, что в Fickian |
| `predict()` — строка 689 | `+ if (thermalDiffusion_) updateDT();` после `updateVc()` |
| `topoChange` / `mapMesh` / `distribute` | `+ DT_.clear()` |

! **$V_c$ не трогается.** `updateVc()` считает коррекцию только по
обычному потоку; Soret-часть сама суммируется в ноль, поэтому добавлять её
в $V_c$ нельзя (было бы двойное вычитание).

---

## 8. `thermophysicalTransport/kineticTheoryMaxwellStefanFourier/kineticTheoryMaxwellStefanFourier.H`

| место | что |
|---|---|
| private (~строки 117-124) | `+ Switch thermalDiffusion_;` и `+ mutable PtrList<volScalarField> DT_;` |
| private (~строки 199-206) | `+ void updateDT() const;` и `+ const PtrList<volScalarField>& DT() const;` |

---

## 9. `thermophysicalTransport/kineticTheoryMaxwellStefanFourier/kineticTheoryMaxwellStefanFourier.C`

| место | что |
|---|---|
| `updateDii()` — строки 356-373 | `+` после сборки `jexp_[i]` и до расчёта `Di_`: цикл `forAll(Y,i)` с `if (i != d) jexp_[i] -= fvc::interpolate(DT()[i])*fvc::snGrad(T)/fvc::interpolate(T);` |
| `updateDT()` — строки ~425-510 | `+` как в остальных моделях (один решатель на ячейку/грань) |
| `DT()` — строка 512 | `+` ленивый геттер |
| конструктор — строка 558 | `~` `+ thermalDiffusion_(false),` |
| `read()` — строка 595 | `~` чтение `thermalDiffusion` из `typeDict()` + `DT_.clear()` |
| `predict()` — строка 989 | `+ if (thermalDiffusion_) updateDT();` после `updateDii()` |
| `topoChange` / `mapMesh` / `distribute` | `+ DT_.clear()` |

`j()`/`divj()` менять не пришлось: они уже складывают базовый поток и
`jexp_`, а $j_d = -\sum_{i\ne d} j_i$ закрывает баланс.

---

## 10. `.gitignore`

| место | что |
|---|---|
| конец файла | `+` `# local design notes (not for commit)` и `+ SORET_DESIGN.md` |
| блок `validation/*` | `~` заменён на `validation/**/...` — это правка рабочего дерева до начала Soret-работы (см. §11) |

Если changelog нужно хранить в репозитории, `CHANGELOG-soret.md` в
`.gitignore` не попадает; если это тоже «локальная заметка» — добавьте.

---

## 11. Не мои изменения (были в рабочем дереве до начала работы)

Чтобы diff не путал — эти строки в тех же файлах появились раньше:

- `kineticTheoryFickianFourier.C`, `kineticTheoryHirschfelderCurtiss.C`,
  `updateDm()`: предел чистого вида
  `if (Y[i] > 1 - 1e-6) Dmi[celli] = mixture.Djk(i, i, p, T);`
  (для ячеек и граничных фейсов).
- `kineticTheoryMulticomponentMixture.{H,C}`: удалён `muCached_`
  (и его сбросы в `transportMixture()`).
- `kineticTheoryMaxwellStefanFourier.C`: возврат `Di_` вместо `Dii_` в
  `Di()` и `T().boundaryField()[patchi].snGrad()` в `q(patchi)`.
- `.gitignore`: переписан блок `validation/*` → `validation/**/...`,
  добавлен `refs/`.
- `validation/`: 26 staged-удалений старых плоских файлов (реструктуризация
  каталога, не связана с Soret).

---

## 12. Как включить

```
laminar
{
    model kineticTheoryHirschfelderCurtiss;   // или FickianFourier / MaxwellStefanFourier
    thermalDiffusion yes;                     // по умолчанию no
}
```

Читается из `laminarThermophysicalTransportModel::typeDict()`
(`optionalTypeDict(modelType)`), т.е. допустим и вариант с подсловарём:

```
laminar
{
    kineticTheoryHirschfelderCurtiss
    {
        thermalDiffusion yes;
    }
}
```

---

## 13. Что осталось (не входит в этот diff)

1. Точечная валидация $D_i^T$ против Cantera по нескольким состояниям.
   Проверено одно: 300 K, CH$_4$:0.0951/O$_2$:0.1901/N$_2$:0.7148;
   против `transport_model='multicomponent'` (тот же коэффициент, что у нас):
   CH$_4$ $-1.0785\cdot10^{-7}$ против $-1.0808\cdot10^{-7}$ (0.2 %),
   O$_2$ $+1.0068\cdot10^{-7}$ против $+1.0235\cdot10^{-7}$ (1.6 %),
   N$_2$ $+7.18\cdot10^{-9}$ против $+5.73\cdot10^{-9}$ (25 % на слагаемом,
   которое в ~20 раз меньше по модулю).
2. **Важно для тестов:** сравнение с `transport_model='mixture-averaged'`
   (дефолт Cantera!) даёт «расхождение» до 24 % и смену знака у N$_2$ —
   это другой коэффициент ($D_i^{T,\text{mix}}$), а не ошибка порта.
   Именно на этом смешении моделей и строилось первоначальное подозрение.
   Остаточные 1.6 % на O$_2$ — интерполяция таблиц Monchick–Mason против
   полиномиальных фитов Cantera (`fitCollisionIntegrals`); при желании
   фиты можно портировать.
3. Пламенный тест cantera-vs-of ($S_u$ с Soret и без).
4. `Make/files` не менялся: `MMCollisionIntegralTables.H` — заголовок,
   подключаемый из `.C`.

---

## 14. Пламенный тест cantera-vs-of (Soret on/off)

Кейс: `validation/1D-premixed/kineticTheoryHirschfelderCurtiss`, CH$_4$/air
$\phi=1$, GRI-Mech 3.0, 8000 ячеек (12.5 мкм) на 0.1 м, вход `fixedValue`
$U=0.3809422883$ м/с (это $S_u$ Cantera без Soret).

Cantera (`ref_premixed_1d.py --transport mixture-averaged`, добавлен флаг
`--soret`):

| | без Soret | с Soret | $\Delta$ |
|---|---|---|---|
| $S_u$, м/с | 0.380942 | 0.374315 | $-1.740$ % |
| $T_{max}$, К | 2231.82 | 2230.07 | $-0.08$ % |
| точек сетки | 229 | 233 | |

OpenFOAM, Soret on, `mpirun -np 6`, 571 шаг, `End`, 1490 с, невязки
неразрывности ~1e-14 на шаг:

| | OF без Soret (0.001 с) | OF с Soret (0.001 с) |
|---|---|---|
| положение пика $\dot q$, мм (парабола) | 35.2385 | 35.2463 |
| $T$ в пике $\dot q$, К | 1713.1 | 1701.3 |
| $T$ rms по профилю против Cantera того же режима | 2.94 К | 4.12 К |

Смещение пика $\dot q$ за 1 мс: $+7.78$ мкм; из Cantera
$\Delta S_u=1.74$ % при $U=0.3809$ м/с даёт $+6.63$ мкм. Знак совпадает,
величина на 17 % больше — это меньше одной ячейки (12.5 мкм), т.е. тест
подтверждает знак и порядок эффекта, но не является прецизионным: в самом
OF-прогоне фронт к 0.25 мс уже смещён на +1.6 мкм и дальше почти стоит, так
что $+7.78$ мкм — разница между двумя квазиустановившимися состояниями.

Что это НЕ проверяет: точность $S_u$ при Soret (вход задан фиксированным
$U$, кейс меряет положение фронта, а не скорость). Прецизионная проверка
$S_u$ потребовала бы кейса со свободным входом (как `FreeFlame`) или
измерения скорости по расходу на выходе.

## 15. Пламенный тест H2/air (1D premixed, GRI 3.0)

### Зачем второй кейс

CH4/air при $\phi=1$ даёт в Cantera эффект Соре всего $-1.74\%$ по
скорости; в канале с фиксированным входом это сдвиг фронта $\approx 7$
мкм — меньше шага сетки (12.5 мкм). Для H2/air при $\phi=1$ Cantera даёт
$-8.97\%$, то есть сдвиг $\approx 105$ мкм за 0.5 мс — в 8 раз больше
ячейки. Тот же механизм GRI-Mech 3.0, тот же скелет кейса.

### Cantera-эталон (mixture-averaged, `gri30.yaml`)

`H2:2, O2:1, N2:3.76` ($\phi=1$), $T=300$ K, $p=1$ атм, `FreeFlame(width=0.10)`,
refine 3.0/0.1/0.2, затем 2.0/0.05/0.1; Soret off/on.

| величина | Soret off | Soret on | изменение |
|---|---|---|---|
| $S_u$, м/с | 2.338632 | 2.128700 | $-8.97\%$ |
| $T_{max}$, K | 2381.9 | 2376.5 | $-5.4$ К |
| $x(Q_{max})$, мм | 70.034 | 70.039 | $+0.005$ мм |
| точек | 186 | 195 | |

### OpenFOAM-кейс

`validation/1D-premixed/h2-air/openfoam` (off) и `-soret` (on): 8000 ячеек
на 0.1 м, вход `fixedValue` $U=2.33863159$ м/с (Cantera off), `endTime
0.0005`, `writeInterval 0.000125`, 6 рангов. Ожидаемый сдвиг фронта
$(2.338632-2.128700)\cdot 5\cdot 10^{-4} = 105$ мкм.

Итоги OpenFOAM — в таблице ниже (заполняется по завершении прогонов).

### Итоги OpenFOAM (6 рангов, `endTime 0.0005`, обе задачи дошли до `End`)

Базовый (Soret off): 3240 с процессорного времени, ~2 с/шаг. Soret on:
сопоставимо, шаг ограничен Courant по продуктам сгорания
($\Delta t \approx 3\cdot10^{-7}$ с).

Положение фронта — субсеточные оценщики (пересечение $T=1500$ K на
переднем фронте и парабола вокруг пика $Q_{max}$); `argmax` по ячейкам
шумит на $\pm$ячейку (12.5 мкм).

| величина | Cantera mix | Cantera multi | OpenFOAM (HC + multi $D_i^T$) |
|---|---|---|---|
| $S_L$ off, м/с | 2.3386 | 2.2972 | $\approx 2.40$ (дрейф $+0.06$ м/с) |
| $S_L$ on, м/с | 2.1287 | 2.1097 | $\approx 2.26$ (дрейф $-0.14$ м/с) |
| эффект Soret по $S_L$ | $-8.98\%$ | $-8.16\%$ | $\approx -6\%$ |
| сдвиг фронта за 0.5 мс | 105 мкм | 94 мкм | $+68.8$ мкм ($T{=}1500$), $+73.5$ мкм (пик $Q$) |

Профили (выровнены по пику $Q_{max}$): OF off vs Cantera off — rms
$12.8$ K, сдвиг $-33$ мкм; OF on vs Cantera on — rms $17.9$ K, сдвиг
$+37$ мкм. OF-фронт без Soret стоит на ~$30$ мкм выше по потоку от
Cantera-решения (различие замыкания HC vs mixture-averaged, $\approx1\%$
по $S_L$), поэтому сравнивать надо дифференциал on$-$off.

**Что подтверждено.** Знак и порядок эффекта: Soret смещает фронт вниз по
потоку, OF даёт $\Delta x = +69\ldots74$ мкм против $94\ldots105$ мкм у
Cantera (multi/mix).

**Что расходится.** Амплитуда в OF на $\sim25\%$ меньше; оценки дрейфа
ограничены шумом $\pm12$ мкм (фронт off-кейса колеблется в пределах
ячейки), т.е. $\pm17\%$ по $\Delta S$. Остаток можно объяснить (а)
различием замыканий (HC против строгого multicomponent — OF-база $S_L$
на $4\%$ выше), (б) интерполяцией таблиц $A^*/B^*/C^*$ вместо
полиномиальных фитов Cantera на $T\approx2000$ K. Для разведения этих
причин нужен точечный тест $D_i^T$ при пламенных температурах (не только
при 300 K) — следующий шаг.

### Точечная проверка $D_i^T$ при пламенных температурах (отделяет таблицы от замыкания)

Состояния (T, Y) взяты из решения H2/air на `t=9.41144e-7` (сетка 8000
ячеек, каждая 20-я ячейка, 400 точек, $T=300\ldots2379$ K), Cantera
3.2 `gri30.yaml`, `transport_model='multicomponent'`. Отсутствующие виды
отсечены при $Y<10^{-12}$ — у Cantera нулевые $X$ дают ту же вырожденную
L-матрицу, что и у нас (это и есть причина порога активного набора).

| полоса $T$, K | медиана относительной ошибки |
|---|---|
| 300–600 | 0.3 % |
| 600–1000 | 0.9 % |
| 1500–2000 | 0.2 % |
| 2000–2600 | 0.4 % |

По видам при $T=2379$ K: H2 0.3 %, H 0.1 %, O2 0.9 %, H2O 1.8 %,
N2 0.0 % (макс 2.0 %), OH 9.4 % (малый член, $\sim7\cdot10^{-8}$).

**Вывод.** Таблицы $A^*/B^*/C^*$ и вся L-матрица воспроизводят Cantera с
точностью $\le 2\%$ на всём диапазоне пламени, включая 2000+ K. Значит
25-процентный дефицит амплитуды в пламенном тесте — **не** ошибка
$D_i^T$, а следствие различия замыканий (HC с коррекционной скоростью
против строгого multicomponent) и/или шума оценки положения фронта
($\pm17\%$). Разделить это можно прогоном того же кейса на
`kineticTheoryMaxwellStefanFourier` + Soret: у него база совпадает с
Cantera-multi, и $\Delta S_u$ должен выйти на $\sim8\%$.

Технически дамп сделан временной вставкой в `updateDT()` модели HC
(запись `DT_probe.txt` при `time().writeTime()`), после проверки вставка
удалена.

## 17. Тот же H2/air на `kineticTheoryMaxwellStefanFourier` и на `t6` (16 ядер)

Кейсы `validation/1D-premixed/h2-air/openfoam-ms` (Soret off) и `openfoam-ms-soret`
(Soret on), замыкание Maxwell–Stefan, 8000 ячеек, 0→0.5 мс, 16 рангов (817 с и 907 с).
Сдвиг фронта on−off: **+68.15 µm** ($T=1500$) и **+72.00 µm** (параболический
пик $\dot q$). Против HC: +68.85 / +73.51 µm — **различие 0.7 µm, т.е. замыкание
на амплитуду эффекта не влияет** (гипотеза «дефицит из-за $V_c$» закрыта).

Продление on-кейса до 1.5 мс (16 рангов, 3088 шагов): скорость фронта 10.0 /
11.3 / 17.1 / 11.3 / 15.3 / 13.7 / 11.1 µm за 125 µs — выхода на 23.9 µm/125 µs
(8.16 % Cantera) нет; плато 4–6 %.

Прямое измерение $S_L^{\rm on}$: вход изменён на Cantera-шное $S_u^{\rm on}=2.10970771$,
продолжение 2.5→2.75 мс; фронт сдвинулся на +5.13 µm за 250 µs, т.е.
$S_L^{\rm on}=2.1097-0.021=2.089$ м/с против 2.110 у Cantera (−1 %).
Контрольный off-прогон с входом $S_u^{\rm off}=2.2972204$ оказался
неинформативным: скачок входа возбудил акустику ($\pm50$ µm по фронту), которая
перекрывает ожидаемый сигнал $\pm5$ µm/125 µs.

**Вывод.** На установившемся режиме ($t\gtrsim2.5$ мс) сдвиг $S_L$ от Soret
совпадает с Cantera в пределах шума измерения; измеренные на 0.5 мс 4–6 %
против 8.2 % — переходный процесс: $S_L$ релаксирует за ~мс. Остаточная
неопределённость $\pm7$–$9$ \% обусловлена акустикой (2–4 ячейки) и смещением
базы ($S_L^{\rm off}$ OF на 1.8 % выше Cantera).

### Уроки методики (важно для будущих прогонов)

1. В параллельном рестарте граничные условия берутся из `processor*/<time>/U`,
   а не из `0/` и не из реконструированного `<time>/U`; правка BC без
   `processor*` не действует.
2. Соотношение $dx_f/dt=U_{\rm in}-S_L$ справедливо только в квазиустановившемся
   режиме; на временах $\lesssim1$ мс фронт меряет переходный процесс.
3. Скачок входной скорости на 1–2 % возбуждает акустику на $\pm2$–4 ячейки,
   что маскирует эффекты порядка 1 % — для отношения $\Delta S/S$ нужны прогоны
   на $\ge2$–3 мс или стационарная постановка.

## 18. Валидационный кейс Soret: `validation/1D-premixed/h2-air-soret/`

Пакет самодостаточный: `cantera/h2_ref_multi.py` (FreeFlame, GRI 3.0,
микст/многокомпонентный × Soret off/on), `build_cases.py` (0/ из Cantera-решения),
`run_anchored.sh` (16 рангов), `analyze_anchored.py`, `postprocess.py`,
`results_anchored.json`, README.

**Метод — anchored pair.** В канале с заданным входом измеряется положение
фронта, а не $S_u$: $\mathrm{d}x_f/\mathrm{d}t=U_{\rm in}-S_L$. Если дать обоим
кейсам одинаковый $U_{\rm in}=S_u^{\rm Cantera,off}$, то Soret-факел
($S_L$ на 8 % ниже) уезжает вниз по потоку и за 0.6 мс не устанавливается —
такое «сравнение» даёт $-2.6\%$ вместо $-8\%$ (переходный процесс, не амплитуда).
Поэтому каждый факел якорится своей Cantera-скоростью:
$U_{\rm in}^{\rm off}=2.297220$, $U_{\rm in}^{\rm on}=2.109708$ м/с; оба идут
2.5 мс из своих установившихся состояний, остаточный дрейф даёт $S_L$ каждого,
а $\Delta S=S_L^{\rm off}-S_L^{\rm on}$ — эффект Soret.

**Результат** (16 рангов, 4147 с и 4090 с):

| величина | OpenFOAM | Cantera multicomponent |
|---|---|---|
| $U_{\rm in}$ off/on | 2.297220 / 2.109708 м/с | — |
| дрейф off/on | −0.1206 / −0.1152 м/с | — |
| $S_L$ off/on | 2.418 / 2.225 м/с | 2.2972 / 2.1097 м/с |
| $\Delta S$ | **0.192–0.193 м/с** | **0.1875 м/с** |
| $\Delta S/S_L^{\rm off}$ | **7.95–7.98 %** | **8.16 %** |

Оба оценщика (\(T=1500\) и параболический пик $\dot q$) дают одно и то же:
$7.98$ и $7.95\%$; отношение к Cantera $102$–$103\%$. Абсолютные $S_L$ обоих
OF-факелов на $\approx5\%$ выше Cantera — это общий сдвиг (одинаковые
$+0.12$ м/с), он сокращается в разности; валидируется именно $\Delta S$.
Чувствительность к окну: 0.55 мс → 7.95–7.98 %, 1.2 мс → 8.5 %, т.е.
$\Delta S$ стабильно в пределах $\pm0.5$ п.п.

**Точечная проверка $D_i^T$** (отдельно от пламени): дамп `updateDT()` на 400
состояниях H$_2$/air-пламени (300–2380 K, GRI 3.0) против Cantera
`thermal_diff_coeffs` (multicomponent): медиана 0.3–0.9 %, худшее 1.8 % (H$_2$O)
и 9 % (OH, член $7\cdot10^{-8}$). Сырые данные —
`validation/1D-premixed/h2-air-soret/cantera/results/pointwise_dti_h2.txt`.

**Уроки.**
1. В параллельном рестарте BC читаются из `processor*/<time>/U`.
2. $dx_f/dt=U_{\rm in}-S_L$ — только квазиустановившийся режим; anchored-постановка
   убирает скачок входа и акустику.
3. Общий сдвиг $S_L$ OpenFOAM↔Cantera (~5 %) в разности сокращается: для
   валидации Soret нужен дифференциальный замер, а не абсолютный $S_L$.
