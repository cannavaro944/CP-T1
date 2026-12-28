# Guia de Estudo e Preparação para Defesa Oral — WA1 (Computação Paralela)

**Projeto:** Simulação de Dinâmica Molecular (*Molecular Dynamics — MD*, gás real de Árgon)  
**Grupo:** `pg65436_pg65412` (Pedro Lindo e Gonçalo Silva)  
**Plataforma:** Supercomputador Deucalion — nós ARM (Fujitsu A64FX, 48 cores), `GCC/15.2.0`  
**Nota WA1:** `1,15 / 2,00` (`Texe = 1,25 s` → 40% [peso 30%]; `Sol+Rel` → 65% [peso 70%])

---

## 1. O Problema e o Código Base (Antes de otimizar)

### 1.1. O que simula o programa
O código (adaptado de *FoleyLab/MolecularDynamics*) simula a evolução temporal de um gás real monoatómico — no nosso caso **Árgon (`Ar`)** — dentro de uma caixa cúbica de aresta $L$, usando três pilares físicos/numéricos:
1. **Potencial de Lennard-Jones** (em unidades naturais $\sigma = 1$, $\varepsilon = 1$, $m = 1$, $k_B = 1$):
   $$V(r_{ij}) = 4\varepsilon \left[\left(\frac{\sigma}{r_{ij}}\right)^{12} - \left(\frac{\sigma}{r_{ij}}\right)^6\right]$$
   A força entre o átomo $i$ e o átomo $j$ deriva de $\mathbf{F}_{ij} = -\nabla V(r_{ij})$, resultando no fator escalar $f_{ij} = 24\,(2r_{ij}^{-14} - r_{ij}^{-8})$ multiplicado pelo vetor distância $\mathbf{r}_i - \mathbf{r}_j$. Como $m = 1$, $\mathbf{a}_i = \mathbf{F}_i$.
2. **Integração numérica *Velocity Verlet*:** avança posições e velocidades em passos discretos $\Delta t$:
   $$\mathbf{r}(t+\Delta t) = \mathbf{r}(t) + \mathbf{v}(t)\Delta t + \tfrac{1}{2}\mathbf{a}(t)\Delta t^2$$
   $$\mathbf{v}(t+\tfrac{\Delta t}{2}) = \mathbf{v}(t) + \tfrac{1}{2}\mathbf{a}(t)\Delta t \;\longrightarrow\; \text{recalcula } \mathbf{a}(t+\Delta t) \;\longrightarrow\; \mathbf{v}(t+\Delta t) = \mathbf{v}(t+\tfrac{\Delta t}{2}) + \tfrac{1}{2}\mathbf{a}(t+\Delta t)\Delta t$$
3. **Condições de fronteira de paredes elásticas:** sempre que uma coordenada sai de $[0, L)$ ($r < 0$ ou $r \ge L$), a componente correspondente da velocidade inverte o sinal ($v \leftarrow -v$). A variação de momento linear $2m|v|/\Delta t$ acumula em `psum`, dando a pressão instantânea pela Teoria Cinética: $P = \text{psum} / (6L^2)$.

**Parâmetros definidos em `inputdata.txt` e no código:**
- `cp` → prefixo dos ficheiros de saída (`cp_traj.xyz`, `cp_output.txt`, `cp_average.txt`).
- `Ar` → seleciona os fatores de conversão SI para Árgon (Barker, Fisher & Watts, 1971: `VolFac`, `PressFac`, `TempFac`, `timefac`), $\Delta t = 0{,}5\times 10^{-14} / \text{timefac}$ (5 fs em SI) e `NumTime = 200` (o ciclo `for (i = 0; i < NumTime + 1; i++)` executa **201 passos temporais**).
- `100` → temperatura inicial $T_{\text{init}} = 100\text{ K}$ (convertida para unidades naturais dividindo por `TempFac`).
- `35000` → densidade numérica $\rho = 35\,000\text{ mol/m}^3$ (próxima da densidade do árgon líquido, daí o sistema estar longe do gás ideal).
- `N = 5000` partículas (fixo em `src/MD.cpp`, `MAXPART = 5001`).

### 1.2. Mapa de chamadas e dependências de dados
```text
main()
 ├─ Lê inputdata.txt, calcula Vol, L = Vol^(1/3), dt, abre cp_traj.xyz / cp_output.txt / cp_average.txt
 ├─ initialize()                      [1×, sequencial, O(N)]
 │   ├─ Coloca N partículas numa rede cúbica simples
 │   └─ initializeVelocities()        [chama gaussdist() 3N vezes → usa rand() + estado static]
 ├─ computeAccelerations()            [1× antes do ciclo temporal, O(N²)]
 └─ for (i = 0; i < 201; i++)         [SEQUENCIAL — dependência entre iterações t → t+1]
     ├─ VelocityVerlet(dt, i+1, tfp)
     │   ├─ 1.º meio-passo: r(t+Δt) e v(t+Δt/2)            [O(N) — paralelo em i]
     │   ├─ computeAccelerations()                         [O(N²) — paralelo em i]
     │   └─ 2.º meio-passo: v(t+Δt) + paredes + psum       [O(N) — paralelo em i com redução]
     ├─ MeanSquaredVelocity()                              [O(N) — paralelo em i com redução]
     ├─ Kinetic()                                          [O(N) — paralelo em i com redução]
     ├─ Potential()                                        [O(N²) no original → O(1) após fusão]
     └─ Cálculo de Temp, gc, Z, Tavg, Pavg + fprintf(ofp)  [O(1) — sequencial]
```

**Porque é que o ciclo temporal externo (`i = 0..200`) é obrigatoriamente sequencial?**  
Existe uma **dependência verdadeira (*loop-carried true dependency* / RAW)** entre passos consecutivos: as posições $\mathbf{r}^{(t+1)}$ dependem de $\mathbf{r}^{(t)}, \mathbf{v}^{(t)}, \mathbf{a}^{(t)}$; as forças $\mathbf{a}^{(t+1)}$ dependem de **todas** as posições $\mathbf{r}^{(t+1)}$; e as velocidades $\mathbf{v}^{(t+1)}$ dependem de $\mathbf{a}^{(t+1)}$. Não é possível calcular o instante $t+1$ antes de terminar o instante $t$.  
Por isso, o **paralelismo de dados (*data parallelism*)** está nos ciclos internos sobre as $N = 5000$ partículas (e nos $O(N^2)$ pares de interações) executados dentro de cada passo temporal.

### 1.3. Profiling inicial (`N = 200`, `perf record`) e causas dos hotspots
Seguindo a nota de rodapé do enunciado (`WA1_26-27.pdf`), o profiling inicial da versão sequencial original foi feito no Deucalion (`GCC/15.2.0`, `perf record`) com `N = 200`:
- **`Potential()` — 65,4% do tempo:** na versão original, percorria uma matriz completa $N \times N$ (`i = 0..N-1`, `j = 0..N-1`, `if (j != i)`), calculava `r2` num ciclo `k = 0..2` e, para cada par, chamava **`sqrt(r2)`**, uma divisão `sigma/rnorm`, **`pow(quot, 12.)`** e **`pow(quot, 6.)`**. Para $N = 5000$, isso significava ~25 milhões de `sqrt` e ~50 milhões de `pow` por passo temporal.
- **`computeAccelerations()` — 33,1% do tempo:** limpava `a[i][k]` a zero, percorria apenas pares únicos `i < j` (3.ª Lei de Newton, metade dos pares face a `Potential()`, por isso pesava cerca de metade do tempo de `Potential()`), mas continuava a chamar **`pow(rSqd, -7)`** e **`pow(rSqd, -4)`** (~25 milhões de chamadas `pow` por passo para $N = 5000$) e atualizava `a[i][k]` e `a[j][k]` em ciclos `k = 0..2`.
- **Restantes rotinas (`VelocityVerlet`, `MeanSquaredVelocity`, `Kinetic`) — < 1,5%:** complexidade linear $O(N)$, negligenciáveis face ao custo quadrático $O(N^2)$ de `Potential()` + `computeAccelerations()` (**> 98,5%** do tempo total).

---

## 2. Preparação do Código e Evolução Passo-a-Passo (Antes da Solução Final)

A linha temporal real do projeto (reconstituída pelo código base do professor, histórico `.git` de 7 a 25 de novembro e `relatorio_final.pdf`) passou pelas seguintes etapas:

### Etapa 1 — Simplificação matemática (`pow`/`sqrt` → potências algébricas)
- **Problema antes:** `sqrt()` e `pow()` são funções transcendentais genéricas da `libm` (dezenas de ciclos de latência cada) que impedem a auto-vetorização e executam trabalho desnecessário para expoentes inteiros negativos.
- **O que mudámos:** sabendo que `rSqd` $= r^2$ e que em unidades naturais $\sigma = 1$:
  - `inv_r2 = 1.0 / rSqd` ($= r^{-2}$)
  - `inv_r6 = inv_r2 * inv_r2 * inv_r2` ($= r^{-6}$)
  - Potencial: $r^{-12} - r^{-6} = \text{inv\_r6} \cdot (\text{inv\_r6} - 1)$
  - Força: $24(2r^{-14} - r^{-8}) = 24 \cdot r^{-2} \cdot r^{-6} \cdot (2r^{-6} - 1)$ *(na versão intermédia calculava-se `inv_r4`, `inv_r8`, `inv_r14`; na versão final passou a partilhar-se `inv_r6` diretamente com o potencial)*.
- **Porque funciona:** substitui chamadas caras à `libm` por 1 divisão e um punhado de multiplicações/FMAs em pipeline, matematicamente equivalentes.

### Etapa 2 — Versão intermédia AoS + OpenMP (commits `8d56a89` a `95fad0d`, 7 nov, job `2206420`)
- **Problema antes:** código sequencial em AoS (`r[MAXPART][3]`, `v`, `a`) demorava centenas de segundos; paralelizar `computeAccelerations()` com 3.ª Lei causava *data races* em `a[j][k]`.
- **O que mudámos:**
  - `Potential()` passou a ciclo triangular (`j = i+1..N-1`) com `#pragma omp parallel for reduction(+:Pot) schedule(dynamic, 16)` e fator `2.0 * 4.0 * epsilon`.
  - `computeAccelerations()` passou para matriz completa $N \times N$ (`j = 0..N-1`, `if (i == j) continue;`) com `#pragma omp parallel for schedule(static)` e acumuladores locais `ax, ay, az`. *(Nota histórica do git: no commit `9cd14d9` chegou a testar-se `schedule(guided)` em `Potential()` e divisão do ciclo `j` em `0..i` / `i+1..N` ainda em AoS, mas foi revertido em `36d1056` `"reverse"`.)*
  - `VelocityVerlet()`, `MeanSquaredVelocity()` e `Kinetic()` foram paralelizados com `schedule(static)` e `reduction`.
- **Resultado:** **`73,70 s` (1T) → `1,87 s` (48T)** (speedup 39,41×, eficiência 82,1%).

### Etapa 3 — Limpeza sequencial e correção do `Makefile` (commit `5ba73f3`, 21 nov)
- **Problema antes:** recomputação de constantes invariantes dentro dos ciclos (`0.5 * dt`, `0.5 * dt * dt`, `6 * L * L`, `Vol * VolFac`, `dt * timefac`, `m / 2`), ciclo `j = 0..2` desnecessário em `Kinetic()`, duas passagens em `initializeVelocities()`, e bugs no `Makefile` (`rm ./md` falhava se `./md` não existisse; `run:` não dependia de `md`).
- **O que mudámos:** pré-cálculo de constantes fora dos ciclos (`half_dt`, `half_dt2`, `wall_factor`, `inv_area`, `inv_N`, `half_m`, `VolSI`, `dt_SI`, `temp_scale`, `gc_scale`, `Z_scale`), fusão da subtração de `vCM` com `vSqdSum` em `initializeVelocities()`, e `Makefile` corrigido (`rm -f ./md` e `run: md`).

### Etapa 4 — Mudança de layout de memória: AoS → SoA alinhado a 64 bytes (commit `83c5adf`, 21 nov)
- **Problema antes:** em AoS (`double r[MAXPART][3]`), as coordenadas estão intercaladas na memória (`x0, y0, z0, x1, y1, z1, ...`). Para carregar 8 valores consecutivos de `x` para um registo vetorial SVE de 512 bits, o processador teria de saltar de 24 em 24 bytes (*stride 3*, obrigando a instruções *gather* lentas ou desistindo de vetorizar).
- **O que mudámos:** separámos os 3 eixos em arrays 1D contíguos alinhados a 64 bytes (removendo também o array `F` não usado) e eliminámos os ciclos `k = 0..2`:
  ```cpp
  const int MAXPART = 5001;
  alignas(64) double rx[MAXPART], ry[MAXPART], rz[MAXPART];
  alignas(64) double vx[MAXPART], vy[MAXPART], vz[MAXPART];
  alignas(64) double ax[MAXPART], ay[MAXPART], az[MAXPART];
  double cached_PE = 0.0;
  ```
- **Porque funciona:** `rx[j..j+7]`, `ry[j..j+7]` e `rz[j..j+7]` ficam contíguos (*unit-stride*), permitindo carregamentos vetoriais SVE diretos de 512 bits (8 `double`s por instrução) e melhor aproveitamento das linhas de cache de 256 B.

### Etapa 5 — Fusão de `Potential()` em `computeAccelerations()` via `cached_PE` (commit `83c5adf`, 21 nov)
- **Problema antes:** em cada passo temporal, `VelocityVerlet()` chamava `computeAccelerations()` ($O(N^2)$) e, logo depois no `main()`, `Potential()` percorria de novo as mesmas posições ($O(N^2/2)$) sem que `rx, ry, rz` tivessem mudado, recalculando distâncias e potências e pagando outra barreira OpenMP.
- **O que mudámos:** acumulámos o potencial no mesmo ciclo $O(N^2)$ de `computeAccelerations()` com `reduction(+ : Pot)`, guardámos em `cached_PE`, e `Potential()` passou a devolver apenas `cached_PE` ($O(1)$).
- **Porque o fator `4.0 * epsilon` é matematicamente exato:** no código original do professor, `Potential()` somava `4 * epsilon * (r^-12 - r^-6)` sobre **todos os pares ordenados $(i, j)$ com $i \neq j$** (contando $(i,j)$ e $(j,i)$). Na versão intermédia (triangular, $i < j$), precisávamos de multiplicar por `2.0 * 4.0 * epsilon = 8.0 * epsilon` para compensar. Como `computeAccelerations()` já percorre todos os pares ordenados $i \neq j$ (`j < i` e `j > i`), o fator volta exatamente a **`4.0 * epsilon`** — sem duplicar `PE`.

### Etapa 6 — *Loop splitting* (`0..i-1` e `i+1..N-1`) e fusão em `VelocityVerlet()` (commit `83c5adf`)
- **Problema antes:** o teste `if (i == j) continue;` dentro do ciclo interno de `computeAccelerations()` introduz ramificação condicional (e impede ou penaliza a vetorização limpa). Em `VelocityVerlet()`, o 2.º meio-passo de velocidades e a verificação das paredes elásticas faziam duas passagens separadas sobre `v` e `r`.
- **O que mudámos:** dividimos o ciclo interno `j` em dois ciclos contíguos sem `if` (`j = 0..i-1` e `j = i+1..N-1`) e fundimos a 2.ª atualização de velocidade com a reflexão nas paredes (`rxi < 0.0 || rxi >= L`, etc., condições mutuamente exclusivas porque $L > 0$) e acumulação de `psum`.

### Etapa 7 — A experiência negativa com `#pragma omp simd` (commits `83c5adf` → `0d78b99`, 21 nov)
- **Problema encontrado:** em `83c5adf`, colocámos `#pragma omp simd reduction(+ : axi, ayi, azi, local_pot)` antes dos dois ciclos em `j`. Ao testar a 1 thread no Deucalion (`dev-arm`), o tempo **piorou drasticamente para `112,54 s`** (mais lento até do que a versão intermédia AoS de `73,70 s`!).
- **Causa técnica:** forçar `#pragma omp simd` levou o GCC 15.2.0 a gerar vetores de **16 bytes** (NEON 128 bits, 2 `double`s) com arrays temporários em memória *(o detalhe de chamadas a `__builtin_memset` não consta nos logs guardados neste repositório `[Confirmar]`, mas é coerente com a alocação/limpeza de acumuladores vetoriais temporários na stack)*.
- **Solução (commit `0d78b99` `"final check1"`):** removemos os dois `#pragma omp simd`. Sem a diretiva, o GCC 15.2.0 com `-O3 -ffast-math -march=native` aplicou **auto-vetorização ARM SVE nativa (512 bits = 8 `double`s por instrução)**, reduzindo 1T de `112,54 s` para **`49,18 s`** (e 48T para **`1,23 s`**).

### Etapa 8 — Preservação de precisão numérica em `VelocityVerlet()` com `volatile` (commits `99f4fdb` → `8bebb86`, 24–25 nov)
- **Problema antes:** a flag `-ffast-math` permite contração **FMA** (*Fused Multiply-Add*, arredondamento único em `a*b + c`). Nas atualizações de `VelocityVerlet()`, essa diferença de 1 ULP propagava-se ao longo de 201 passos e podia alterar os últimos dígitos de `P(t)` em `cp_output.txt` (critério de validação de 14 dígitos do professor).
- **O que mudámos:** primeiro tentou-se `#pragma GCC optimize("fp-contract=off")` + `asm volatile(...)` (commit `99f4fdb`), depois simplificou-se no commit `8bebb86` (`"final final"`) para declarar os produtos intermédios (`dx, dy, dz, d2x, d2y, d2z, dvx, dvy, dvz, dp`) como `volatile double` dentro de `VelocityVerlet()`.
- **Porque funciona:** o qualificador `volatile` impede o compilador de fundir a multiplicação e a soma numa única instrução FMA, forçando o arredondamento IEEE-754 de cada produto antes da soma. Como `VelocityVerlet()` é $O(N)$ (< 1% do tempo), o impacto no desempenho é desprezável, mantendo `-ffast-math` + FMA + SVE a 100% no hotspot $O(N^2)$ (`computeAccelerations()`).

### 2.1. Excertos críticos comentados de `src/MD.cpp` (versão submetida)

**`Potential()` e `computeAccelerations()` (`src/MD.cpp`, linhas 479–536):**
```cpp
double Potential() { return cached_PE; } // O(1): devolve valor já calculado com as forças

void computeAccelerations() {
  const double c24 = 24.0;
  double Pot = 0.0;

#pragma omp parallel for reduction(+ : Pot) schedule(static) // carga uniforme: N-1 pares por i
  for (int i = 0; i < N; i++) {
    double rxi = rx[i], ryi = ry[i], rzi = rz[i];   // mantido em registo durante todo o ciclo j
    double axi = 0.0, ayi = 0.0, azi = 0.0;          // acumuladores privados em registo
    double local_pot = 0.0;

    for (int j = 0; j < i; j++) {                    // 1.ª metade: sem branch if (i == j)
      double dx = rxi - rx[j], dy = ryi - ry[j], dz = rzi - rz[j];
      double rSqd = dx * dx + dy * dy + dz * dz;
      double inv_r2 = 1.0 / rSqd;                    // r^-2 (divisão vetorial SVE)
      double inv_r6 = inv_r2 * inv_r2 * inv_r2;      // r^-6 partilhado por potencial e força
      local_pot += inv_r6 * (inv_r6 - 1.0);          // r^-12 - r^-6
      double f = c24 * inv_r2 * inv_r6 * (2.0 * inv_r6 - 1.0); // 24*(2*r^-14 - r^-8)
      axi += dx * f;  ayi += dy * f;  azi += dz * f;
    }

    for (int j = i + 1; j < N; j++) {                // 2.ª metade: mesma aritmética, unit-stride
      /* ... idêntico ao bloco acima ... */
    }

    Pot += local_pot;                                // redução privada da thread (sem data race)
    ax[i] = axi;  ay[i] = ayi;  az[i] = azi;         // escrita única em memória (evita false sharing)
  }
  cached_PE = 4.0 * epsilon * Pot;                   // todos os pares (i != j) somados → fator 4*eps
}
```

**`VelocityVerlet()` (`src/MD.cpp`, linhas 539–611 — excerto essencial):**
```cpp
double VelocityVerlet(double dt, int iter, FILE *fp) {
  const double half_dt = 0.5 * dt, half_dt2 = 0.5 * dt * dt;
  const double wall_factor = 2.0 * m / dt, inv_area = 1.0 / (6.0 * L * L);
  double psum = 0.0;

#pragma omp parallel for schedule(static)            // 1.º meio-passo: atualiza r e v(t+dt/2)
  for (int i = 0; i < N; i++) {
    double axi = ax[i], ayi = ay[i], azi = az[i];
    volatile double dx = vx[i] * dt, d2x = half_dt2 * axi, dvx = half_dt * axi; // evita FMA
    /* ... idem para y e z ... */
    rx[i] += dx + d2x;  vx[i] += dvx;                // cada thread escreve apenas no seu i
  } // barreira implícita: garante todo o rx/ry/rz atualizado antes de computeAccelerations()

  computeAccelerations();                            // atualiza ax/ay/az e cached_PE

#pragma omp parallel for reduction(+ : psum) schedule(static) // funde 2.º meio-passo + paredes
  for (int i = 0; i < N; i++) {
    volatile double dvx = half_dt * ax[i];           /* ... idem dvy, dvz ... */
    double vxi = vx[i] + dvx, rxi = rx[i];
    if (rxi < 0.0 || rxi >= L) { vxi = -vxi; volatile double dp = wall_factor * fabs(vxi); psum += dp; }
    /* ... idem para y e z ... */
    vx[i] = vxi;  vy[i] = vyi;  vz[i] = vzi;
  }
  return psum * inv_area;
}
```

---

## 3. Estratégia OpenMP e Concorrência

### 3.1. Mapa das 5 regiões paralelas em `src/MD.cpp`
| Função (linha) | Diretiva OpenMP | Porque foi escolhida |
|---|---|---|
| `MeanSquaredVelocity()` (`L450`) | `#pragma omp parallel for reduction(+ : vx2, vy2, vz2) schedule(static)` | Ciclo $O(N)$ uniforme; evita reduzir a fração paralela (Lei de Amdahl); redução segura nos 3 escalares. |
| `Kinetic()` (`L467`) | `#pragma omp parallel for reduction(+ : v2_sum) schedule(static)` | Ciclo $O(N)$ uniforme; acumula `v2_sum` em paralelo e multiplica uma vez por `0.5 * m` fora do ciclo. |
| `computeAccelerations()` (`L488`) | `#pragma omp parallel for reduction(+ : Pot) schedule(static)` | Hotspot $O(N^2)$ com carga idêntica para todo o `i` ($N-1$ iterações em `j`); `schedule(static)` minimiza overhead; `reduction(+ : Pot)` acumula `cached_PE` sem corridas. |
| `VelocityVerlet()` 1.º ciclo (`L547`) | `#pragma omp parallel for schedule(static)` | Atualiza `rx/ry/rz` e `vx/vy/vz` em índices `i` disjuntos; barreira implícita garante consistência antes de `computeAccelerations()`. |
| `VelocityVerlet()` 2.º ciclo (`L565`) | `#pragma omp parallel for reduction(+ : psum) schedule(static)` | Atualiza velocidades, aplica paredes elásticas e reduz `psum` sem *data race*. |

**Porque ficaram sequenciais:**
- `initialize()` / `initializeVelocities()` / `gaussdist()`: executam 1 única vez no início (custo desprezável) e `gaussdist()` usa variáveis `static` (`available`, `gset`) e `rand()`, que **não são *thread-safe***; paralelizar quebraria o determinismo e a validação física.
- Ciclo temporal em `main()`: dependência de estado entre passos $t \to t+1$ e escrita ordenada em `cp_output.txt`.

### 3.2. *Data Races* na 3.ª Lei de Newton e o *Tradeoff* da Matriz $N \times N$
No algoritmo triangular original ($i < j$), cada par atualiza **duas** partículas: `a[i] += f` e `a[j] -= f`. Se várias threads processarem diferentes `i` em paralelo, duas threads podem escrever simultaneamente no mesmo `a[j]` → ***Data Race*** (corrupção de forças e divergência física).

| Alternativa | Pares avaliados | Custo / Limitação | Decisão no WA1 |
|---|---:|---|---|
| **1. `#pragma omp atomic` em `a[j]`** | $N(N-1)/2$ | $3 \times 12{,}5\text{M}$ operações atómicas por passo → contenção severa em 48 cores. | Descartada |
| **2. Acumulação privada (`a_priv[tid][N]` ou redução OpenMP de arrays)** | $N(N-1)/2$ | Memória extra por thread ($48 \times 3 \times 5000 \times 8\text{ B} \approx 5{,}8\text{ MB}$) + fase de redução + escalonamento para carga triangular. | Descartada no WA1 *(mas é a base da `v6` do professor!)* |
| **3. Matriz completa $N \times N$ por partícula `i`** | $N(N-1)$ (**2× trabalho**) | **Zero sincronização**, carga uniforme (`schedule(static)`), dispensa limpar `ax/ay/az`, vetorização limpa. | **Escolhida no WA1** |

**O *tradeoff* que aceitámos (para dizer com clareza na defesa):** duplicámos o trabalho aritmético de `computeAccelerations()` (de $12{,}5\text{M}$ para $25\text{M}$ pares por passo) em troca de simplicidade, ausência total de sincronização e máxima legibilidade. Em retrospetiva (ver Secção 6), esse fator $2\times$ teve um custo alto no tempo absoluto (`1,23 s`), porque o A64FX tem 8 MiB de L2 por CMG e a redução OpenMP de arrays com `schedule(static, 5)` suportava bem o ciclo triangular.

### 3.3. Como evitámos *False Sharing* e *Data Races*
- **Zero *Data Races*:** `rx, ry, rz` são apenas lidos (*read-only*) em `computeAccelerations()`; cada thread escreve exclusivamente nos seus índices `i` em `ax[i], ay[i], az[i]`; todas as somas globais (`Pot`, `psum`, `vx2/vy2/vz2`, `v2_sum`) usam cláusulas `reduction(+ : ...)`.
- **Zero *False Sharing* relevante:** em vez de acumular diretamente em `ax[i] += dx * f` dentro do ciclo `j` (o que invalidaria linhas de cache de 256 B entre threads adjacentes milhões de vezes), acumulamos em registos escalares privados (`axi, ayi, azi`) e escrevemos na memória **apenas 1 vez por partícula `i`** no final das ~5000 iterações de `j`. Com `schedule(static)`, cada thread recebe ~104 partículas contíguas ($\approx 832\text{ B} > 3$ linhas de cache de 256 B por array), pelo que apenas a partícula de fronteira entre blocos partilha linha de cache — uma única escrita por passo temporal. Isto é confirmado pelo `perf stat`: os misses L1D absolutos mal variam entre 1T (`485,5M`) e 48T (`488,3M`).

---

## 4. Arquitetura do Deucalion (A64FX), Compilação e Validação

### 4.1. Hardware alvo: Fujitsu A64FX (`normal-arm`)
- **48 cores ARMv8.2-A** divididos em **4 CMGs** (*Core Memory Groups*) de **12 cores** cada (arquitetura **NUMA**: aceder à memória/L2 do próprio CMG é mais rápido do que atravessar a interligação entre CMGs).
- **Memória HBM2:** 32 GiB (8 GiB por CMG) com largura de banda muito elevada.
- **Hierarquia de Cache:**
  - **L1D:** **64 KiB por core**, com linhas de **256 bytes** (4× maiores que os habituais 64 B em x86 — o que torna *false sharing* ainda mais perigoso se não for controlado!).
  - **L2:** **8 MiB partilhados por CMG** (32 MiB totais).
  - *Consequência direta no nosso código:* `rx, ry, rz` ocupam $3 \times 5000 \times 8\text{ B} = \mathbf{120\text{ KiB}}$. **Não cabem na L1D (64 KiB)**, mas cabem folgadamente na **L2 (8 MiB)**.
- **Unidades vetoriais ARM SVE de 512 bits:** cada instrução vetorial processa **8 `double`s** (64 bytes) em paralelo (por isso o alinhamento `alignas(64)`).

### 4.2. Explicação linha a linha do `Makefile` e `escalabilidade.sh`
```makefile
CC = gcc
SRC = src/
CFLAGS = -O3 -ffast-math -fopenmp -march=native -g -fno-omit-frame-pointer

.DEFAULT_GOAL = md

md:     $(SRC)MD.cpp
	$(CC) $(CFLAGS) $(SRC)MD.cpp -lm -o md

clean:
	rm -f ./md

export OMP_NUM_THREADS ?= 48
run:    md
	./md     < inputdata.txt
```
- `CC = gcc` sobre `src/MD.cpp`: como a extensão é `.cpp`, o `gcc` invoca o compilador C++ (`cc1plus`, suportando `alignas(64)` e `bool`) sem linkar `libstdc++` (só usamos headers C + `-lm` para a biblioteca matemática).
- `-O3`: otimizações agressivas (inlining, loop unrolling, **auto-vetorização**).
- `-ffast-math`: relaxa a estrita conformidade IEEE-754 (permite reassociação de somas em vírgula flutuante — essencial para **reduções vetoriais SVE**! —, contração FMA e remoção de verificações de `NaN`/`Inf`).
- `-fopenmp`: ativa as diretivas `#pragma omp` e linka `libgomp`.
- `-march=native`: gera instruções específicas do nó de compilação (ARMv8.2-A + **SVE 512-bit** no A64FX).
- `-g -fno-omit-frame-pointer`: inclui símbolos de debug e preserva o *frame pointer* para *call graphs* precisos no `perf record -g` (recomendado no Anexo A do enunciado).
- `rm -f ./md`: o `-f` evita erro quando o binário ainda não existe (corrigiu o erro `make: *** [Makefile:11: clean] Error 1` que ocorria no job antigo `2206420`).
- `export OMP_NUM_THREADS ?= 48`: define 48 threads por omissão, mas o operador `?=` permite ao avaliador ou ao script sobrepor o valor (`export OMP_NUM_THREADS=16; make run`).
- `run: md`: garante que `make run` compila automaticamente antes de correr (requisito explícito do enunciado).

**`escalabilidade.sh` (script Slurm):** pede 1 nó exclusivo (`--nodes=1 --ntasks=1 --cpus-per-task=48`) na partição `normal-arm` (`-t 30:00`), limpa e carrega `GCC/15.2.0` (`ml purge; ml GCC/15.2.0`), recompila (`make clean; make`) e corre o ciclo `for t in 1 2 4 8 16 32 48` medindo o tempo com `/usr/bin/time -p ./md < inputdata.txt`. Nota operacional: `/usr/bin/time -p` escreve `real/user/sys` para **`stderr`** (`err_escala.e%j`), enquanto o output do programa e os títulos `=== Teste com $t threads ===` vão para **`stdout`** (`resultados_tempos.txt`).

### 4.3. Validação física e numérica (e o cuidado com `-ffast-math`)
- **`cp_average.txt` (idêntico em todas as 7 execuções de 1 a 48 threads em `resultados_tempos.txt`):**
  - `Total Time = 1.0050e-12 s` (201 passos × 5 fs; o `i` termina o `for` em 201).
  - `T = 131.45506 K` (sobe de 100 K iniciais devido à relaxação da rede cúbica para um estado mais favorável energeticamente — conversão de energia potencial em cinética).
  - `P = 131001228.45076 Pa` ($\approx 131\text{ MPa}$), `PV/nT = 28.47279 J/(mol·K)` e `Z = 3.42449` (fator de compressibilidade $Z > 1$ típico de um fluido muito denso onde dominam forças repulsivas de curto alcance $r^{-12}$).
  - `V = 2.37220e-25 m³`, `N = 5000`.
- **Critério do professor sobre `cp_output.txt`:** o professor valida a correção verificando que `P(t)` na última linha (`1.0000e-12`, passo `i = 200`) mantém **14 dígitos significativos** face à referência (`157203191.80025464` no `cp_output.txt` guardado no commit `95fad0d`).
- **Cuidado com `-ffast-math`:** em sistemas de Dinâmica Molecular (que são **caóticos** — pequenas perturbações crescem exponencialmente), `-ffast-math` altera a ordem das somas e introduz FMAs, o que pode desviar os últimos dígitos de `P(t)`. Por isso mantivemos `double` (nunca `float`, que na pauta fez o grupo `pg63973` falhar validação!) e, nos commits finais `99f4fdb`/`8bebb86`, travámos a contração FMA especificamente em `VelocityVerlet()` usando `volatile double`, preservando a exatidão numérica exigida.

---

## 5. Leituras de Desempenho, `perf` e Modelos (Como interpretar os números)

### 5.1. Tabela oficial de escalabilidade forte (`normal-arm`, job `2256900`, `N = 5000`)
*(Dados exatos de `err_escala.e2256900`, `resultados_tempos.txt` e Tabela I de `relatorio_final.pdf`)*

| Threads ($p$) | `real` (s) | `user` (s) | `sys` (s) | Speedup ($S_p = T_1 / T_p$) | Eficiência ($E_p = S_p / p$) | Fração serial Karp-Flatt ($e$) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 49,18 | 49,14 | 0,00 | 1,00× | 100,0% | — |
| 2 | 24,65 | 49,21 | 0,04 | 2,00× | 99,8% | 0,0024 |
| 4 | 12,32 | 49,21 | 0,01 | 3,99× | 99,8% | 0,0007 |
| 8 | 6,17 | 49,30 | 0,01 | 7,97× | 99,6% | 0,0005 |
| 16 | 3,11 | 49,52 | 0,03 | 15,81× | 98,8% | 0,0008 |
| 32 | 1,66 | 51,01 | 0,01 | 29,63× | 92,6% | 0,0026 |
| 48 | 1,23 | 53,96 | 0,06 | 39,98× | 83,3% | 0,0043 |

*(Nota: em `perf_stat_48t.txt`, medido em `dev-arm`, o tempo elapsed foi `1,189 s`; na pauta do professor o `Texe` medido foi `1,25 s` — variações normais de ±2–3% entre corridas/nós.)*

### 5.2. Interpretação dos contadores `perf stat` e `perf record`

| Métrica (`perf stat`) | 1T com `#pragma omp simd` *(de `relatorio_final.pdf`)* | 1T auto-vetorização SVE (`perf_stat_1t.txt`) | 48T auto-vetorização SVE (`perf_stat_48t.txt`) |
|---|---:|---:|---:|
| Tempo elapsed | 112,54 s | 49,15 s (**2,29×↓**) | 1,189 s (**41,3×↓** vs 1T) |
| `cycles` | 225,1 × 10⁹ | 98,28 × 10⁹ (**2,3×↓**) | 106,95 × 10⁹ (+8,8% vs 1T) |
| `instructions` | 141,6 × 10⁹ | 16,59 × 10⁹ (**8,5×↓**) | 31,57 × 10⁹ |
| IPC (`insn/cycle`) | 0,63 | **0,17** | 0,30 |
| `L1-dcache-loads` | 15,3 × 10⁹ | 2,00 × 10⁹ (**7,7×↓**) | 5,16 × 10⁹ |
| `L1-dcache-load-misses` | ≈ 486 × 10⁶ *(taxa ~3,2%)* | **485,55 × 10⁶** (taxa **24,32%**) | **488,32 × 10⁶** (taxa **9,46%**) |

**Como explicar cada fenómeno sem hesitar:**
1. **Porque caíram as instruções 8,5×, os loads L1D 7,7× e os ciclos 2,3×?**  
   Sem `#pragma omp simd`, o GCC passou de código vetorial estreito de 16 B (2 `double`s + temporários em memória) para **ARM SVE de 512 bits (8 `double`s por instrução)**. Como cada instrução vetorial processa 8 partículas `j` de uma só vez (e faz 1 load vetorial em vez de vários loads escalares/estreitos), o número de instruções executadas cai ~8,5× e os loads L1D caem ~7,7×. Para ~5,05 mil milhões de pares ($202 \times 5000 \times 4999$), `16,59B` instruções correspondem a apenas **~3,3 instruções por par** — prova irrefutável de vetorização SVE. Os ciclos não caem 8× (caem 2,3×) porque as unidades de execução e a latência de `fdiv`/L2 passam a limitar o débito.
2. **Porque subiu a taxa de *L1D misses* para 24,3% se o programa ficou 2,3× mais rápido?**  
   $$\text{Taxa de miss L1D} = \frac{\text{L1D misses absolutos}}{\text{L1D loads totais}}$$
   Os misses absolutos permaneceram **constantes (~486M)** porque dependem apenas do tamanho dos dados em memória: `rx, ry, rz` ocupam $120\text{ KiB} > 64\text{ KiB}$ (L1D do A64FX), pelo que cada linha de `i` gera $\lceil 120\,000 / 256 \rceil \approx 469$ misses de linha de cache $\times 1{,}01\text{M}$ linhas $\approx \mathbf{474\text{M}}$ misses teóricos (muito próximo dos `485,5M` medidos!). Como o denominador (`L1D loads`) caiu 7,7× graças ao SVE, a **fração** subiu matematicamente para 24,3% sem que houvesse qualquer piora de cache! E a 48T os misses absolutos continuam `488,3M` (+0,57%), provando ausência de *false sharing* (a taxa baixa para 9,46% apenas porque o *spin-wait* das barreiras OpenMP acrescenta biliões de loads que acertam na L1D).
3. **Porque desceu o IPC (`0,63 → 0,17`) e porque não é comparável?**  
   IPC mede *instruções por ciclo*, mas uma instrução SVE de 512 bits equivale a **8 operações escalares** (ou 4 instruções NEON de 128 bits). O trabalho útil por ciclo na verdade **aumentou 2,3×**! O valor absoluto baixo (`0,17`) resulta do facto de uma instrução vetorial SVE pesada — em particular a divisão vetorial `fdiv` (`1.0 / rSqd`) que tem elevada latência e baixo *throughput* no A64FX — mais os *stalls* de acesso à L2 manterem o pipeline à espera durante vários ciclos entre instruções.
4. **Porque caiu a eficiência de 98,8% (16T) para 92,6% (32T) e 83,3% (48T)?**
   - **Lei de Amdahl + I/O:** com `real = 1,23 s`, a fração sequencial fixa (inicialização + 201 chamadas `fprintf`/`fflush` + cálculo final) passa a representar uma fatia relevante.
   - **Métrica de Karp-Flatt** $e = \frac{1/S_p - 1/p}{1 - 1/p}$: cresce de `0,0008` (16T) → `0,0026` (32T) → **`0,0043` (48T)**. Se o único fator fosse a fração serial fixa de Amdahl, $e$ seria constante; **como $e$ cresce com $p$, isso prova aumento de *overhead* paralelo**.
   - **Barreiras OpenMP (`perf_report_48t.txt`):** `86,34%` das amostras estão em `computeAccelerations`, mas **`9,57%`** estão em esperas de barreira (`5,40%` `gomp_team_barrier_wait_end` + `4,17%` `gomp_barrier_wait_end`), distribuídas por 5 regiões paralelas × 201 passos ($\approx 1005$ barreiras). Isto alinha perfeitamente com o aumento do tempo `user` de `49,14 s` (1T) para `53,96 s` (48T, **+9,8%** de trabalho extra em espera ativa).
   - **Desequilíbrio estático é mínimo:** $5000 / 48 = 104{,}17$ iterações em média; algumas threads fazem 105 e outras 104 → limite teórico de eficiência por desequilíbrio é $104{,}17 / 105 = \mathbf{99{,}2\%}$ (logo não é o desequilíbrio de carga que explica os 83,3%).
   - **Hipótese dos 4 CMGs (NUMA):** até 12 cores tudo pode correr num só CMG; a 32 e 48 cores ocupam-se os 3.º e 4.º CMGs, aumentando latência de sincronização nas barreiras e eventual tráfego inter-CMG (hipótese coerente, mas não isolada experimentalmente no WA1).

### 5.3. Verificação de consistência do baseline (`325,20 s` vs. `221,45 s`)
- **`[Confirmar]` Origem exata dos dois valores:** nos ficheiros presentes neste workspace e no histórico `.git`, **não existe nenhum ficheiro de log bruto** da execução sequencial do código original do professor (`MD.c` sem otimizações).
  - Nos rascunhos anteriores (registados no `contexto_projeto.md` a partir do antigo `RELATORIO.docx`), o baseline aparecia como **`221,45 s`**.
  - No `relatorio_final.pdf` submetido (commit `99f4fdb`), o baseline aparece como **`325,20 s`** (dando `325,20 / 1,23 ≈ 264×` e redução de `99,6%`).
- **Causas prováveis a confirmar antes da defesa:** diferença de flags de compilação no código original (por exemplo, `CFLAGS` vazio `-O0` do Anexo B do enunciado → ~325 s, vs. compilação com `-O3` mantendo `pow`/`sqrt` → ~221 s), ou medição em partições/nós diferentes (`dev-arm` vs `normal-arm`). **Ação:** confirma nas tuas notas/Slurm do Deucalion qual comando gerou `325,20 s` para poderes responder de forma precisa (*"325,20 s corresponde ao código base original compilado com..."*).

---

## 6. Autocrítica com Base na Nota do WA1 (`1,15 / 2,00`) e Ponte para a Fase 2

### 6.1. Leitura da pauta (`WA1-MXX-notas-v0.pdf`)
- **`Texe = 1,25 s` → Nota Texe = 40% (peso 30%):** na escala da turma, a referência `v6` do professor (`0,28 s`) vale 100% e o melhor grupo (`0,22 s`) teve 105%; tempos acima de ~`1,07 s` ficaram no patamar base de 40%.
- **`Sol+Rel` = 65% (peso 70%):** nota final $= 0{,}30 \times 40\% + 0{,}70 \times 65\% = 57{,}5\% \rightarrow \mathbf{1{,}15 / 2{,}00}$.
- **Feedback exato do professor:** *"boas figuras; faltam metricas mais detalhadas; solução demasiado simples"*.
  - **O que correu bem:** figuras claras e informativas (Fig. 1a de escalabilidade/eficiência e Fig. 1b do `perf stat` a provar o ganho SVE), validação numérica correta (ao contrário de grupos penalizados por usar `float` ou quebrar validação) e código legível sem *data races*.
  - **O que faltou no relatório (`faltam métricas mais detalhadas`):** faltaram métricas que ligassem o código aos limites do hardware — por exemplo, análise com `perf annotate` (confirmando instruções SVE e onde estavam os *stalls*), estimativa de FLOP/s ou modelo **Roofline** (*compute-bound* vs *memory-bound*), contagem de L2 misses / tráfego inter-CMG e medição isolada do custo de barreiras vs. fração sequencial.
  - **Porque a solução foi considerada `demasiado simples`:** aceitámos fazer **2× o trabalho** (matriz $N \times N$), mantivemos 5 regiões paralelas separadas por passo (~1005 barreiras), não atacámos o *miss* de L1D com *unrolling*/blocagem no ciclo `i`, e deixámos a divisão `1.0 / rSqd` intacta.

### 6.2. Comparação direta: Nossa solução (`1,25 s`) vs. `v6` do professor (`0,28 s` — 4,5× mais rápida)

| Técnica na `v6` do professor | O que tínhamos no WA1 | O que esta técnica resolve | Ganho esperado / Ponte para a Fase 2 |
|---|---|---|---|
| **1. Região paralela única** (`#pragma omp parallel` fora do ciclo temporal) | 5 `#pragma omp parallel for` separados por passo (~1005 entradas/barreiras). | Elimina fork-join repetido, reduz custo de barreiras (`9,6%` no nosso `perf record`) e permite `nowait` onde não há dependência (ex.: `MeanSquaredVelocity` + `Kinetic` em paralelo/fundidos). | Essencial na Fase 2 para manter alta eficiência em 48 cores quando o tempo baixa para < 0,3 s. |
| **2. Ciclo triangular ($j > i$) + redução OpenMP** (`reduction(+: ax[:N], ay[:N], az[:N])`) | Matriz completa $N \times N$ (**2× pares**). | Recupera a **3.ª Lei de Newton**, cortando as operações $O(N^2)$ exatamente para **metade** sem *data races* e sem buffers manuais complexos. *(Nota da pauta: validar sintaxe de array-section reduction no GCC 15.2.0 para não ser rejeitada pelo compilador.)* | Fator **~2× imediato** em tempo sequencial e paralelo. |
| **3. Escalonamento `schedule(static, 5)`** | `schedule(static)` (só equilibrava porque usávamos matriz $N \times N$). | No ciclo triangular ($N-1-i$ decrescente), `static` puro desequilibra e `dynamic` paga contenção de fila; `static, 5` distribui blocos de 5 partículas em *round-robin* estático: **carga equilibrada com zero overhead dinâmico**. | Mantém eficiência > 95% no ciclo triangular sem custo de escalonamento. |
| **4. Desdobramento (*unroll*) 4× do ciclo `i`** | 1 partícula `i` por varrimento de `rx[j], ry[j], rz[j]` (120 KiB > 64 KiB L1D → 486M misses). | Processa 4 partículas (`i, i+1, i+2, i+3`) simultaneamente no mesmo ciclo `j`: reutiliza cada load de `rx[j], ry[j], rz[j]` **4×** (reduzindo L1D misses até ~4×) e expõe **4× mais ILP** para esconder latência de pipeline no A64FX. | Ataca diretamente o gargalo de L1D/L2 e o baixo IPC (`0,17`). |
| **5. Remover a divisão** (`1.0 / rSqd`) | 1 divisão `fdiv` por par (alta latência / baixo *throughput* no A64FX). | Substitui `fdiv` por aproximação recíproca vetorial (`frecpe` / Newton-Raphson) ou otimização de recíproco (`-freciprocal-math` / passos NR em `double`), usando apenas multiplicações/FMA de alto débito. *(Atenção: testar sempre a validação de 14 dígitos em `P(t)`!)* | Desbloqueia o *throughput* aritmético SVE no A64FX. |

**Ponte para a Fase 2:** antes de distribuir entre vários nós (MPI + OpenMP) ou portar para outro acelerador na Fase 2, o primeiro passo é aplicar estas 5 otimizações ao kernel intra-nó (baixando de `1,23 s` para ~`0,25–0,30 s` num nó), porque em computação paralela distribuída nunca faz sentido escalar um kernel local 4× mais lento do que o ótimo.

---

## 7. Simulador de Defesa Oral (12 Perguntas Difíceis + Respostas Modelo)

**1. Porque é que não paralelizaram o ciclo temporal principal no `main()`?**  
> Porque existe uma dependência de dados entre iterações consecutivas (*loop-carried dependency*): o Velocity Verlet precisa das posições e velocidades do passo $t$ para calcular as posições em $t+1$, e precisa de todas as novas posições para calcular as acelerações em $t+1$. Por isso o ciclo temporal tem de ser sequencial e o paralelismo de dados é explorado nos ciclos internos sobre as 5000 partículas.

**2. Porque escolheram a matriz completa $N \times N$ em `computeAccelerations()` se isso faz o dobro do trabalho?**  
> Na versão original com 3.ª Lei de Newton ($j > i$), cada iteração escreve em `a[i]` e em `a[j]`, o que gera *data races* quando paralelizamos sobre `i`. Comparámos `atomic` (contenção proibitiva), acumulação privada e matriz completa $N \times N$. Escolhemos a matriz $N \times N$ porque elimina totalmente sincronização, garante carga uniforme com `schedule(static)` e facilita a vetorização. Reconhecemos, porém, que o custo do dobro do trabalho nos limitou em tempo absoluto (`1,23 s`), e que uma redução OpenMP de arrays no ciclo triangular com `schedule(static, 5)` teria sido superior.

**3. Ao fundir `Potential()` em `computeAccelerations()`, porque multiplicam `cached_PE` por `4.0 * epsilon` e não por `8.0 * epsilon`?**  
> Na nossa versão intermédia, `Potential()` percorria apenas $i < j$ (metade dos pares), pelo que multiplicávamos por `2.0 * 4.0 * epsilon = 8.0 * epsilon` para reproduzir o comportamento do código original (que somava todos os pares ordenados $i \neq j$). Ao fundir em `computeAccelerations()`, os dois ciclos `j < i` e `j > i` já percorrem todos os pares ordenados $i \neq j$, logo o fator correto é `4.0 * epsilon`. Além disso, `rx, ry, rz` não mudam entre `computeAccelerations()` e a chamada a `Potential()`, pelo que o valor em `cached_PE` é exato.

**4. Porque é que a mudança de AoS (`r[i][3]`) para SoA com `alignas(64)` teve tanto impacto no A64FX?**  
> Em AoS, ler a coordenada `x` de partículas consecutivas obriga a saltar de 24 em 24 bytes (*stride 3*), prejudicando a vetorização e o uso da cache. Com SoA (`rx[j]`, `ry[j]`, `rz[j]`), as coordenadas de 8 partículas consecutivas ficam contíguas em 64 bytes — exatamente a largura de um registo vetorial ARM SVE de 512 bits — permitindo carregamentos vetoriais contínuos (*unit-stride*) e eliminando os ciclos internos de 3 componentes.

**5. Porque é que adicionar `#pragma omp simd` fez o código ficar mais de 2 vezes mais lento (`112,54 s` vs. `49,18 s`)?**  
> Quando forçámos `#pragma omp simd` com reduções nos dois ciclos internos, o GCC 15.2.0 gerou código vetorial estreito de 16 bytes (2 `double`s) com arrays temporários em memória, disparando as instruções para 141,6 mil milhões e os loads L1D para 15,3 mil milhões. Ao remover a diretiva e deixar o compilador atuar livremente com `-O3 -ffast-math -march=native` sobre o código SoA sem branches, o GCC gerou auto-vetorização ARM SVE nativa de 512 bits, reduzindo instruções em 8,5× e o tempo para 49,18 s.

**6. No `perf stat`, a taxa de *L1D misses* subiu para 24,3% na versão mais rápida. Isso não indica um problema de cache?**  
> Não. A taxa de misses é o quociente entre misses absolutos e loads totais. Os misses absolutos mantiveram-se praticamente iguais (~486 milhões), porque os três vetores `rx, ry, rz` ocupam 120 KiB, o que excede a L1D de 64 KiB do A64FX (469 linhas de 256 B × 1,01 milhões de varrimentos ≈ 474 milhões de misses esperados, servidos pela L2 de 8 MiB). A taxa subiu apenas porque a vetorização SVE reduziu o denominador (loads L1D) em 7,7×.

**7. E porque é que o IPC caiu de `0,63` para `0,17`? Não significa pior utilização do processador?**  
> Não podemos comparar IPC diretamente entre código de 16 bytes e código SVE de 512 bits porque cada instrução SVE processa até 8 `double`s em paralelo; o tempo baixou 2,3×, logo o trabalho útil por ciclo subiu 2,3×. O IPC absoluto baixo (`0,17`) é explicado sobretudo pela latência elevada da divisão vetorial `1.0 / rSqd` (`fdiv`) e pelas falhas da L1D servidas pela L2.

**8. Como provam que a queda de eficiência aos 48 threads (98,8% em 16T → 83,3% em 48T) não é apenas a fração serial fixa de Amdahl?**  
> Pela métrica de Karp-Flatt: se houvesse apenas fração serial fixa, $e$ manter-se-ia constante; no entanto, $e$ cresce de `0,0008` (16T) para `0,0026` (32T) e `0,0043` (48T), o que indica *overhead* paralelo crescente. O `perf record` a 48 threads confirma isto diretamente: 9,6% dos ciclos são gastos em esperas de barreiras OpenMP (`gomp_team_barrier_wait_end` e `gomp_barrier_wait_end`), consistente com o aumento de 9,8% no tempo `user` (`49,14 s → 53,96 s`). O desequilíbrio estático é negligenciável (105 vs. 104,2 iterações, limite de 99,2%).

**9. Porque é que falaram nos 4 CMGs do A64FX e em `OMP_PROC_BIND`/`OMP_PLACES` na conclusão?**  
> Os 48 cores do A64FX estão divididos em 4 CMGs NUMA de 12 cores com 8 MiB de L2 cada. A partir de 16–48 threads atravessamos vários CMGs, o que pode aumentar a latência de barreiras e de acesso à memória entre CMGs. Fixar threads com `OMP_PROC_BIND`/`OMP_PLACES` (e inicializar dados com *first-touch*) evita migrações e reduz tráfego inter-CMG — mas no relatório fomos rigorosos ao indicar que não isolámos experimentalmente esse efeito.

**10. Porque usam `-ffast-math` no `Makefile` e, ao mesmo tempo, `volatile double` dentro de `VelocityVerlet()`?**  
> `-ffast-math` é fundamental no hotspot `computeAccelerations()` porque permite ao GCC reasssociar somas e gerar reduções vetoriais SVE. Contudo, `-ffast-math` também ativa contração FMA em `VelocityVerlet()`, o que introduzia pequenas diferenças de arredondamento que podiam comprometer a validação de 14 dígitos em `P(t)` no `cp_output.txt`. Usar `volatile double` nos produtos intermédios de `VelocityVerlet()` impede apenas o FMA nessa rotina $O(N)$ (impacto irrelevante no tempo), preservando validação exata e velocidade máxima no $O(N^2)$.

**11. Porque é que não paralelizaram `initializeVelocities()`?**  
> Primeiro, executa uma única vez antes dos 201 passos temporais, pelo que o seu peso no tempo total é praticamente nulo. Segundo, chama `gaussdist()`, que depende de variáveis `static` (`available`, `gset`) e de `rand()` — paralelizar introduziria *data races* e destruiria a reprodutibilidade do estado inicial necessária para validar os outputs físicos.

**12. Sabendo agora que a versão `v6` do professor faz `0,28 s` contra os vossos `1,23 s`, quais seriam as 3 alterações com maior impacto imediato no vosso código?**  
> Primeiro, voltar ao ciclo triangular ($j > i$) usando redução OpenMP sobre os arrays `ax, ay, az` com `schedule(static, 5)`, cortando o trabalho $O(N^2)$ para metade sem *data races* nem overhead dinâmico. Segundo, fazer *unroll* 4× no ciclo `i` para reutilizar cada load de `rx[j], ry[j], rz[j]` quatro vezes, atacando os 486 milhões de misses L1D e aumentando o ILP. Terceiro, eliminar a divisão `1.0 / rSqd` (substituindo por aproximação recíproca com refinamento) e unificar as 5 regiões paralelas numa única região `#pragma omp parallel` para cortar os 9,6% de tempo em barreiras.
