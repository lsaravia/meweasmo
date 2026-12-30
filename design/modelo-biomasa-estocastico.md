# Diseño: ensamblado estocástico en biomasa

Borrador, 29 de diciembre de 2026. Las etapas 1 y 2 (detrito, sección 4) están programadas; las
interacciones no tróficas (sección 5) todavía no.

## 1. Objetivo y alcance

Una función nueva, `metaWebNetAssemblyBiomass()`, que simule el ensamblado desde una metaweb
con biomasas y estocasticidad demográfica. `metaWebNetAssemblyGLV()` (individuos) no cambia.

Etapas de implementación:

1. Interacciones tróficas, ruido, balance de masa y generador de parámetros según masa corporal.
2. Detrito.
3. Interacciones no tróficas.

### Datos mínimos (etapa 1)

| Dato | Observación |
|---|---|
| Metaweb | define productores (sin recursos) y consumidores |
| Masa corporal `w_i` | de ella salen `a`, `h`, `c`, `r`, `x` y `d` (sección 7) |
| Capacidad de carga `K_i` de los productores | puede ser un valor común |
| Inmigración `m` | puede ser un valor común |
| Temperatura | para el metabolismo |
| Constantes globales | `a0`, `h0`, `c0`, `Ropt`, `γ`, las de `r`, `x`, `d`, y `e` |

`K`, `a0`, `c0` y las biomasas deben usar la misma área y unidad de tiempo. El estado inicial puede
ser vacío. Para ajustar y validar hace falta además algo observado en comunidades locales
(como mínimo riqueza y conectancia; mejor biomasas o dietas).

## 2. Estado y unidades

| Símbolo | Significado | Unidad |
|---|---|---|
| `B_i` | biomasa total de la especie `i` en el sistema | masa |
| `D` | biomasa de detrito | masa |
| `w_i` | masa de un individuo | masa |
| `w_D` | tamaño de los paquetes de detrito (solo controla su ruido) | masa |

Las especies se dividen en productores y consumidores.

## 3. Parte determinista

Base: modelo bioenergético de consumidor y recurso de Kéfi et al. (2016) y Miele et al. (2019).

### 3.1 Consumo

Biomasa del recurso `i` que consume `j` por unidad de tiempo:

$$\Phi_{ij} = \frac{\omega_{ij}\,a_{ij}\,B_i^{1+q}}{1 + \delta_{jj}\,(B_j - w_j)_+ + \sum_{s \neq j} \delta_{sj} B_s + \sum_k \omega_{kj}\,a_{kj}\,h_{kj}\,B_k^{1+q}}\; B_j$$

| Parámetro | Significado |
|---|---|
| `a_ij` | tasa de ataque |
| `h_ij` | tiempo de manipulación |
| `q` | exponente de Hill (0: tipo II; 1: tipo III) |
| `ω_ij` | fracción del esfuerzo de `j` dedicada a `i` (por defecto 1 / número de recursos) |
| `δ_sj` | interferencia de `s` sobre `j`; la diagonal es la intraespecífica |

`(x)_+` es `max(x, 0)`. La interferencia intraespecífica cuenta a los demás individuos, así que un
predador solo no la sufre: es el `c (N_j − 1)` de Schneider et al. (2012), escrito en biomasa.

Con `q = 0`, `h = 0`, `δ = 0` y `ω = 1` queda el consumo lineal `a_ij B_i B_j` (GLV).

### 3.2 Especies

Productores:

$$\frac{dB_i}{dt} = r_i B_i \left[g_i\left(1 - \frac{B_i}{K_i}\right)_{\!+} - \left(\frac{B_i}{K_i} - 1\right)_{\!+}\right] - \sum_j \Phi_{ij} - d_i B_i - s_i B_i^2 + m_i w_i$$

Consumidores:

$$\frac{dB_j}{dt} = \sum_i e_i\,\Phi_{ij} - \sum_k \Phi_{jk} - x_j B_j - d_j B_j - s_j B_j^2 + m_j w_j$$

| Parámetro | Significado | A dónde va la biomasa perdida |
|---|---|---|
| `e_i` | asimilación según el recurso (0,45 plantas; 0,85 animales en Miele et al.) | `(1 − e_i) Φ` al detrito |
| `x_j` | metabolismo | respiración, sale del sistema |
| `d_i` | mortalidad natural | detrito |
| `s_i` | mortalidad dependiente de la densidad, 0 por defecto | detrito |
| `g_i` | competencia por espacio (sección 5), 1 sin ella | no hay pérdida |
| `m_i` | inmigración, individuos por unidad de tiempo | entra |

- La logística se separa según su signo. Por debajo de `K` es producción, `r B (1 − B/K) g`; por
  encima son muertes, `r B (B/K − 1)`, que van al detrito. Así un productor que se pasa de `K`, por
  inmigración o por el estado inicial, vuelve a bajar aunque `d = 0`. La competencia por espacio
  solo reduce la producción, no mata. Con `g = 1` es la logística `1 − B/K` de Schneider et al. y
  Kéfi et al.
- La autolimitación de los consumidores va por `δ_jj` (no hay muertes).
- Si `d_i` sale de mortalidades empíricas totales, dejar `s_i = 0` para no contarlas dos veces.

## 4. Detrito

Opcional. Adaptado de Neutel et al. (2007):

$$\frac{dD}{dt} = R_D + \sum_i (d_i B_i + s_i B_i^2) + \sum_{i \in P} r_i B_i \left(\frac{B_i}{K_i} - 1\right)_{\!+} + \sum_{i,j} (1 - e_i)\,\Phi_{ij} - \sum_j \Phi_{Dj}$$

La suma sobre `i` incluye a `D`: lo que se come y no se asimila vuelve al detrito.
Los descomponedores consumen `D` con la misma respuesta funcional.
Sin detrito, las muertes y lo no asimilado salen del sistema.

**Como quedó programado** (30 de diciembre de 2026). El detrito es un nodo más de la metaweb, sin
recursos y con `r = 0`, y puede haber varios (por ejemplo fresco y viejo). Dos matrices opcionales
`[origen, nodo de detrito]` reparten los flujos; lo que no se asigna sale del sistema:

- `parms$toDetritus`: fracción de las muertes no depredatorias del origen. Si el origen es
  detrito, es la fracción de lo descompuesto (`d_k D_k`) que pasa al otro nodo.
- `parms$unassimilated`: fracción de lo consumido del origen y no asimilado.

Los nodos que reciben del ciclo no tienen umbral de extinción.
`R_D` es `m_k w_k` y `w_D` es `w_k`. La ecuación de arriba es el caso de un solo nodo que recibe todo.

## 5. Interacciones no tróficas

No mueven biomasa: cambian tasas (Kéfi et al. 2016). Para una matriz de intensidades `Z`
(unidad 1/masa), el efecto sobre `i` es `S_i = Σ_k Z_ki B_k` y satura como `S/(1+S)`.

| Interacción | Efecto |
|---|---|
| Facilitación del reclutamiento | `r_i = rbase_i + Δr_i S/(1+S)` |
| Refugio | `a_ij = a0_ij − (a0_ij − amin_ij) S_i/(1+S_i)` |
| Facilitación de la supervivencia | `d_i` baja hacia `dmin_i` |
| Efecto negativo sobre la supervivencia | `d_i` sube hacia `dmax_i` |
| Competencia por espacio (productores) | `g_i = max(0, 1 − Σ_l γ_il B_l)` |
| Interferencia entre consumidores | `δ_sj` de la sección 3.1 |

Con supervivencia positiva y negativa a la vez:

$$d_i' = d_i - (d_i - d^{min}_i)\frac{S^+_i}{1+S^+_i} + (d^{max}_i - d_i)\frac{S^-_i}{1+S^-_i}$$

Diferencia con Kéfi et al.: ellos aplican la supervivencia sobre `x_i`; acá va sobre `d_i`,
para que las muertes adicionales lleguen al detrito.

Mutualismo: dos facilitaciones cruzadas, o una facilitación más un enlace trófico
(planta y polinizador). Obligado: `rbase_i = 0` o menor que las pérdidas. La saturación y `K_i`
evitan el crecimiento sin límite.

## 6. Estocasticidad

Tau-leap por procesos. Cada evento mueve la biomasa de un individuo.

| Proceso | Eventos en un paso `τ` | Tamaño | De → a |
|---|---|---|---|
| Producción (`B < K`) | Poisson(`r B (1 − B/K) g` × τ / `w_i`) | `w_i` | afuera → `i` |
| Exceso sobre la capacidad (`B > K`) | Poisson(`r B (B/K − 1)` × τ / `w_i`) | `w_i` | `i` → `D` |
| Muerte (`d`, `s`) | Poisson(tasa × τ / `w_i`) | `w_i` | `i` → `D` |
| Depredación | Poisson(`Φ_ij` τ / `w_i`) | una presa, `w_i` | `i` → `j` (`e_i`) y `D` (`1 − e_i`) |
| Consumo de detrito | Poisson(`Φ_Dj` τ / `w_D`) | `w_D` | `D` → `j` y `D` |
| Aporte de detrito | Poisson(`R_D` τ / `w_D`) | `w_D` | afuera → `D` |
| Inmigración | Poisson(`m_i` τ) | `w_i` | afuera → `i` |
| Metabolismo | sin sorteo, `x_j B_j τ` | continuo | `j` → afuera |

Reglas:

- Las tasas se calculan con el estado al comienzo del paso.
- **Sin sesgo por orden:** para cada recurso se sortea el total de pérdidas (suma de sus tasas),
  se limita a lo disponible y se reparte entre causas con una multinomial.
- El límite es `ceil(B_i / w_i)` eventos, y se quita `min(n w_i, B_i)`.
- **Extinción:** si `B_i < θ w_i` al final del paso, `B_i = 0` y el resto va al detrito.
  Por defecto `θ = 0,5`. Con `θ = 1`, un inmigrante solo se extinguiría en el primer paso
  por su propio metabolismo. Schneider et al., que son deterministas, usan un individuo (`θ = 1`).
- `τ` se elige para que la mayor tasa por individuo por `τ` sea menor que 0,1.
  Las especies chicas suelen fijarlo.

## 7. Parámetros según masa corporal

Esquema de Schneider et al. (2012), usado también por Curtsdotter et al. (2019) y Wootton et al. (2022)
(el ancho `φ` es `γ` en Schneider),
con `R = (w_j / w_i) / Ropt_j`:

$$a^{ind}_{ij} = a_0\,w_i^{1/4} w_j^{1/4}\left(R\,e^{1-R}\right)^{\phi} \qquad h^{ind}_{ij} = h_0\,w_i^{1/4} w_j^{-1/4} \qquad c_j = c_0\,w_j^{1/2}$$

Esos valores son por individuo. Para usarlos en biomasa:

$$a_{ij} = a^{ind}_{ij} / w_j \qquad h_{ij} = h^{ind}_{ij}\, w_j / w_i \qquad \delta_{jj} = c_j / w_j$$

La ganancia por presa de Schneider et al., `e w_i / w_j` individuos, equivale a `e` en biomasa.

- `r` y `d` escalan como `w^(-1/4)`.
- Metabolismo: Schneider et al. usan, con Ehnes et al. (2011),
  `x_j = x0 w_j^0.695 exp(−E / kT) · 3 / (7 w_j)`, que escala como `w^(-0.305)` y depende de la
  temperatura (`E = 0,686 eV`, `x0 = e^23,05`, `w` en mg, tasa por hora).
- Valores de Schneider et al.: `a0 = 0,1`, `h0 = 7,5`, `c0 = 1`, `Ropt = 100`, `γ = 0,5`,
  `e = 0,85`. `a0` y `c0` dependen del área y del hábitat de sus microcosmos.
- Efectos no consumtivos (Wootton): `δ_sj = t0 a^{ind}_js / w_s`.
- Microhábitat (Wootton): `a_ij` multiplicado por `Σ_z p_iz p_jz / A_z`. Es exacto solo con
  consumo lineal; con saturación habría que sumar el consumo zona por zona.

**`r0` y `d0` dependen del ecosistema** (tipo de productores, ambiente, temperatura). No tienen
valor por defecto: el generador exige `r0` y el usuario lo toma de la literatura del sistema o lo
ajusta (ABC). Sin detrito, `d0 = 0` y `r` se interpreta como crecimiento neto: con pocas biomasas
solo importa `r − d`, y las dos por separado difícilmente se puedan estimar. Con detrito hace falta
`d0`, porque determina cuánto le llega, y el generador lo exige.

### 7.1 Dietas observadas

Una dieta no es una preferencia: depende también de la biomasa de las presas. Con la respuesta
funcional de 3.1, la proporción en masa de la presa `i` en la dieta de `j` es:

$$p_{ij} = \frac{\omega_{ij}\,a_{ij}\,B_i^{1+q}}{\sum_k \omega_{kj}\,a_{kj}\,B_k^{1+q}}$$

El tiempo de manipulación y la interferencia se cancelan. Hay dos usos:

1. **Fijar `ω`** cuando se conocen las biomasas de las presas al tomar las muestras:
   `ω_ij ∝ p_ij / (a_ij B_i^{1+q})`, normalizado para cada consumidor.
2. **Ajustar el modelo (ABC)** comparando las dietas simuladas con las observadas. Las simuladas
   salen de los flujos realizados de cada enlace, acumulados en la ventana que representa el muestreo.

No usar las mismas dietas para fijar `ω` y para validar.

| Dato | Uso |
|---|---|
| Contenido estomacal en masa o volumen | `p_ij` |
| Número de presas | convertir con `w_i` |
| Frecuencia de ocurrencia o ADN | enlaces de `metaW`; como proporción es poco fiable |
| Isótopos estables | proporciones asimiladas, `e_i Φ_ij` |
| Ración diaria | nivel absoluto del consumo (`a0`) |

Los contenidos estomacales subestiman las presas blandas, que se digieren antes.

## 8. Interfaz

Generador de parámetros (etapa 1):

```r
parms <- generateBiomassParms(metaW, w, K, m, temperature, constants = list())
```

Devuelve la lista `parms` completa según la sección 7. `constants` reemplaza los valores por
defecto, y cualquier elemento de `parms` puede cambiarse a mano antes de simular.

Simulador (la etapa 1 no tiene todavía `detritus` ni `nonTrophic`):

```r
metaWebNetAssemblyBiomass(metaW, parms, ini, time, tau = 0.01,
                          detritus = 0, nonTrophic = NULL, theta = 0.5)
```

- `metaW`: matriz lógica, `metaW[i, j]` es `TRUE` si `j` consume `i`.
- `parms`: lista con `w, r, K, a, h, q, omega, delta, e, x, d, s, m, R_D, w_D`.
- `detritus`: índice del nodo detrito, o 0.
- `nonTrophic`: lista de matrices de intensidad y sus límites (sección 5).

Salida: `B` (especies × tiempo, incluye `D`), `S`, `L`, `A`, `flows` (biomasa realmente consumida
en cada enlace y unidad de tiempo, en formato largo: `time, resource, consumer, biomass`) y `balance`
(producción, aporte, inmigración, respiración y exportación acumulados).

## 9. Tests

1. Balance: cambio de biomasa total = producción + aporte + inmigración − respiración − exportación.
2. Un evento de depredación quita a la presa lo que reciben predador y detrito.
3. Inmigración y muerte solas: `B/w` sigue una Poisson(`m/d`).
4. Con `w` chico, la media se acerca a la solución determinista.
5. Un inmigrante solo sobrevive al primer paso.
6. Intensidades no tróficas en 0 dan el mismo resultado que sin ellas, con la misma semilla.
7. La conversión individuo–biomasa da los mismos flujos en ambas unidades.
8. La suma de `flows` coincide con lo que pierden las presas por depredación, y con biomasas grandes
   las dietas simuladas siguen la fórmula de 7.1.
9. Un productor solo, con `d = 0` y biomasa inicial mayor que `K`, baja hasta `K`.

## 10. Decisiones abiertas

- Umbral de extinción `θ`.
- Valores de referencia de `r0` y `d0` por tipo de ecosistema, cada uno con su fuente.
- `ω_ij`: repartir el esfuerzo (Kéfi) o no.
- Competencia por espacio también para consumidores sésiles (Miele).
- Microhábitat en la primera versión o más adelante.
- Guardar `flows` en cada unidad de tiempo o solo acumulados (memoria en metawebs grandes).

## Referencias

- Curtsdotter, A. et al. (2019). Journal of Animal Ecology 88: 196–210.
- Kéfi, S. et al. (2016). PLOS Biology 14: e1002527.
- Miele, V. et al. (2019). PLOS Computational Biology 15: e1007269.
- Neutel, A.-M. et al. (2007). Nature 449: 599–602.
- Schneider, F. D., Scheu, S. & Brose, U. (2012). Ecology Letters 15: 436–443.
- Wootton, K. L. et al. (2022). PLOS ONE 17: e0251896.
- Barbier, M. & Loreau, M. (2019). Ecology Letters 22: 405–419.

Las ecuaciones 1–8 de Schneider et al. se cotejaron con las páginas del PDF. Las de los demás
trabajos se reconstruyeron a partir del texto extraído: cotejarlas antes de programar.
