# Procedencia de los datos de KRAS G12V

Reconstrucción forense de la cadena de simulación, leída de los `md.out` y de las
cabeceras de los `prmtop`. **Nada de este documento está asumido**: cada afirmación
tiene su fuente al lado, y el módulo `mdcryptic/provenance.py` la vuelve a
verificar sola en cada corrida.

---

## 1. La cadena completa

| tramo | ficheros | t (ps) | topología | ensemble | boost | estado |
|---|---|---|---|---|---|---|
| equilibración | `04_equil/02_npt/npt_03.rst` | → 2 200 | `_1264` | NPT | — | ok |
| **cMD** | `05_cmd/cmd_prod.nc` (10 000 fr @ 10 ps) | 2 210 → 102 200 | **`_1264`** | NPT | — | completo |
| GaMD v1 (abortada) | `06_gamd/gamd_prod.nc` — **el `.nc` ya no existe** | 102 200 → 302 200 | `_1264` | NPT | ninguno | murió en el paso `ntcmd` |
| `00_reequil` | `06_gamd/work/00_reequil` (400 fr) | 302 205 → 304 200 | **sin 12-6-4** | NPT | no | completo |
| `01_stats` | `06_gamd/work/01_stats` (800 fr) | 304 205 → 308 200 | sin 12-6-4 | NVT | no | completo |
| `02_equil` | `06_gamd/work/02_equil` (40 fr) | 308 205 → 308 400 | sin 12-6-4 | NVT | adaptativo | **cayó** |
| `03_prod_01` | 7 526 fr en el `.nc`, 7 504 en el log | 308 405 → 346 015 | sin 12-6-4 | NVT | fijo | **truncado** |
| `03_prod_02..05` | 10 000 fr cada uno | 346 005 → 546 000 | sin 12-6-4 | NVT | fijo | completos |

Las trayectorias de la GaMD se generaron en **otra máquina** (usuario `mr_yo`,
directorio `06_gamd_v2/`, RTX 3080) y se copiaron aquí. Los `md.out` conservan la
ruta original, que es cómo se sabe.

---

## 2. Los cuatro hallazgos que condicionan el estudio

### 2.1 El campo de fuerza de los iones cambia a mitad de la cadena

**Qué.** La cMD usa `kras_g12v_solv_1264.prmtop` (con `%FLAG LENNARD_JONES_CCOEF`,
o sea parámetros 12-6-4 de Li–Merz para Mg²⁺, Na⁺ y Cl⁻). La GaMD usa
`kras_g12v_solv.prmtop`, con Lennard-Jones 12-6 ordinario.

**Cómo se sabe, sin ambigüedad.** `pmemd` trunca la ruta del `prmtop` a 30
caracteres en el `md.out`, así que las dos variantes son indistinguibles por la
ruta. Pero copia también el sello de la cabecera:

```
06_gamd/work/00_reequil/md.out :  | Version = 1.000 Date = 08/24/26 Time = 17:05:18
05_cmd/cMD.out                 :  | Version = 1.000 Date = 08/24/26 Time = 17:11:27

kras_g12v_solv.prmtop       ->  DATE = 08/24/26  17:05:18   (sin 12-6-4)
kras_g12v_solv_1264.prmtop  ->  DATE = 08/24/26  17:11:27   (con 12-6-4)
```

**Por qué fue así.** Deliberado: la ruta A del `06_gamd/README.md`, para esquivar
un fallo del kernel de GPU con `igamd=3` + 12-6-4 (`illegal memory access`).

**Consecuencia.** Es un cambio de **Hamiltoniano**, no de muestreo. Cualquier
diferencia entre cMD y GaMD en el sitio del Mg²⁺, la geometría de coordinación,
el P-loop o SER17 queda confundida entre el efecto del método y el efecto del
campo de fuerza, y **no se puede separar con estos datos**. Las observables de
esqueleto lejanas al catión sí son comparables.

*Código del hallazgo: `HAM-04`.*

### 2.2 La etapa de equilibrado del boost cayó al 1.25 %

**Qué.** `02_equil` pidió 8 000 000 pasos (16 ns) y llegó a 100 000 (0.2 ns).
Murió con `illegal memory access`; el `md.out` no cierra con `Total wall time`.

**Por qué pasó desapercibido.** `run_gamd.sh` decide si una etapa está completa
con esta función:

```bash
rst_ok () { [ -s "$f" ] && [ "$lines" -ge "$exp" ]; }
```

que sólo comprueba que el `.rst` exista y tenga coordenadas y velocidades. Pero
`pmemd` escribe el `.rst` cada `ntwr` pasos, así que una etapa que muere a mitad
**deja un `.rst` perfectamente válido**. Al relanzar, `nohup.out` dice
literalmente:

```
== 02_equil: ya completa, se salta
```

**Consecuencia.** El *boost* nunca se equilibró. La producción corrió con los
parámetros crudos de `01_stats`:

```
EthreshP, kP, k0P = -72128.6069   0.0001   0.0923
EthreshD, kD, k0D =   1067.9231   0.0051   0.8298
```

Eso es defendible —es GaMD «de `ntcmd` directo a producción con parámetros
fijos»— pero hay que declararlo, y compensarlo verificando que ⟨ΔV⟩ es
estacionario desde el principio, cosa que en este caso **sí ocurre**.

*Códigos: `TRN-03`, `GMD-07`.*

### 2.3 El primer tramo de producción se truncó, y su `gamd.log` se quedó corto

**Qué.**

```
03_prod_01: 18 807 500 pasos de 25 000 000   (37.6 de 50 ns)
            7 526 frames en el .nc
            7 504 filas de datos en gamd.log
            .rst escrito en el paso 18 800 000 = frame 7 520
```

Tres números distintos que hay que reconciliar:

* los frames **7 505–7 526** no tienen ΔV: el proceso murió con el buffer del
  `gamd.log` por detrás del `.nc`;
* los frames **7 521–7 526** son además una **rama muerta**: `03_prod_02`
  reinició desde el `.rst` del frame 7 520, así que esa trayectoria no continúa.

**Decisión tomada.** Recortar `03_prod_01` a **7 504 frames** (`keep: [1, 7504]`
en el config). Así trayectoria y `gamd.log` quedan 1:1 en las 47 504 filas, que
es lo que exige el *reweighting*. Coste declarado: un hueco de **80 ps** entre
345 920 y 346 005 ps.

Si no se recortara, el ΔV de la fila *i* dejaría de corresponder al frame *i* a
partir del desajuste, y **todos los pesos posteriores quedarían mal asignados sin
que nada fallara de forma visible**. Es el modo de fallo silencioso más peligroso
de todo el flujo.

*Códigos: `TRN-02`, `ALN-01`, `PRV-04`.*

### 2.4 El boost es pequeño

Medido sobre las 47 504 filas de la producción:

| magnitud | valor |
|---|---|
| ⟨ΔV_total⟩ | 1.788 ± 1.191 kcal/mol |
| ⟨ΔV_dihedro⟩ | 1.680 ± 1.229 kcal/mol |
| **⟨ΔV_suma⟩** | **3.468 ± 1.744 kcal/mol = 5.5 *k*ᴮ*T*** |
| máximo | 16.01 kcal/mol |
| anarmonicidad γ(ΔV_suma) | **0.061** |
| ⟨ΔV⟩ por tramo | 3.33 / 3.35 / 3.62 / 3.51 / 3.50 |
| frames con ΔV = 0 | 0.0 % |
| ESS del promedio exponencial | **1.5 de 47 504** (0.003 %) |

**Lo bueno.** γ = 0.061 está muy por debajo de 0.1: el desarrollo en cumulantes
de 2º orden es fiable. Y ⟨ΔV⟩ es estacionario a lo largo de toda la producción,
que es justo lo que compensa que la etapa de equilibrado del boost no ocurriera.

**Lo malo.** 5.5 *k*ᴮ*T* es poca aceleración. Los cruces de barrera se aceleran
aproximadamente por exp(ΔV/*k*ᴮ*T*), así que **no encontrar en GaMD transiciones
que la cMD no vio no es evidencia de que no existan**.

**El ESS de 1.5** es la demostración cuantitativa de por qué no se puede usar el
promedio exponencial exacto: de 47 504 frames, el estimador se comporta como si
tuviera uno y medio.

*Códigos: `GQC-02`, `GQC-06`, `GQC-08`.*

---

## 3. Comprobación cruzada que da confianza

El término `GAMD` que `pmemd` escribe en el `md.out` como una energía más, y el
ΔV que escribe en el `gamd.log`, se calculan por caminos distintos. Coinciden:

```
03_prod_05/md.out   ->  GAMD medio = 3.495 kcal/mol   (10 000 bloques)
03_prod_05/gamd.log ->  dV  medio  = 3.495 kcal/mol   (10 000 filas)
```

---

## 4. Decisiones sobre qué entra al análisis

| tramo | ¿brazo? | por qué |
|---|---|---|
| `05_cmd` | **sí**, `cmd`, línea base | 100 ns de cMD, la referencia |
| GaMD v1 (102–302 ns) | **no** | es el artefacto de una corrida errónea; su `.nc` ya no existe |
| `00_reequil` | no, sólo QC | re-equilibración de caja; ensemble NPT distinto al de producción |
| `01_stats` | **sí**, `cmd_ref_nvt`, referencia corta | cMD sin boost con el Hamiltoniano y el ensemble **exactos** de la producción. En cualquier GaMD futura esta etapa existe siempre, así que no es un parche de esta corrida: es un control interno permanente del flujo |
| `02_equil` | no, sólo QC | el boost se está adaptando: la distribución de ΔV no es estacionaria **por construcción** |
| `03_prod_01..05` | **sí**, `gamd`, brazo de prueba | producción con parámetros fijos, 237.5 ns tras el recorte |

---

## 5. Lo que hay que arreglar en el flujo de simulación

Esto no es análisis; es la corrección que evita repetir el problema.

**La comprobación de etapa completa de `run_gamd.sh` es insuficiente.** Que exista
un `.rst` válido no significa que la etapa terminara. Lo correcto es exigir además
que el `md.out` cierre con `Total wall time` y que alcance su `nstlim`:

```bash
stage_ok () {                       # stage_ok <dir>
  local d=$1
  rst_ok "$d/md.rst"                              || return 1
  grep -q "Total wall time" "$d/md.out"           || return 1   # cerró limpio
  grep -q "NaN" "$d/md.out"                       && return 1   # sin NaN
  local req got
  req=$(grep -m1 "nstlim  =" "$d/md.out" | sed 's/.*nstlim *= *\([0-9]*\).*/\1/')
  got=$(grep " NSTEP = " "$d/md.out" | tail -1 | awk '{print $3}')
  [ -n "$req" ] && [ -n "$got" ] && [ "$got" -ge "$req" ]
}
```

Con esa comprobación, `02_equil` y `03_prod_01` se habrían relanzado en vez de
darse por buenas, y no habría ni hueco ni desajuste con el `gamd.log`.
