# Controles de calidad en dinámica molecular — referencia

Qué se comprueba normalmente, en qué orden, por qué cada cosa, y qué hacer cuando
falla. Este documento es general; el pipeline los implementa todos, pero conviene
entenderlos aunque uses otra herramienta.

El orden importa: **cada nivel sólo tiene sentido si el anterior pasó.** Un RMSF
precioso calculado sobre una caja que se estaba inflando no significa nada.

---

## Nivel 0 · ¿Es esta la simulación que crees que es?

El control que casi nadie hace y el que más disgustos ahorra.

| qué comprobar | dónde | por qué |
|---|---|---|
| topología realmente usada | sello `Version = ... Date =` del `md.out` | `pmemd` trunca la ruta a 30 caracteres: dos variantes del mismo nombre son indistinguibles por la ruta |
| coordenadas de entrada | `INPCRD:` del `md.out` | verifica que la cadena de reinicios es la que crees |
| *namelist* efectivo | bloque `CONTROL DATA` | tiene los defaults ya aplicados; el `.in` no |
| continuidad temporal | primer y último `TIME(PS)` de cada tramo | huecos y solapamientos entre tramos |
| terminación limpia | `Total wall time` al final | un tramo que murió no lo dice de otra forma |

**Trampa clásica.** Un driver que decide si una etapa terminó comprobando sólo que
exista el fichero de reinicio. `pmemd` escribe el `.rst` cada `ntwr` pasos, así
que una etapa que murió a mitad deja un `.rst` perfectamente válido, y la etapa
siguiente arranca de un punto que no era el previsto.

---

## Nivel 1 · ¿Estaba sana la simulación?

Se lee de los `md.out`, antes de tocar ninguna estructura.

### Temperatura
Media a menos de ~1 K de `temp0` con un termostato bien acoplado. Una desviación
mayor apunta a acoplamiento insuficiente (`gamma_ln` bajo), a que el sistema no
había equilibrado, o a que estás promediando sobre un transitorio.

La desviación estándar depende del tamaño: σ_T ≈ T·√(2/3N). Para un sistema de
23 000 átomos, ~2 K es normal.

### Presión (sólo NPT)
Media cerca de `pres0`. La desviación estándar es **enorme** (cientos de bar) y
eso es normal: la presión instantánea de un sistema pequeño fluctúa muchísimo. No
te alarmes por σ, mira la media.

### Volumen y densidad (sólo NPT)
En equilibrio fluctúan alrededor de una media constante. **Una deriva sostenida
significa que la caja se está inflando o contrayendo**, y entonces la densidad no
es la que crees y todas las propiedades que dependen del solvente están afectadas.

Es también el síntoma clásico de un barostato inestable. Si el brazo alimenta a
otro en NVT, comprueba que la caja que se fijó corresponde al volumen convergido.

### Energía total
Con termostato no se conserva, pero debe ser **estacionaria** una vez equilibrado.
Una deriva sistemática indica que el sistema sigue relajando, o un problema de
integración (paso de tiempo largo, SHAKE mal convergido).

### `NaN`
**Comprobación obligatoria y no redundante con el código de salida.** Hay
combinaciones de `pmemd` que terminan con código 0 y dejan una trayectoria de
basura con `TEMP = NaN`. Si no lo buscas explícitamente, no te enteras.

---

## Nivel 2 · ¿Está íntegra la trayectoria?

### Imágenes periódicas
Después de `autoimage`, las distancias entre centros de masa de grupos que están
**unidos** (proteína–ligando, proteína–metal) deben variar suavemente. Un salto
discreto de decenas de ångström entre dos frames consecutivos no es dinámica: es
una molécula partida por la frontera periódica o reunida en la imagen equivocada.

Cualquier distancia medida en esos frames es falsa. Si aparece, prueba con otro
`anchor` en `autoimage`, o `unwrap` antes.

### Elección del anclaje
`autoimage anchor <proteína>` centra en la proteína. Si el sistema tiene varias
cadenas o un ligando que se desprende, hay que pensarlo: el anclaje por defecto
puede partir un complejo.

---

## Nivel 3 · ¿Está equilibrado?

### RMSD frente a la referencia
Debe alcanzar una **meseta**. Mientras siga subiendo, la estructura se sigue
alejando del punto de partida, y promediar sobre toda la trayectoria mezcla dos
poblaciones distintas.

Tres máscaras miden cosas distintas: esqueleto (plegamiento global), Cα (lo mismo
con menos ruido), ligando (si se ha movido dentro del sitio).

**Contra qué medir.** Usar una referencia **externa y común** a todos los brazos
—normalmente el `.rst` de equilibración— permite comparar brazos que empiezan en
instantes distintos de la cadena. Alinear cada uno contra su propio primer frame
hace que los RMSD no sean comparables entre sí.

### Radio de giro
Una subida sostenida es expansión o desplegamiento parcial. Una bajada es
compactación. En cualquier caso, no es fluctuación alrededor de un estado.

### Estructura secundaria (DSSP)
Pérdida progresiva de hélices o hebras a lo largo del tiempo = desnaturalización.
Es un control barato que detecta un problema grave.

### Sitio metálico
**El control que más a menudo cambia la interpretación de un sitio de unión.**

Un sitio metálico construido **sin las aguas cristalográficas de la primera
esfera** deja huecos en la coordinación, que residuos vecinos ocupan
temporalmente hasta que el sistema se reordena. Ese reordenamiento ocurre en los
primeros nanosegundos y **es equilibración, no dinámica del sitio**.

Cómo detectarlo sin sesgo: identificar los átomos de la primera esfera **por
distancia** en el primer frame (típicamente < 2.8 Å del catión, excluyendo
hidrógenos) y seguir esas distancias. Un contacto que empieza a 2.0 Å y se va a
más de 4 Å se ha roto; si ocurre pronto, es artefacto.

En cpptraj:
```
mask (:170<@2.8)&!(:170)&!@H= maskout first_shell.dat
```

### Hidratación
Una cavidad que se «abre» pero no se hidrata no es un sitio de unión: es un hueco
vacío, y la distinción importa para cualquier conclusión sobre drugabilidad.

---

## Nivel 4 · ¿Es válido el muestreo acelerado? (GaMD)

### Magnitud del boost
⟨ΔV⟩ en unidades de *k*ᴮ*T*. Los cruces de barrera se aceleran aproximadamente
por exp(ΔV/*k*ᴮ*T*). Con un boost de pocos *k*ᴮ*T*, **no encontrar transiciones no
es evidencia de que no existan**. Hay que saberlo antes de interpretar.

### Anarmonicidad γ
El desarrollo en cumulantes de 2º orden supone que ΔV es gaussiano:

```
⟨e^(βΔV)⟩ ≈ exp( β⟨ΔV⟩ + β²σ²/2 )
```

γ mide cuánto se aparta de esa suposición:

```
γ = S_gauss(σ) − S_estimada = ½·ln(2πe·σ²) − S_hist
```

γ < 0.1 → fiable. γ grande → el PMF reponderado arrastra un error **sistemático**
que **no se reduce simulando más tiempo**, porque no es error estadístico sino de
la aproximación.

### Estacionariedad de ΔV
Con parámetros de boost fijos, ⟨ΔV⟩ debe ser estacionario. Si deriva, o el boost
no se equilibró, o el sistema sigue relajando hacia otra región del potencial.

### Fracción de frames sin boost
GaMD sólo acelera cuando V está por debajo del umbral E. Una fracción alta de
frames con ΔV = 0 reduce la aceleración efectiva por debajo de lo que sugiere
⟨ΔV⟩.

### Tamaño de muestra efectivo
```
ESS = (Σw)² / Σw²      con  w = e^(βΔV)
```
Si el ESS es una fracción minúscula del número de frames, el promedio exponencial
está dominado por un puñado de frames. Es el argumento cuantitativo de por qué se
usa el cumulante y no el promedio exacto.

### Correspondencia frames ↔ ΔV
**El fallo silencioso más peligroso del flujo.** El ΔV de la fila *i* del
`gamd.log` tiene que ser el del frame *i* de la trayectoria. Si un tramo murió con
el buffer del log por detrás del `.nc`, hay más frames que filas, y a partir del
desajuste todos los pesos quedan mal asignados **sin que nada falle de forma
visible**.

Comprobación: contar frames y filas de datos en cada tramo, y exigir que cuadren
después de aplicar los recortes.

### Parámetros de boost constantes
Concatenar tramos con boost distinto produce una trayectoria que no corresponde a
ningún potencial efectivo único: el reweighting con un solo ΔV por frame deja de
tener sentido termodinámico.

---

## Nivel 5 · ¿Ha convergido el muestreo?

Cuatro métricas **independientes**, porque cada una falla de forma distinta y una
sola puede engañar.

### RMSF por bloques
Se parte la ventana válida en N bloques y se calcula el RMSF por residuo en cada
uno. Si convergió, los N perfiles son el mismo dentro del ruido.

Lo útil no es sólo el número global: **mira si la dispersión se concentra en pocos
residuos**. A menudo el núcleo está convergido y un lazo no, y eso cambia qué
conclusiones se pueden sacar.

### Contenido cosenoidal (Hess, 2000)
Una difusión aleatoria, proyectada sobre sus propios modos principales, produce
proyecciones que se parecen a cosenos:

```
c_k = (2/T)·[∫cos(kπt/T)·x(t)dt]² / ∫x(t)²dt
```

c ≈ 1 → indistinguible de deriva difusiva. c ≈ 0 → el modo explora un potencial
con mínimos.

**Interpretación correcta:** un valor alto **no** dice que el modo sea ruido. Dice
que, con los datos disponibles, no hay evidencia de que sea un movimiento
colectivo real muestreado. Es el control más exigente y el que más a menudo
desmonta una interpretación de «movimiento funcional».

### Divergencia entre mitades
KL entre la distribución de la primera mitad y la de la segunda, sobre PC1–PC2.

**Siempre contra un suelo de ruido:** compárala con la KL que da partir los mismos
datos **al azar**. Sin esa referencia el umbral es arbitrario, porque la KL
absoluta depende del número de frames y de bins. El cociente no.

### Cobertura conformacional acumulada
Se discretiza el plano PC1–PC2 y se cuenta cuántas celdas nuevas aporta cada
bloque temporal. En una trayectoria convergida, la curva **satura**. Si el último
bloque sigue aportando un porcentaje apreciable de espacio nuevo, queda espacio
por explorar y toda población medida es un **límite inferior**.

Es el argumento cuantitativo para pedir más tiempo de simulación.

### Reparto temporal de los clusters
Complementa a las anteriores y es muy visual. Si cada cluster ocupa un **bloque
temporal contiguo** y no se vuelve a visitar, la trayectoria no está muestreando
un equilibrio: está derivando por el espacio conformacional. Sus «poblaciones» no
son probabilidades de equilibrio.

Un cluster de equilibrio aparece como **franjas horizontales repartidas** por toda
la trayectoria.

---

## Nivel 6 · ¿Son comparables los brazos?

Antes de atribuir cualquier diferencia al método (cMD frente a GaMD, silvestre
frente a mutante), hay que descartar que la diferencia sea otra cosa.

| qué | por qué |
|---|---|
| número y orden de átomos | comparar índice a índice exige que coincidan |
| campo de fuerza de los iones (`LENNARD_JONES_CCOEF`) | 12-6-4 frente a 12-6 cambia la coordinación de los cationes. **Es un cambio de Hamiltoniano disfrazado de detalle técnico** |
| ensemble (NPT / NVT) | distribuciones de equilibrio distintas; pequeño para observables intensivas si la densidad convergió, no nulo |
| temperatura | comparar poblaciones a temperaturas distintas exige reponderar por temperatura |
| radio de corte, SHAKE | afectan a energías absolutas y a la estructura del solvente |
| `dt_ps` declarado | si está mal, los tiempos de las figuras son falsos aunque los datos estén bien |

**La regla:** cuando dos brazos difieren en el Hamiltoniano, las observables
sensibles a esa diferencia dejan de ser comparables, aunque las demás sigan
siéndolo. No invalida el estudio; acota qué se puede concluir de él.

---

## Nivel 7 · ¿Es honesta la detección de cavidades?

### El sesgo de partir de una predicción
Si centras el detector en los residuos que predijo una herramienta previa, sólo
puedes confirmar o desmentir esa predicción: **nunca encontrarás otra cosa**. Para
una búsqueda honesta, el detector tiene que barrer la proteína completa y devolver
los residuos como *salida*.

Los conjuntos de interés previo se usan **después**, para medir solapamiento.

### El control positivo
Quitar el ligando y comprobar que el detector encuentra su sitio. Si no lo
encuentra, los umbrales están mal y cualquier sitio nuevo es sospechoso.

Consecuencia práctica: el sitio del ligando aparecerá como una cavidad grande y
persistente. **No es un falso positivo, es la validación.**

### Consenso entre métodos
Métodos que ven cosas distintas (geometría de superficie, huecos enterrados,
predicción aprendida) fallan de forma distinta. Una cavidad que ven varios es un
resultado; una que ve sólo uno es una hipótesis.

### Qué define «críptico»
No es el volumen. Es que el sitio **no esté siempre presente**: uno siempre
abierto es un bolsillo normal, uno que no aparece nunca no es un sitio. La
magnitud informativa es la **persistencia** (fracción de frames en que aparece)
junto con la variabilidad del volumen.

### La persistencia no siempre se mide igual
Los detectores que devuelven cavidades **por frame** dan una persistencia
literal: en cuántos de los frames muestreados apareció. mdpocket no: acumula
sobre el ensemble y devuelve un mapa de densidad, así que su «persistencia» es la
frecuencia media de ese mapa. Miden lo mismo conceptualmente y **no son la misma
magnitud**. Meterlas en el mismo máximo sin decirlo da a un sitio visto sólo por
mdpocket una cifra que parece contada en frames y no lo es.

Y ojo con el denominador: cada método muestrea su propio número de frames, así
que **el número bruto de detecciones no es comparable entre métodos**. Lo
comparable es la fracción.

### La numeración de sitios es interna de cada brazo
Éste es el error de comparación más fácil de cometer y el más difícil de ver: un
consenso agrupa detecciones **dentro de un brazo** y numera los sitios por
evidencia *en ese brazo*. El «sitio 1» de un brazo y el «sitio 1» de otro no son
el mismo bolsillo.

Cualquier salida que cruce brazos por número de sitio —una figura con un panel
por sitio, un fichero `hydration_site2_<brazo>.dat`, una coordenada de apertura
llamada `S2_OC1`— compara cavidades distintas y las presenta como la misma. No da
error, no da un número absurdo: da una figura perfectamente plausible y falsa.

**La regla:** antes de comparar un sitio entre brazos, empareja los sitios por
centro y revestimiento y dales una etiqueta común. Y deriva las coordenadas de
apertura **una vez**, sobre una referencia común, para medirlas idénticas en todos
los brazos: si cada brazo define «apertura» con su propio par de residuos, las
series no son superponibles aunque el eje diga lo mismo.

### Qué mirar cuando el consenso da un solo sitio gigante
Es el síntoma de un agrupamiento por **enlace simple**. Con miles de detecciones
repartidas por la superficie siempre existe una cadena de vecinos compatibles que
une dos bolsillos opuestos, y todo colapsa en un grupo cuyo revestimiento
«presente en más de la mitad de las detecciones» sale **vacío**. En una prueba de
doce frames no se ve; en una corrida de cuarenta mil, sí.

El revestimiento vacío es la señal de alarma. Si un sitio no tiene residuos de
núcleo, no es un sitio: es el resultado de haber encadenado.

---

## Resumen: la lista mínima

```
[ ] la topología que dice el md.out es la que crees      (sello de fecha)
[ ] todos los tramos cierran con Total wall time
[ ] ningún NaN en ningún md.out
[ ] T media a <1-2 K de temp0
[ ] volumen y densidad sin deriva  (NPT)
[ ] sin saltos de imagen periódica
[ ] RMSD en meseta; ventana inicial descartada y declarada
[ ] primera esfera del metal íntegra, o su transitorio descartado
[ ] GaMD: frames y filas de gamd.log 1:1
[ ] GaMD: anarmonicidad < 0.1 y <dV> estacionario
[ ] GaMD: <dV> en k_BT declarado, para no sobreinterpretar
[ ] convergencia: al menos dos de las cuatro métricas aceptables
[ ] brazos comparables: mismo Hamiltoniano, ensemble y temperatura
[ ] detección de cavidades ciega, con control positivo que pasa
[ ] ningún sitio del consenso con revestimiento vacío  (síntoma de encadenamiento)
[ ] sitios emparejados entre brazos antes de compararlos  (etiqueta común)
[ ] coordenadas de apertura derivadas UNA vez y medidas iguales en todos los brazos
```
