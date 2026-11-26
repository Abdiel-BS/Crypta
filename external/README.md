# external/ — dependencias vendorizadas

## PocketMiner

Copia del repositorio [bowman-lab/ae-pocketminer](https://github.com/bowman-lab/ae-pocketminer)
que usa el detector `pocketminer` del pipeline. De él solo se usan:

* `src/` — el código de inferencia (el runner del pipeline lo añade a `sys.path`)
* `models/pocketminer.{index,data-*}` — los pesos de la red (checkpoint de TensorFlow)

**Podado el 2026-10-16** para comprimir el proyecto (911M → ~20M):

| eliminado | tamaño | por qué sobra |
|---|---|---|
| `.git/` | 339M | historial del repo ajeno; esto es una copia congelada, no un clon de trabajo |
| `data/` | 515M | datasets de entrenamiento/validación del paper; la inferencia no los lee |

Ambos están (hasta que la vacíes) en
`../../../Papelera/MD_CRYPTIC_depuracion_2026-10-16/PocketMiner/`.
Si alguna vez hace falta el repo completo, `bootstrap.sh` lo vuelve a clonar, o:

```bash
git clone https://github.com/bowman-lab/ae-pocketminer external/PocketMiner
```

El entorno de TensorFlow que lo ejecuta es aparte (`bootstrap.sh` lo crea como
env de conda `pocketminer`); el driver lo localiza solo en el preflight.
