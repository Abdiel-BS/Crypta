#!/usr/bin/env bash
# ============================================================================
#  MD_CRYPTIC_ANALYSIS - instalacion en una maquina nueva
#
#      ./bootstrap.sh              instala todo lo que falte
#      ./bootstrap.sh --check      solo comprueba, no instala nada
#      ./bootstrap.sh --minimal    solo el entorno de analisis, sin detectores
#
#  Crea hasta tres entornos de conda, deliberadamente separados:
#
#    mdcryptic     analisis: cpptraj, numpy, scipy, matplotlib, jupyterlab
#    fpocket4      el binario mdpocket. Va aparte porque es C y sus
#                  dependencias chocan con las de AmberTools
#    pocketminer   TensorFlow para la red de PocketMiner. Va aparte porque su
#                  version de numpy es incompatible con la del resto
#
#  Si ya tienes un entorno con AmberTools (por ejemplo AmberTools25), puedes
#  reutilizarlo: ANALYSIS_ENV=AmberTools25 ./bootstrap.sh
# ============================================================================
set -uo pipefail
cd "$(dirname "$0")"

CHECK_ONLY=0; MINIMAL=0
for a in "$@"; do
  case "$a" in
    --check)   CHECK_ONLY=1 ;;
    --minimal) MINIMAL=1 ;;
    -h|--help) sed -n '2,25p' "$0"; exit 0 ;;
    *) echo "opcion desconocida: $a"; exit 1 ;;
  esac
done

ANALYSIS_ENV="${ANALYSIS_ENV:-mdcryptic}"
FPOCKET_ENV="${FPOCKET_ENV:-fpocket4}"
PM_ENV="${PM_ENV:-pocketminer}"
POCKETMINER_REPO="${POCKETMINER_REPO:-}"

bold() { printf '\033[1m%s\033[0m\n' "$*"; }
ok()   { printf '  \033[32mok\033[0m    %s\n' "$*"; }
warn() { printf '  \033[33mfalta\033[0m %s\n' "$*"; }
err()  { printf '  \033[31mERROR\033[0m %s\n' "$*"; }

command -v conda >/dev/null 2>&1 || {
  err "no encuentro 'conda' en el PATH."
  echo "     Instala miniforge o miniconda y vuelve a lanzar esto:"
  echo "       https://github.com/conda-forge/miniforge"
  exit 1; }
CONDA_BASE="$(conda info --base)"
# shellcheck disable=SC1091
. "$CONDA_BASE/etc/profile.d/conda.sh"

env_exists() { conda env list | awk '{print $1}' | grep -qx "$1"; }
env_has()    { "$CONDA_BASE/envs/$1/bin/python" -c "import $2" >/dev/null 2>&1; }

bold "== Comprobando lo que ya hay"
MISSING=()

if env_exists "$ANALYSIS_ENV"; then
  ok "entorno de analisis '$ANALYSIS_ENV'"
  for m in numpy scipy matplotlib yaml pandas sklearn tqdm rich ruamel.yaml requests; do
    env_has "$ANALYSIS_ENV" "$m" && ok "  $m" || { warn "  $m"; MISSING+=("py:$m"); }
  done
  for m in pypandoc weasyprint; do
    env_has "$ANALYSIS_ENV" "$m" && ok "  $m" || { warn "  $m"; MISSING+=("pip:$m"); }
  done
  if [ -x "$CONDA_BASE/envs/$ANALYSIS_ENV/bin/cpptraj" ]; then ok "  cpptraj"
  else warn "  cpptraj"; MISSING+=("cpptraj"); fi
else
  warn "entorno de analisis '$ANALYSIS_ENV'"; MISSING+=("analysis_env")
fi

if [ "$MINIMAL" -eq 0 ]; then
  if [ -x "$CONDA_BASE/envs/$FPOCKET_ENV/bin/mdpocket" ] || command -v mdpocket >/dev/null 2>&1
  then ok "mdpocket"; else warn "mdpocket"; MISSING+=("fpocket"); fi

  if env_exists "$PM_ENV" && env_has "$PM_ENV" tensorflow
  then ok "entorno de PocketMiner '$PM_ENV'"
  else warn "entorno de PocketMiner '$PM_ENV'"; MISSING+=("pocketminer_env"); fi

  POCKETMINER_REPO="${POCKETMINER_REPO:-external/PocketMiner}"
  if [ -f "$POCKETMINER_REPO/src/models.py" ]
  then ok "repositorio de PocketMiner ($POCKETMINER_REPO)"
  else warn "repositorio de PocketMiner"; fi
fi

if [ "${#MISSING[@]}" -eq 0 ]; then
  bold "== Todo listo."
  echo "   conda activate $ANALYSIS_ENV"
  echo "   python driver.py --config config/<tu_sistema>.yaml --preflight"
  exit 0
fi

if [ "$CHECK_ONLY" -eq 1 ]; then
  bold "== Falta: ${MISSING[*]}"
  echo "   Lanza ./bootstrap.sh (sin --check) para instalarlo."
  exit 1
fi

bold "== Instalando lo que falta: ${MISSING[*]}"

for m in "${MISSING[@]}"; do
  case "$m" in
    analysis_env)
      echo "-- creando '$ANALYSIS_ENV' desde environment.yml (tarda unos minutos)"
      conda env create -n "$ANALYSIS_ENV" -f environment.yml || {
        err "no pude crear el entorno. Prueba con mamba, que resuelve mas rapido:"
        echo "     conda install -n base -c conda-forge mamba"
        echo "     mamba env create -n $ANALYSIS_ENV -f environment.yml"; exit 1; }
      ;;
    cpptraj)
      echo "-- instalando ambertools en '$ANALYSIS_ENV'"
      conda install -y -n "$ANALYSIS_ENV" -c conda-forge ambertools || exit 1
      ;;
    py:*)
      pkg="${m#py:}"
      [ "$pkg" = "sklearn" ] && pkg="scikit-learn"
      [ "$pkg" = "yaml" ] && pkg="pyyaml"
      echo "-- instalando $pkg en '$ANALYSIS_ENV'"
      conda install -y -n "$ANALYSIS_ENV" -c conda-forge "$pkg" || exit 1
      ;;
    pip:*)
      pkg="${m#pip:}"
      echo "-- instalando $pkg (via pip) en '$ANALYSIS_ENV'"
      "$CONDA_BASE/envs/$ANALYSIS_ENV/bin/pip" install "$pkg" || exit 1
      ;;
    fpocket)
      echo "-- creando '$FPOCKET_ENV' con fpocket"
      conda create -y -n "$FPOCKET_ENV" -c conda-forge fpocket || {
        warn "no pude instalar fpocket; el metodo 'mdpocket' quedara desactivado"; }
      ;;
    pocketminer_env)
      if [ -z "$POCKETMINER_REPO" ]; then
        POCKETMINER_REPO="external/PocketMiner"
        if [ ! -d "$POCKETMINER_REPO" ]; then
          echo "-- descargando PocketMiner en $POCKETMINER_REPO..."
          mkdir -p external
          git clone https://github.com/bowman-lab/ae-pocketminer "$POCKETMINER_REPO" || {
            warn "no pude descargar PocketMiner; ese metodo quedara desactivado"
            continue
          }
        fi
      fi
      
      pm_yaml="$POCKETMINER_REPO/environment.yml"
      [ -f "$POCKETMINER_REPO/pocketminer.yml" ] && pm_yaml="$POCKETMINER_REPO/pocketminer.yml"
      
      if [ -f "$pm_yaml" ]; then
        echo "-- creando '$PM_ENV' desde $pm_yaml"
        conda env create -n "$PM_ENV" -f "$pm_yaml" || {
          warn "no pude crear el entorno de PocketMiner; ese metodo quedara desactivado"; }
      else
        warn "no encontre $pm_yaml en $POCKETMINER_REPO."
      fi
      ;;
  esac
done

bold "== Verificacion final"
exec "$0" --check
