# Complete Installation & Deployment Guide (`MD_CRYPTIC_ANALYSIS`)

This guide explains **step by step** how to install, configure, verify, and run `MD_CRYPTIC_ANALYSIS` from scratch on a new Linux machine with every component active (core AMBER/cpptraj analysis, all four pocket detectors including `mdpocket` and `PocketMiner`, PyMOL 3D renders, DOCX/PDF reports, and optional Telegram notifications).

---

## 1. System Prerequisites

* **Operating System:** Linux (`x86_64`) recommended (AMBER `cpptraj`, `fpocket`, and TensorFlow 2.10 target Linux).
* **Conda / Mamba:** [Miniconda](https://docs.conda.io/en/latest/miniconda.html) or [Miniforge](https://github.com/conda-forge/miniforge) (`conda` available in `PATH`).
  * *Tip:* Using `mamba` or Conda's `libmamba` solver makes environment creation much faster.
  * *Important note on Conda install location:* See [Section 4.3](#43-pocketminer-environment-pocketminer) if you install Miniforge/Mambaforge instead of `~/miniconda3` or `~/anaconda3`.
* **Git:** Standard `git` CLI (SSH key or HTTPS access to GitHub).
* **System libraries for PDF export (`weasyprint`) on Debian/Ubuntu:**
  WeasyPrint generates PDFs directly from HTML/CSS without requiring a full LaTeX installation, but it needs Cairo/Pango shared libraries on the host OS:
  ```bash
  sudo apt-get update
  sudo apt-get install -y libpango-1.0-0 libharfbuzz0b libpangoft2-1.0-0 libffi-dev libcairo2
  ```
* **Optional NVIDIA GPU:** Speeds up `PocketMiner` inference, though CPU fallback works automatically (see [Section 4.3](#43-pocketminer-environment-pocketminer)).

---

## 2. Clone the Repository

```bash
git clone git@github.com:Abdiel-BS/Crypta.git
cd Crypta
```

*(Or via HTTPS: `git clone https://github.com/Abdiel-BS/Crypta.git && cd Crypta`)*

**What is already included in the clone:**
* All pipeline code (`driver.py`, `mdcryptic/`), unit tests (`tests/`), templates (`config/template.yaml`), and reference anatomies (`config/anatomies/`).
* A pruned vendor copy of [`bowman-lab/ae-pocketminer`](https://github.com/bowman-lab/ae-pocketminer) in `external/PocketMiner/` containing **`src/`**, **`models/pocketminer.{index,data-*}`** (model weights), and **`environment.yml`** (with `.git/` and training `data/` removed to keep the repository lightweight at ~20 MB; see `external/README.md`).

---

## 3. Architecture of the Environments (Why 3 Separate Conda Envs?)

`MD_CRYPTIC_ANALYSIS` deliberately separates incompatible scientific dependencies into **three isolated Conda environments** (plus an optional 4th for PyMOL):

| Environment | Purpose | Why it is isolated |
|---|---|---|
| `mdcryptic` | Main pipeline driver (`cpptraj` via AmberTools, NumPy, SciPy, Matplotlib, Pandas, scikit-learn, Pandoc, WeasyPrint, Rich, Ruamel) | Primary Python runtime (`3.10–3.14`) |
| `fpocket4` | `mdpocket` binary (`fpocket 4.x`) | Native C binary whose libraries can conflict with AmberTools |
| `pocketminer` | `PocketMiner` neural network inference (`Python 3.10.14`, `TensorFlow 2.10.0`, `NumPy 1.26.4`, `MDTraj 1.10.0`) | TensorFlow 2.10 requires older NumPy/Protobuf pinned versions incompatible with the main env |
| `pymol` *(optional)* | Headless 3D structural renders (`fig16_structure` and open-pocket extremes) | Keeps PyMOL's Python/Qt/OpenGL stack isolated from AmberTools |

The driver automatically discovers `mdpocket`, `pocketminer`, and `pymol` during `--preflight` and runs each in a clean subprocess without polluting environment variables.

---

## 4. Installation

You can use the **automated bootstrap script** (Section 4.0) or follow the **manual step-by-step instructions** (Sections 4.1–4.5) for full control.

### 4.0 Automated Setup (`bootstrap.sh`)

```bash
chmod +x bootstrap.sh

# Install everything (mdcryptic + fpocket4 + pocketminer)
./bootstrap.sh
```

Useful variants:
```bash
# Check what is installed or missing without changing anything
./bootstrap.sh --check

# Install only the core analysis environment (skip fpocket4 and pocketminer)
./bootstrap.sh --minimal

# Reuse an existing AmberTools Conda environment instead of creating 'mdcryptic'
ANALYSIS_ENV=AmberTools26 ./bootstrap.sh
```

> **Note:** `bootstrap.sh` does **not** install PyMOL (optional) or OS-level Pango/Cairo libraries for WeasyPrint. See Sections 1 and 4.4 to enable those.

---

### 4.1 Core Analysis Environment (`mdcryptic`)

If creating manually instead of using `./bootstrap.sh`:

```bash
# Using conda (or replace 'conda' with 'mamba' for faster solving)
conda env create -f environment.yml
conda activate mdcryptic
```

To update an existing `mdcryptic` environment after pulling changes:
```bash
conda env update -f environment.yml --prune
```

Verify core tools inside `mdcryptic`:
```bash
conda activate mdcryptic
cpptraj --version
python -c "import numpy, scipy, matplotlib, pandas, sklearn, yaml, ruamel.yaml, rich, requests, tqdm, psutil, pypandoc, weasyprint; print('Core environment OK')"
```

*(Note: `pytraj` is **intentionally not used**. The pipeline reads AMBER `.prmtop` and NetCDF trajectories through its pure-Python reader `mdcryptic/traj.py` to avoid native segfaults with NumPy 2.x.)*

---

### 4.2 `mdpocket` Environment (`fpocket4`)

`mdpocket` (from `fpocket 4.x`) is the alpha-sphere ensemble pocket detector.

```bash
conda create -y -n fpocket4 -c conda-forge fpocket
```

Verify installation:
```bash
"$(conda info --base)/envs/fpocket4/bin/mdpocket" --version || "$(conda info --base)/envs/fpocket4/bin/mdpocket" | head -n 5
```

You should see `:||: mdpocket (fpocket 4.0) :||:`.
The driver automatically searches `PATH` and `~/miniconda3`, `~/anaconda3`, `~/mambaforge`, and `~/miniforge3` environments for `mdpocket`. You can also set an explicit path in your system YAML under `pockets.mdpocket.binary`.

---

### 4.3 `PocketMiner` Environment (`pocketminer`)

`PocketMiner` scores every residue's cryptic-pocket opening probability per frame using a GVP graph neural network in TensorFlow.

1. **Ensure the bundled code & weights exist** (already included in this repo):
   ```bash
   ls external/PocketMiner/src/models.py external/PocketMiner/models/pocketminer*.index
   ```
   If you ever need a fresh copy from upstream:
   ```bash
   rm -rf external/PocketMiner
   git clone https://github.com/bowman-lab/ae-pocketminer external/PocketMiner
   ```

2. **Create the isolated `pocketminer` environment:**
   ```bash
   conda env create -n pocketminer -f external/PocketMiner/environment.yml
   ```
   *(Verified working package stack: `Python 3.10.14`, `TensorFlow 2.10.0`, `NumPy 1.26.4`, `MDTraj 1.10.0`, `Protobuf 3.19.6`.)*

3. **Important if you use Miniforge / Mambaforge (not `~/miniconda3` or `~/anaconda3`):**
   In the current baseline, `mdcryptic/preflight.py` searches for the `pocketminer` Python binary under `~/miniconda3/envs/<env>/bin/python` and `~/anaconda3/envs/<env>/bin/python`. If your Conda base is `~/miniforge3` or `~/mambaforge`, expose the env via a symlink so auto-detection finds it:
   ```bash
   mkdir -p ~/miniconda3/envs
   ln -s "$(conda info --base)/envs/pocketminer" ~/miniconda3/envs/pocketminer
   ```

4. **Run the exact PocketMiner smoke test** (from `/tmp`, with `PYTHONPATH` unset, matching how `preflight.py` and `runner.py` launch it):
   ```bash
   PM_PY="$(conda info --base)/envs/pocketminer/bin/python"
   REPO="$(pwd)/external/PocketMiner"
   (cd /tmp && env -u PYTHONPATH -u PYTHONHOME TF_CPP_MIN_LOG_LEVEL=3 \
     "$PM_PY" -c "import sys; sys.path.insert(0, '$REPO/src'); import models, mdtraj, xtal_predict, util; print('PocketMiner smoke test OK')")
   ```

5. **GPU vs. CPU note:**
   * If the machine has an NVIDIA GPU with CUDA 11.2 / cuDNN 8.1 compatible drivers, TensorFlow will use it automatically.
   * If you see CUDA library warnings or want to force CPU-only inference (safe and reliable on any machine), launch the driver with:
     ```bash
     CUDA_VISIBLE_DEVICES="" python driver.py -c config/my_system.yaml
     ```

---

### 4.4 PyMOL for 3D Structural Renders *(Optional)*

PyMOL generates publication-ready structural figures (`fig16_structure` and maximally open pocket snapshots). If PyMOL is missing, the pipeline warns (`PML-00`) and skips only the 3D renders while still generating interactive `.pml` / `.cxc` visualization scripts.

Install open-source PyMOL in its own Conda environment:
```bash
conda create -y -n pymol -c conda-forge pymol-open-source
```

Verify headless rendering works:
```bash
"$(conda info --base)/envs/pymol/bin/pymol" -cq -d "print('PyMOL OK')"
```

> **Important notes:**
> * Avoid relying on Debian/Ubuntu's system `apt install pymol` when running inside Conda: `/usr/bin/pymol` often fails under Python 3.12+ or Conda's `PATH`. `mdcryptic/render.py` automatically tests each candidate binary and skips broken ones.
> * If your PyMOL binary is not in `PATH` and lives outside `~/miniconda3/envs` or `~/anaconda3/envs`, either add it to `PATH` or specify it explicitly in your system YAML:
>   ```yaml
>   figures:
>     pymol_binary: /path/to/bin/pymol
>   ```

---

### 4.5 Telegram Bot Notifications *(Optional — `--telegram`)*

To receive interactive prompts and stage progress updates on Telegram during long runs:

1. Create a bot with `@BotFather` in Telegram and obtain your bot token.
2. Provide the token via **either** an environment variable or a local config file (never commit tokens to the repository!):
   ```bash
   # Option A: environment variable
   export TELEGRAM_TOKEN="123456789:YOUR_BOT_TOKEN"

   # Option B: persistent local credentials file (outside the repo)
   mkdir -p ~/.config/mdcryptic
   cat << 'EOF' > ~/.config/mdcryptic/telegram.json
   {
     "token": "123456789:YOUR_BOT_TOKEN"
   }
   EOF
   chmod 600 ~/.config/mdcryptic/telegram.json
   ```
3. Run the driver with `--telegram`:
   ```bash
   python driver.py -c config/my_system.yaml --telegram
   ```

---

## 5. Verify the Complete Setup

Run all three verification commands from the **repository root** (`Crypta/`):

```bash
conda activate mdcryptic

# 1. Environment & detector verification
./bootstrap.sh --check

# 2. Unit test suite (all 27 tests should pass)
PYTHONPATH=. pytest -v tests

# 3. Driver CLI check
python driver.py --list-analyses
```

---

## 6. Running an Analysis

> **Always invoke `driver.py` from the repository root (`cd Crypta`).**

### Step 1 — Create a System Configuration YAML

Choose one of three methods:

1. **Interactive Wizard (recommended for new systems):**
   ```bash
   python driver.py --wizard
   ```
   Auto-detects protein/ligand/metal/solvent masks from a PDB and writes `config/<system_name>.yaml` preserving comments from `config/template.yaml`.

2. **Import from an Amby project:**
   ```bash
   python driver.py --import-amby /path/to/amby_project_dir
   ```

3. **Manual configuration:**
   ```bash
   cp config/template.yaml config/my_system.yaml
   $EDITOR config/my_system.yaml
   ```

Key pocket consensus & Jaccard deduplication parameters in the YAML:
```yaml
pockets:
  methods: [mdpocket, pocketminer, grid, voronoi]
  n_frames:
    mdpocket: 2000
    pocketminer: 400
    grid: 1000
    voronoi: 1000
  consensus:
    max_center_dist_A: 5.0
    min_jaccard: 0.30
    min_methods: 2
    min_persistence: 0.20
    merge_jaccard: 0.75     # Post-hoc deduplication of near-duplicate sites (PKT-08)
```

### Step 2 — Preflight Verification (Zero Compute)

Always run `--preflight` first to verify all software, topologies, masks, trajectory files, provenance consistency, and estimated runtime/disk cost:

```bash
python driver.py -c config/my_system.yaml --preflight
```

### Step 3 — Execute the Pipeline

```bash
# Interactive mode (prompts for stage selection, equilibration discard, etc.)
python driver.py -c config/my_system.yaml

# Non-interactive mode (accept all safe defaults — ideal for scripts/servers)
python driver.py -c config/my_system.yaml --yes
```

### Useful Execution Flags

| Flag | Behavior |
|---|---|
| `--preflight` | Verify inputs, provenance & resource estimates without computing |
| `--yes` / `-y` | Run non-interactively using default decisions |
| `--only A,B` | Run only specific stages (e.g. `--only pocket_detection,figures,reports`) |
| `--skip A,B` | Skip specific stages (e.g. `--skip pocket_dynamics,hydration`) |
| `--force` | Recompute stages even if cached outputs exist on disk |
| `--list-analyses` | Print all valid stage names for `--only` / `--skip` |
| `--telegram` | Route interactive prompts & status through Telegram bot |

All stages are **resumable**: if interrupted (`Ctrl+C`), simply re-run the same command to continue from the last completed stage.

---

## 7. Output Layout

Every run writes cleanly under `results/<system_name>/`:

```text
results/<system_name>/
├── config_resolved.yaml         Effective configuration used for the run
├── findings.json                Complete structured findings log (ERROR / WARN / INFO)
├── status.json                  Live stage/progress tracker
├── view_all_pockets.{pml,cxc}   Interactive PyMOL / ChimeraX scripts (all pockets)
├── view_highlights.{pml,cxc}    Interactive PyMOL / ChimeraX scripts (top highlights)
├── RESULTADOS/
│   ├── 05_global_dynamics/      Joint PCA & DCCM
│   ├── 06_clustering/           Conformational clusters
│   ├── 08_pockets/              consensus/ (sites_*.txt, global_sites.txt/json),
│   │                            per_detector/ (raw auditable outputs)
│   ├── 09_pocket_dynamics/      Derived opening coordinate series
│   ├── 10_figures/              All PNG/PDF figures & PyMOL renders
│   ├── 11_reweighting/          1D and 2D GaMD PMF data
│   ├── 12_reports/              00_highlights, 01_metodologia, 02_resultados,
│   │                            03_hallazgos, 04_decisiones (.md / .docx / .pdf)
│   ├── 13_tables/               Publication tables (CSV & Markdown)
│   └── 14_representatives/      Cluster & max-open pocket PDB structures
├── CONTROL_CALIDAD/
│   ├── 01_provenance/           Provenance audit & preflight JSON
│   ├── 02_preprocessing/        Stripped solute & stride-10 full trajectories + .cpptraj
│   ├── 03_quality_control/      Thermo, structural, metal-site & hydration QC
│   ├── 04_gamd_qc/              GaMD boost diagnostics
│   └── 07_convergence/          Convergence metrics
└── scratch/                     Temporary detector working files
```

---

## 8. Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `ModuleNotFoundError: No module named 'mdcryptic'` when running `pytest` | `tests/test_amby_adapter.py` expects repo root on `PYTHONPATH` | Run `PYTHONPATH=. pytest -v tests` from the repository root |
| `ModuleNotFoundError: No module named 'mdcryptic'` when running `driver.py` | Invoked `driver.py` from outside the repository root | `cd Crypta` before running `python driver.py ...` |
| `cpptraj` not found in preflight | Main Conda env not activated | Run `conda activate mdcryptic` (or your AmberTools env) |
| `PocketMiner: env 'pocketminer'` not found (Miniforge/Mambaforge) | Preflight scans `~/miniconda3/envs` and `~/anaconda3/envs` | Symlink: `mkdir -p ~/miniconda3/envs && ln -s ~/miniforge3/envs/pocketminer ~/miniconda3/envs/pocketminer` |
| TensorFlow CUDA `libcudart.so.11.0` warnings in PocketMiner | Machine lacks CUDA 11.2 runtime (normal on CPU-only hosts) | Safe to ignore, or run with `CUDA_VISIBLE_DEVICES=""` to force CPU cleanly |
| PDF report generation skipped (`weasyprint` fails to load `libgobject`/`libpango`) | Missing OS-level Cairo/Pango libraries | Install Debian/Ubuntu packages listed in [Section 1](#1-system-prerequisites) |
| `PML-00` PyMOL not available | No working `pymol` binary in `PATH` or Conda envs | `conda create -n pymol -c conda-forge pymol-open-source` or set `figures.pymol_binary` in YAML |
| `mdpocket` fails on very long directory paths | Known `fpocket 4.x` ~100-char buffer limit | Handled automatically by `runner.py` via relative `pdb_list.txt` paths; keep `scratch` path reasonably short |
