# `MD_CRYPTIC_ANALYSIS`

Comparative molecular dynamics (cMD / GaMD) analysis and **unbiased cryptic pocket discovery** pipeline for AMBER trajectories.

All system-specific parameters (topologies, trajectory segments, atom masks, functional regions, target sets) live in a single YAML configuration file. No module inside `mdcryptic/` hardcodes residue numbers, paths, or system names—analyzing a new protein means generating or copying a YAML config and running `driver.py`.

> **Setting up on a new machine?** Follow the complete step-by-step installation, environment, and verification guide in **[`SETUP.md`](SETUP.md)**.
>
> **¿Prefieres español?** La versión original de este README se conserva en [`docs/README_ES.md`](docs/README_ES.md).

---

## Quick Start

```bash
# 1. Clone the repository
git clone git@github.com:Abdiel-BS/Crypta.git
cd Crypta

# 2. Create all required Conda environments (mdcryptic, fpocket4, pocketminer)
./bootstrap.sh

# 3. Activate the main analysis environment
conda activate mdcryptic

# 4. Verify the installation and test suite
./bootstrap.sh --check
PYTHONPATH=. pytest -v tests

# 5. Create a system config (interactive wizard, Amby import, or manual copy)
python driver.py --wizard
#   or: python driver.py --import-amby /path/to/amby_project
#   or: cp config/template.yaml config/my_system.yaml && $EDITOR config/my_system.yaml

# 6. Run preflight verification (checks tools, topologies, masks, provenance & cost)
python driver.py -c config/my_system.yaml --preflight

# 7. Run the full pipeline (resumable; skips already-computed stages unless --force)
python driver.py -c config/my_system.yaml
```

For full manual installation steps, GPU/CPU PocketMiner configuration, PyMOL structural rendering, PDF/DOCX report dependencies, and troubleshooting, see **[`SETUP.md`](SETUP.md)**.

---

## Documentation Map

| If you want to… | Read |
|---|---|
| **Install & configure everything on a new machine** | **[`SETUP.md`](SETUP.md)** |
| Check project status & open engineering notes | [`CHECKPOINT.md`](CHECKPOINT.md) |
| Understand every stage and parameter in detail (ES) | [`TUTORIAL.md`](TUTORIAL.md) |
| Browse theory, formulas & finding codes (Obsidian vault) | [`wiki/00_Index.md`](wiki/00_Index.md) |
| Walk through the workflow interactively | [`notebooks/MD_CRYPTIC_WALKTHROUGH.ipynb`](notebooks/MD_CRYPTIC_WALKTHROUGH.ipynb) |
| Review QC criteria & thresholds | [`docs/QC_REFERENCE.md`](docs/QC_REFERENCE.md) |
| Locate any module, stage, or output folder | [`PROJECT_MAP.md`](PROJECT_MAP.md) or `python graphify.py query "<topic>"` |
| Read the original Spanish README | [`docs/README_ES.md`](docs/README_ES.md) |

---

## Core Design Principles

1. **An `.in` file expresses simulation intent; `md.out` records what actually happened.** Provenance checks read directly from AMBER `md.out` and `gamd.log` files to detect topology mismatches (`prmtop` timestamps), `LENNARD_JONES_CCOEF` (12-6-4) Hamiltonian differences, ensemble/temperature/SHAKE discrepancies, truncated segments, `NaN` energies, timeline gaps/overlaps, and trajectory vs. `gamd.log` frame mismatches.
2. **Problems are reported as structured data.** Every anomaly is logged in `findings.json` and the reports with a stable code, numerical evidence, and a concise note—the pipeline never silently hides comparability issues.
3. **Unbiased pocket detection.** None of the four pocket detectors receive pre-defined target residues; they scan the entire protein and return lining residues as output. Reference sets (`target_sets` and `config/anatomies/`) are evaluated *a posteriori*.

---

## Pipeline Capabilities

```text
Provenance     Simulation chain reconstruction, cross-arm consistency & GaMD parameter audit
QC             Thermodynamic · Structural (RMSD, RMSF, Rg, SASA, H-bonds, DSSP) · PBC · Metal site · Hydration
GaMD           Boost magnitude (k_B T) · Anharmonicity (gamma) · Stationarity · ESS · 1D/2D cumulant-2 PMF reweighting
Dynamics       Joint-basis PCA across all arms · DCCM · Conformational clustering
Convergence    Block RMSF · Cosine content · KL divergence vs. random partition · Cumulative coverage
Pockets        4 detectors: mdpocket (alpha-spheres) · PocketMiner (GNN) · Probe Grid · Voronoi/Delaunay
               Greedy-leader intra-arm consensus + post-hoc Jaccard deduplication (merge_jaccard, PKT-08)
               Cross-arm global site tracking (G1, G2, ...) + global Jaccard deduplication
               Canonical WT sequence alignment numbering + fuzzy anatomical annotation
               Derived pocket opening coordinates & per-detector raw auditable exports
Outputs        ~24 publication-style figures · CSV/Markdown tables · PyMOL renders & .pml/.cxc scripts · Reports (.md/.docx/.pdf)
```

---

## Site Numbering & Jaccard Deduplication

* **Local sites (`sites_<arm>.txt`):** Numbered `1, 2, 3…` independently *within each arm*. Site 1 in cMD is **not** necessarily Site 1 in GaMD.
* **Global sites (`global_sites.txt`, `tabla5_sitios_globales.csv`):** [`mdcryptic/pockets/crossarm.py`](mdcryptic/pockets/crossarm.py) matches sites across arms by center distance (`max_center_dist_A`) and lining Jaccard (`min_jaccard`), assigning comparable global IDs **`G1, G2, …`** used across all cross-arm figures, opening coordinates, hydration analyses, and renders.
* **Post-hoc Jaccard redundancy filter (`merge_jaccard`, default `0.75`):** Applied both intra-arm ([`dedupe_sites`](mdcryptic/pockets/consensus.py)) and inter-arm ([`CrossArm._dedupe`](mdcryptic/pockets/crossarm.py)) to merge near-duplicate pockets split by center drift during greedy clustering, logging each merge under finding code `PKT-08`.

---

## Repository Structure

```text
driver.py                  Single CLI entry point (preflight, wizard, Amby import, pipeline)
bootstrap.sh               Automated multi-environment installer & checker
environment.yml            Reproducible Conda specification for the main analysis env
SETUP.md                   Complete step-by-step installation guide (English)
config/
  template.yaml            Fully commented configuration template
  anatomies/               Reference pocket definitions by protein family (e.g., KRAS A–F)
mdcryptic/
  config.py                YAML loading, validation & defaults (including merge_jaccard)
  amberout.py              AMBER md.out and gamd.log parser
  provenance.py            Simulation chain reconstruction & cross-arm audit
  preflight.py             Dependency, topology, mask, and compute-cost verification
  traj.py                  Pure-Python prmtop & NetCDF reader (no pytraj native crashes)
  preprocess.py            Trajectory concatenation, solute stripping, imaging & timelines
  qc.py                    Thermodynamic, structural, metal-site, hydration & representative QC
  gamd.py                  GaMD boost QC & 2nd-order cumulant PMF reweighting
  discard.py               Initial equilibration discard analysis & interactive decision
  dynamics.py              Joint PCA, DCCM & conformational clustering
  convergence.py           Block RMSF, cosine content, KL divergence & coverage
  pockets/                 Detectors (grid, voronoi, mdpocket, pocketminer), consensus,
                           Jaccard deduplication, cross-arm matching, canonical alignment,
                           anatomical annotation & raw per-detector export
  pocket_dynamics.py       Geometry-derived opening coordinates & trajectories
  figures.py / style.py    Matplotlib figure suite
  render.py                Headless PyMOL structural renderer
  visualization.py         Interactive PyMOL (.pml) and ChimeraX (.cxc) script generator
  reports.py               Markdown, DOCX (pandoc), and PDF (weasyprint) report builder
  interactive.py           Rich terminal decision prompts & progress reporting
  telegram_bot.py          Optional Telegram remote interaction (--telegram)
  util.py                  Logging, Findings registry, Cpptraj wrapper & helpers
external/PocketMiner/      Pruned vendor copy of bowman-lab/ae-pocketminer (src/ & models/ only)
tests/                     pytest unit test suite (27 tests)
wiki/                      Theory & metrics documentation (Obsidian vault)
docs/                      QC reference, Spanish README, and archived tutorial campaign
notebooks/                 Interactive Jupyter walkthrough
graphify.py                Queryable project dependency graph (build / query)
migrate_layout.py          Migrates legacy result trees to the two-bucket layout
```

All generated outputs live under `results/<system>/` (gitignored), separated into `RESULTADOS/` (analysis outputs, pockets, figures, tables, reports, representatives) and `CONTROL_CALIDAD/` (provenance, preprocessing, QC, GaMD boost, convergence).
