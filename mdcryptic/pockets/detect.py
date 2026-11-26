"""Orquestador de alto nivel: corre los metodos elegidos sobre todos los brazos."""
from __future__ import annotations

from pathlib import Path

import numpy as np

from ..util import (Cpptraj, Findings, Log, Timer, ToolError, ensure_dir,
                    human_time, read_json, which, write_json)
from .base import (Cavity, DetectionResult, FrameSampler, write_frame_pdbs,
                   write_reference_pdb, write_subset_traj)
from .runner import (load_frames, run_internal_detector, run_mdpocket,
                     run_pocketminer)


class PocketDetection:
    def __init__(self, cfg, findings: Findings, log: Log, cp: Cpptraj, tools: dict):
        self.cfg = cfg
        self.f = findings
        self.log = log
        self.cp = cp
        self.tools = tools
        self.outdir = ensure_dir(cfg.stage_dir("08_pockets"))
        self.scratch = ensure_dir(cfg.scratch_dir / "pockets")
        self.results: dict[str, list[DetectionResult]] = {}

    # ------------------------------------------------------------------ #

    def detector_mask(self) -> str:
        """
        Que atomos ven los detectores.

        Por defecto solo la proteina: con el ligando dentro, su sitio queda
        ocupado y no se detecta, y se pierde el mejor control positivo que hay.
        """
        m = self.cfg.masks
        if self.cfg.get("pockets", "include_ligand", default=False):
            parts = [m["protein"]] + [m[k] for k in ("ligand", "metal") if m.get(k)]
            return "|".join(f"({p})" for p in parts)
        return m["protein"]

    # ------------------------------------------------------------------ #

    def _cached(self, arm: str, meth: str) -> DetectionResult | None:
        """
        Relee una deteccion ya hecha desde su detections.json.

        La deteccion es la etapa mas cara del pipeline, y rehacer solo las
        figuras o los informes es una operacion frecuente. Sin esta cache,
        `--only figures` volveria a lanzar los cuatro detectores.
        """
        p = self.outdir / arm / meth / "detections.json"
        if not p.is_file():
            return None
        try:
            d = read_json(p)
            cavs = [Cavity(**c) for c in d["cavities"]]
            scores = None
            sp = p.parent / "residue_scores.npy"
            if sp.is_file():
                scores = np.load(sp)
            return DetectionResult(
                method=d["method"], arm=d["arm"], n_frames=int(d["n_frames"]),
                frame_indices=np.asarray(d["frame_indices"], dtype=int),
                cavities=cavs, residue_scores=scores, grid=d.get("grid"),
                meta=d.get("meta", {}))
        except Exception:                                        # noqa: BLE001
            return None

    def run(self, armdata: dict, methods: list[str] | None = None,
            force: bool = False) -> dict:
        methods = methods if methods is not None else list(self.cfg["pockets"]["methods"])
        if not methods:
            self.log.warn("no hay metodos de deteccion activos: se salta")
            return {}
        sampler = FrameSampler(armdata, self.log)
        mask = self.detector_mask()
        nf_cfg = self.cfg["pockets"]["n_frames"]
        nprocs = int(self.cfg["resources"]["n_procs"])

        self.f.info(
            "PKT-10", f"deteccion de bolsillos con {len(methods)} metodo(s): "
                      f"{', '.join(methods)}",
            detail=("Los detectores reciben la seleccion de atomos indicada y ninguna lista "
                    "de residuos. Los conjuntos de interes previo (target_sets) se usan solo "
                    "despues, para medir solapamiento."),
            evidence={"mascara que ven los detectores": mask,
                      "frames por metodo": {m: nf_cfg.get(m) for m in methods},
                      "procesos": nprocs})

        for arm, ad in armdata.items():
            self.results[arm] = []
            for meth in methods:
                n = int(nf_cfg.get(meth, 1000))
                idx = sampler.indices(arm, n)
                if idx.size == 0:
                    continue
                cached = None if force else self._cached(arm, meth)
                if cached is not None and cached.n_frames >= min(n, idx.size):
                    self.log.info(f"{meth} sobre '{arm}': ya calculado, se relee "
                                  f"({len(cached.cavities)} detecciones)")
                    self.results[arm].append(cached)
                    continue
                self.log.step(f"{meth} sobre '{arm}': {idx.size} frames")
                try:
                    with Timer() as t:
                        res = self._dispatch(meth, arm, ad, idx, mask, nprocs)
                except ToolError as e:
                    self.f.warn(
                        "PKT-11", f"el detector '{meth}' fallo en el brazo '{arm}'",
                        detail=("El resto de metodos siguen. Un sitio que se pierda por "
                                "esto aparecera con menos metodos de los previstos en el "
                                "consenso, asi que conviene tenerlo en cuenta al leer la "
                                "columna 'n'."),
                        evidence={"error": str(e)[:600]})
                    continue
                except Exception as e:                            # noqa: BLE001
                    self.f.warn("PKT-12", f"el detector '{meth}' fallo en '{arm}'",
                                detail=str(e)[:600])
                    continue
                res.meta["wall_seconds"] = t.elapsed
                self.results[arm].append(res)
                nc = len(res.cavities)
                self.log.ok(f"{meth}/{arm}: {nc} detecciones en {t}")
                self.f.info(
                    "PKT-13", f"{meth} sobre '{arm}': {nc} detecciones en "
                              f"{res.n_frames} frames",
                    evidence={"frames analizados": res.n_frames,
                              "detecciones": nc,
                              "cavidades por frame (media)":
                                  round(nc / max(1, res.n_frames), 2),
                              "tiempo de calculo": human_time(t.elapsed)})
                self._dump(res)
        return self.results

    # ------------------------------------------------------------------ #

    # Traduccion de los nombres del YAML a los argumentos de cada detector. El
    # YAML usa nombres con unidades explicitas (min_volume_A3) porque lo edita
    # una persona; las funciones usan nombres cortos. La traduccion vive aqui,
    # en un solo sitio, en vez de repartir alias por el codigo.
    _PARAM_MAP = {
        "grid": {"spacing": "spacing", "probe_radius": "probe",
                 "min_volume_A3": "min_volume", "burial_min": "burial_min",
                 "ray_length_A": "ray_len", "lining_cutoff_A": "lining_cut",
                 "ray_tolerance_A": "ray_tolerance", "margin_A": "margin"},
        "voronoi": {"min_sphere_A": "min_sphere", "max_sphere_A": "max_sphere",
                    "min_volume_A3": "min_volume", "lining_cutoff_A": "lining_cut",
                    "burial_cutoff_A": "burial_cut", "burial_min_atoms": "burial_min",
                    "cluster_eps_A": "cluster_eps"},
    }

    def _params(self, meth: str) -> dict:
        raw = dict(self.cfg["pockets"].get(meth) or {})
        mapping = self._PARAM_MAP.get(meth)
        if mapping is None:
            return raw
        out, unknown = {}, []
        for k, v in raw.items():
            if k in mapping:
                out[mapping[k]] = v
            else:
                unknown.append(k)
        if unknown:
            self.f.warn(
                "PKT-14", f"pockets.{meth} tiene claves que ese detector no usa: "
                          f"{', '.join(sorted(unknown))}",
                detail=("Se ignoran. Si esperabas que cambiaran algo, revisa el nombre "
                        "en config/template.yaml: los parametros validos de este detector "
                        f"son {', '.join(sorted(mapping))}."),
                evidence={"claves ignoradas": ", ".join(sorted(unknown)),
                          "claves validas": ", ".join(sorted(mapping))})
        return out

    def _dispatch(self, meth: str, arm: str, ad, idx: np.ndarray, mask: str,
                  nprocs: int) -> DetectionResult:
        wd = ensure_dir(self.scratch / arm / meth)
        params = self._params(meth)

        if meth in ("grid", "voronoi"):
            sub = wd / f"{arm}_{meth}_subset.nc"
            sub, sub_top = write_subset_traj(self.cp, ad.solute_top, ad.solute_traj,
                                             sub, mask, idx, f"{arm}_{meth}")
            coords, elems, res_index, _ = load_frames(sub_top, sub, "*")
            params.pop("binary", None)
            return run_internal_detector(meth, coords, elems, res_index, params,
                                         nprocs, arm, self.log, idx)

        if meth == "mdpocket":
            binary = params.pop("binary", None) or self.tools.get("mdpocket") \
                or which("mdpocket")
            if not binary:
                raise ToolError(["mdpocket"], 127, "", "mdpocket no encontrado")
            sub = wd / f"{arm}_md_subset.nc"
            sub, sub_top = write_subset_traj(self.cp, ad.solute_top, ad.solute_traj,
                                             sub, mask, idx, f"{arm}_mdpocket")
            ref = wd / f"{arm}_ref.pdb"
            if not ref.is_file():
                write_reference_pdb(self.cp, sub_top, sub, ref, "*", 1)
            coords, _, res_index, _ = load_frames(sub_top, sub, "*")
            pdb_dir = write_frame_pdbs(self.cp, sub_top, sub,
                                       ensure_dir(wd / "frames"), f"{arm}_mdp")
            return run_mdpocket(binary, ref, sub, wd, arm, coords.shape[0], idx,
                                params, coords[0], res_index, self.log,
                                pdb_dir=pdb_dir)

        if meth == "pocketminer":
            py = self.tools.get("pocketminer_python")
            repo = params.get("repo") or self.tools.get("pocketminer_repo")
            ckpt = self.tools.get("pocketminer_ckpt")
            if not (py and repo and ckpt):
                raise ToolError(["pocketminer"], 127, "",
                                "faltan el entorno, el repositorio o los pesos de PocketMiner")
            # El runner corre con cwd en scratch/: una ruta relativa del config
            # (repo: external/PocketMiner) deja de resolver alli y la red muere
            # con ModuleNotFoundError. Se anclan a la raiz del proyecto.
            def _abs(p):
                p = Path(p)
                return str(p if p.is_absolute() else (self.cfg.root / p).resolve())
            repo, ckpt = _abs(repo), _abs(ckpt)
            sub = wd / f"{arm}_pm_subset.nc"
            sub, sub_top = write_subset_traj(self.cp, ad.solute_top, ad.solute_traj,
                                             sub, self.cfg.masks["protein"], idx,
                                             f"{arm}_pm")
            coords, _, res_index, res_names = load_frames(sub_top, sub, "*")
            return run_pocketminer(py, str(repo), ckpt, wd, self.cp,
                                   sub_top, sub, "*",
                                   np.arange(coords.shape[0]), arm, params,
                                   coords[0], res_index, res_names, self.log)

        raise ValueError(f"metodo desconocido: {meth}")

    # ------------------------------------------------------------------ #

    def _dump(self, res: DetectionResult):
        d = ensure_dir(self.outdir / res.arm / res.method)
        write_json(d / "detections.json",
                   {"method": res.method, "arm": res.arm, "n_frames": res.n_frames,
                    "frame_indices": res.frame_indices.tolist(),
                    "meta": res.meta,
                    "grid": res.grid,
                    "cavities": [c.as_dict() for c in res.cavities]})
        if res.residue_scores is not None:
            np.save(d / "residue_scores.npy", res.residue_scores)
            np.savetxt(d / "residue_scores_mean.dat",
                       np.column_stack([np.arange(1, res.residue_scores.shape[1] + 1),
                                        res.residue_scores.mean(axis=0),
                                        res.residue_scores.std(axis=0),
                                        res.residue_scores.max(axis=0)]),
                       header="residuo  score_medio  sd  score_maximo\n"
                              "# probabilidad por residuo de participar en un bolsillo "
                              "criptico, promediada sobre los frames muestreados",
                       fmt="%10.5g")
        if res.cavities:
            rows = np.array([[c.frame, *c.center, c.volume, c.score, len(c.lining)]
                             for c in res.cavities])
            np.savetxt(d / "cavities.dat", rows,
                       header="frame  cx  cy  cz  volumen[A^3]  score  n_residuos",
                       fmt="%12.4f")
