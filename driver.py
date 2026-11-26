#!/usr/bin/env python3
"""
MD_CRYPTIC_ANALYSIS — driver.

    python driver.py --config config/mi_sistema.yaml --preflight
    python driver.py --config config/mi_sistema.yaml
    python driver.py --config config/mi_sistema.yaml --yes

Filosofia del driver, en tres reglas:

  1. NADA SE CALCULA ANTES DE VERIFICARLO TODO. El preflight comprueba binarios,
     módulos, topologías, máscaras, ficheros de trayectoria y coherencia entre
     brazos, y estima cuánto va a costar. Si algo falta, dice qué análisis queda
     afectado, por qué ese requisito hace falta y cómo conseguirlo.

  2. SE PREGUNTA SÓLO LO QUE ES UNA DECISIÓN. Si el dato está en un fichero, se
     lee. Las preguntas llegan con los números delante y la opción segura por
     defecto, y quedan registradas en el informe de decisiones.

  3. LOS PROBLEMAS SE REPORTAN COMO DATOS. Todo lo que se detecta va al registro
     de hallazgos con su evidencia numérica y, como mucho, una línea de
     comentario. El pipeline no decide por ti si un hallazgo invalida tu estudio.

Es reanudable: las etapas que ya dejaron su salida en disco se saltan, salvo
--force.
"""
from __future__ import annotations

import argparse
import re
import sys
import traceback
from pathlib import Path
from mdcryptic.state import tracker

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from mdcryptic import config as cfgmod                            # noqa: E402
from mdcryptic.config import ANALYSIS_KEYS, ConfigError           # noqa: E402
from mdcryptic.interactive import Interaction
from mdcryptic.util import (BOLD, CYA, DIM, GRN, OFF, RED, YEL, Cpptraj,  # noqa: E402
                            Findings, Log, Timer, ToolError, ensure_dir,
                            human_bytes, human_time, para, rule, table,
                            write_json)

ANALYSIS_HELP = {
    "provenance":       "reconstruye la cadena de simulación y busca incoherencias entre brazos",
    "thermodynamic_qc": "T, P, volumen, densidad y energías, leídas de los md.out",
    "structural_qc":    "RMSD, RMSF, radio de giro, SASA, puentes de H, DSSP",
    "metal_site":       "coordinación del catión: detecta la primera esfera y la sigue",
    "hydration":        "aguas en el bolsillo y en la capa de solvatación",
    "gamd_qc":          "magnitud, anarmonicidad y estacionariedad del boost",
    "gamd_reweight":    "PMF reponderado por cumulantes de 2º orden",
    "global_dynamics":  "PCA en base común a todos los brazos, y DCCM",
    "clustering":       "agrupamiento conformacional y estructuras representativas",
    "convergence":      "RMSF por bloques, contenido cosenoidal, KL, cobertura",
    "pocket_detection": "búsqueda no sesgada de cavidades (lo más caro del pipeline)",
    "pocket_dynamics":  "apertura, volumen y SASA de las cavidades detectadas",
    "representatives":  "extracción de PDB representativos de cada cluster",
    "figures":          "todas las figuras, con rótulos en inglés científico",
    "tables":           "tablas en CSV y Markdown",
    "reports":          "los cuatro informes en .md/.docx/.pdf",
}


# --------------------------------------------------------------------------- #

def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog="driver.py",
        description="Análisis comparativo de dinámica y búsqueda no sesgada de "
                    "bolsillos crípticos sobre trayectorias de Amber.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__)
    p.add_argument("--config", "-c",
                   help="fichero YAML de configuración (obligatorio salvo con "
                        "--list-analyses)")
    p.add_argument("--preflight", action="store_true",
                   help="sólo verificar entradas y estimar coste; no calcular nada")
    p.add_argument("--yes", "-y", action="store_true",
                   help="no preguntar; aceptar todos los valores por defecto")
    p.add_argument("--only", metavar="A,B",
                   help="ejecutar sólo estos análisis (lista separada por comas)")
    p.add_argument("--skip", metavar="A,B",
                   help="saltar estos análisis")
    p.add_argument("--force", action="store_true",
                   help="rehacer las etapas que ya tienen salida en disco")
    p.add_argument("--list-analyses", action="store_true",
                   help="listar los análisis disponibles y salir")
    p.add_argument("--wizard", action="store_true",
                   help="ejecutar el asistente interactivo para crear la configuración y unir trayectorias")
    p.add_argument("--import-amby", metavar="DIR",
                   help="importar silenciosamente un proyecto de Amby y autoconfigurar")
    p.add_argument("--telegram", action="store_true", help="Usa el bot de Telegram para interacción")
    return p.parse_args(argv)



def die(log: Log, msg: str, code: int = 1):
    log.err(msg)
    raise SystemExit(code)


# --------------------------------------------------------------------------- #

def main(argv=None) -> int:
    args = parse_args(argv)

    if args.list_analyses:
        print(table([[k, ANALYSIS_HELP[k]] for k in ANALYSIS_KEYS],
                    ["análisis", "qué hace"]))
        return 0

    if args.wizard:
        import yaml
        from mdcryptic.builder import run_wizard
        
        log = Log(Path("logs/wizard.log"))
        if getattr(args, "telegram", False):
            from mdcryptic.telegram_bot import TelegramInteraction
            ia = TelegramInteraction(assume_yes=False, log=log)
        else:
            ia = Interaction(assume_yes=False, log=log)
        try:
            cfg_dict = run_wizard(ia, log)
        except SystemExit as e:
            return e.code
            
        if cfg_dict is None:
            return 0
            
        sys_name = cfg_dict["system"]["name"]
        out_yaml = Path(f"config/{sys_name}.yaml")
        out_yaml.parent.mkdir(parents=True, exist_ok=True)
        
        with open(out_yaml, "w") as f:
            yaml.dump(cfg_dict, f, sort_keys=False, default_flow_style=False)
            
        print(f"\n{GRN}¡Listo!{OFF} Configuración guardada en {BOLD}{out_yaml}{OFF}")
        print(f"Ahora puedes ejecutar el pipeline así:")
        print(f"  python driver.py --config {out_yaml} --preflight")
        return 0

    if args.import_amby:
        import yaml
        from mdcryptic.amby_adapter import import_from_amby
        
        log = Log(Path("logs/amby_import.log"))
        if getattr(args, "telegram", False):
            from mdcryptic.telegram_bot import TelegramInteraction
            ia = TelegramInteraction(assume_yes=False, log=log)
        else:
            ia = Interaction(assume_yes=False, log=log)
        amby_dir = Path(args.import_amby)
        try:
            cfg_dict = import_from_amby(amby_dir, ia, log)
        except SystemExit as e:
            return e.code
            
        sys_name = cfg_dict["system"]["name"]
        out_yaml = Path(f"config/{sys_name}.yaml")
        out_yaml.parent.mkdir(parents=True, exist_ok=True)
        
        with open(out_yaml, "w") as f:
            yaml.dump(cfg_dict, f, sort_keys=False, default_flow_style=False)
            
        print(f"\n{GRN}¡Listo!{OFF} Configuración importada automáticamente de Amby y guardada en {BOLD}{out_yaml}{OFF}")
        print(f"Ahora puedes ejecutar el pipeline así:")
        print(f"  python driver.py --config {out_yaml} --preflight")
        return 0

    if not args.config:
        print(f"{RED}Falta --config, --wizard o --import-amby.{OFF} Para empezar, usa el asistente interactivo:\n"
              f"  python driver.py --wizard\n"
              f"O si usas Amby:\n"
              f"  python driver.py --import-amby /ruta/a/proyecto", file=sys.stderr)
        return 2

    # ------------------------------------------------------------------ #
    #  configuración
    # ------------------------------------------------------------------ #
    try:
        cfg = cfgmod.load(args.config)
    except ConfigError as e:
        print(f"{RED}{BOLD}{e}{OFF}", file=sys.stderr)
        return 2

    ensure_dir(cfg.results_dir)
    tracker.set_filepath(cfg.results_dir / "status.json")
    tracker.update(system=cfg.name, stage="Inicialización", progress="0%", details="Cargando entorno...")
    
    log = Log(cfg.root / "logs" / f"{cfg.name}.log")
    # Con log: cada WARN/ERROR se ve EN EL MOMENTO en que ocurre. Antes iba
    # log=None y un detector podia fallar (PKT-11) sin dejar rastro en consola:
    # el hallazgo solo existia en findings.json y era facil no verlo nunca.
    f = Findings(log=log)
    
    if getattr(args, "telegram", False):
        from mdcryptic.telegram_bot import TelegramInteraction
        ia = TelegramInteraction(assume_yes=args.yes, log=log, system_name=cfg.name)
    else:
        ia = Interaction(assume_yes=args.yes, log=log)

    log.raw("")
    log.raw(rule(f"MD_CRYPTIC_ANALYSIS  ·  {cfg.name}", "═"))
    log.detail(f"config      {cfg.path}")
    log.detail(f"resultados  {cfg.results_dir}")
    log.detail(f"modo        {'no interactivo' if ia.assume_yes else 'interactivo'}")

    # selección de análisis por línea de órdenes
    if args.only:
        want = {s.strip() for s in args.only.split(",")}
        bad = want - set(ANALYSIS_KEYS)
        if bad:
            die(log, f"--only nombra análisis que no existen: {sorted(bad)}\n"
                     f"        los válidos son: {', '.join(ANALYSIS_KEYS)}")
        # Figuras, tablas e informes no calculan nada: PINTAN lo que calcularon
        # los demás. Pedirlos solos dejaría el contexto vacío y saldrían figuras
        # en blanco, que es justo el fallo que parece un bug y no lo es. Se
        # reactivan sus fuentes de datos, que están cacheadas y se releen del
        # disco en vez de recalcularse.
        PRESENTATION = {"figures", "tables", "reports"}
        DATA_FOR_PRESENTATION = [
            "provenance", "thermodynamic_qc", "structural_qc", "metal_site",
            "hydration", "gamd_qc", "gamd_reweight", "global_dynamics",
            "clustering", "convergence", "pocket_detection", "pocket_dynamics",
            "representatives",
        ]
        pulled = []
        if want & PRESENTATION:
            for k in DATA_FOR_PRESENTATION:
                if k not in want:
                    want.add(k)
                    pulled.append(k)
        for k in ANALYSIS_KEYS:
            cfg.d["analyses"][k] = k in want
        if pulled:
            log.info("--only pidió etapas de presentación: se reactivan sus fuentes "
                     "de datos (están cacheadas, se releen del disco)")
            log.detail(", ".join(pulled))
    if args.skip:
        for s in args.skip.split(","):
            s = s.strip()
            if s not in ANALYSIS_KEYS:
                die(log, f"--skip nombra un análisis que no existe: '{s}'")
            cfg.disable(s)

    # ------------------------------------------------------------------ #
    #  PREFLIGHT
    # ------------------------------------------------------------------ #
    from mdcryptic.preflight import Preflight
    from mdcryptic.provenance import Provenance

    log.raw("")
    log.raw(rule("1. Verificación de entradas"))
    pf = Preflight(cfg, f, log)
    pf.check_software()
    if not pf.cpptraj:
        log.raw("")
        for c in pf.fatal_failures:
            log.err(c.name)
            log.detail(c.detail)
            if c.fix:
                log.raw(para("Cómo arreglarlo: " + c.fix, indent="        "))
        return 3
    pf.check_topologies()
    pf.check_masks()
    pf.check_target_sets()
    pf.check_reference()

    log.raw("")
    log.raw(pf.software_table())

    # --- fallos duros --------------------------------------------------
    if pf.fatal_failures:
        log.raw("")
        log.raw(rule("No puedo continuar", "═"))
        for c in pf.fatal_failures:
            log.err(f"{c.name}" + (f"  ({c.found})" if c.found else ""))
            if c.detail:
                log.raw(para(c.detail, indent="        "))
            if c.fix:
                log.raw("")
                log.raw(para(f"{BOLD}Cómo arreglarlo:{OFF} {c.fix}", indent="        "))
            log.raw("")
        return 4

    # --- fallos blandos: se puede seguir, pero con menos --------------
    soft = pf.soft_failures
    if soft:
        log.raw("")
        log.raw(rule("Faltan cosas que no son imprescindibles"))
        for c in soft:
            blocked = ", ".join(c.blocks) or "nada crítico"
            log.warn(f"{c.name}  →  afecta a: {blocked}")
            if c.detail:
                log.raw(para(c.detail, indent="        "))
            if c.fix:
                log.raw(para(f"{DIM}arreglo: {c.fix}{OFF}", indent="        "))
        log.raw("")
        if not ia.confirm("Continuar sin eso?", default=True,
                          why="lo que falta sólo desactiva métodos concretos"):
            log.info("Abortado a petición tuya. Instala lo que falta y vuelve a lanzar.")
            return 0
        # desactivar los métodos de detección cuyos requisitos faltan
        blocked_methods = {c.blocks[0].split(": ")[1] for c in soft
                           if c.blocks and c.blocks[0].startswith("pocket_detection: ")}
        if blocked_methods:
            keep = [m for m in cfg["pockets"]["methods"] if m not in blocked_methods]
            cfg.d["pockets"]["methods"] = keep
            f.warn("PRE-00", f"métodos de detección desactivados por falta de "
                             f"requisitos: {', '.join(sorted(blocked_methods))}",
                   detail=("Los sitios que dependieran sólo de esos métodos no "
                           "aparecerán, y los que aparezcan lo harán con menos métodos "
                           "de respaldo de los previstos."),
                   evidence={"métodos activos": ", ".join(keep) or "ninguno"})

    # ------------------------------------------------------------------ #
    #  PROCEDENCIA
    # ------------------------------------------------------------------ #
    log.raw("")
    log.raw(rule("2. Procedencia de las trayectorias"))
    prov = Provenance(cfg, f, log, pf.cpptraj)
    prov.read()
    prov.check()
    log.raw("")
    log.raw(prov.arm_table())
    log.raw("")
    log.raw(prov.chain_table())
    write_json(cfg.stage_dir("01_provenance") / "provenance.json", prov.to_dict())

    if f.n_error:
        log.raw("")
        log.raw(rule("Incoherencias graves en los datos", "═"))
        for x in f.by_severity("ERROR"):
            log.err(f"[{x.code}] {x.title}")
            log.raw(para(x.detail, indent="        "))
            if x.evidence:
                log.raw(table([[k, v] for k, v in x.evidence.items()], align="lr"))
            if x.comment:
                log.raw(para(f"{DIM}{x.comment}{OFF}", indent="        "))
            log.raw("")
        if not ia.confirm("Seguir de todas formas?", default=False,
                          why="hay errores que suelen invalidar la comparación"):
            log.info("Abortado. Los hallazgos están en el registro; corrige y relanza.")
            f.to_json(cfg.stage_dir("01_provenance") / "findings_preflight.json")
            return 5

    warns = f.by_severity("WARN")
    if warns:
        log.raw("")
        log.raw(rule("Avisos sobre la comparabilidad de los brazos"))
        for x in warns:
            log.warn(f"[{x.code}] {x.title}")
            log.raw(para(x.detail.split("\n\n")[0], indent="        "))
            if x.comment:
                log.raw(para(f"{DIM}→ {x.comment}{OFF}", indent="        "))
            log.raw("")

    # ------------------------------------------------------------------ #
    #  SELECCIÓN DE ANÁLISIS
    # ------------------------------------------------------------------ #
    log.raw("")
    log.raw(rule("3. Qué se va a calcular"))
    if not ia.assume_yes:
        sel = ia.multiselect(
            "Análisis a ejecutar (todos activos por defecto)",
            [(k, ANALYSIS_HELP[k], cfg.enabled(k)) for k in ANALYSIS_KEYS],
            why="por defecto se ejecuta todo")
        for k in ANALYSIS_KEYS:
            cfg.d["analyses"][k] = k in sel
    cascaded = cfg.resolve_analysis_deps()
    if cascaded:
        log.warn("estos análisis se apagan porque dependen de otros que apagaste:")
        for c in cascaded:
            log.detail(f"  - {c}")

    active = [k for k in ANALYSIS_KEYS if cfg.enabled(k)]
    if not active:
        log.info("No queda ningún análisis activo. Nada que hacer.")
        return 0

    if cfg.enabled("pocket_detection") and not ia.assume_yes:
        methods = ia.multiselect(
            "Métodos de detección de bolsillos",
            [(m, {"mdpocket": "alpha-spheres sobre el ensemble; el estándar para "
                              "bolsillos crípticos. Es el más lento de los cuatro",
                  "pocketminer": "red neuronal; ve sitios que aún no están abiertos. "
                                 "Necesita su propio entorno con TensorFlow",
                  "grid": "rejilla de sondas con enterramiento por rayos; auditable "
                          "parámetro a parámetro",
                  "voronoi": "teselación de Delaunay; encuentra huecos enterrados sin "
                             "boca. Es el más rápido"}[m],
              True) for m in cfg["pockets"]["methods"]],
            why="cuantos más métodos, más fiable el consenso")
        cfg.d["pockets"]["methods"] = methods
        if not methods:
            cfg.disable("pocket_detection")
            cfg.disable("pocket_dynamics")
            log.warn("sin métodos de detección: se desactivan pocket_detection y "
                     "pocket_dynamics")

    # ------------------------------------------------------------------ #
    #  COSTE
    # ------------------------------------------------------------------ #
    log.raw("")
    log.raw(rule("4. Coste estimado"))
    pf.estimate(prov.arms)
    log.raw("")
    log.raw(pf.cost_table())
    log.raw("")
    for sev, title, expl in pf.resource_verdict():
        (log.warn if sev == "WARN" else log.info)(title)
        if expl:
            log.raw(para(expl, indent="        "))
    write_json(cfg.stage_dir("01_provenance") / "preflight.json", pf.to_dict())

    over = pf.total_seconds / 3600.0 > float(cfg["resources"]["max_wall_hours"])
    if over and not ia.assume_yes:
        choice = ia.choose(
            "La estimación supera tu presupuesto de tiempo. Qué hago?",
            [("reducir los frames de la detección",
              "es la etapa que domina; bajar sus frames reduce el coste casi "
              "proporcionalmente y sólo cuesta resolución estadística en la "
              "persistencia de los sitios"),
             ("seguir igual", "aceptar la estimación tal cual"),
             ("abortar", "salir sin calcular nada, para ajustar el config a mano")],
            default=0)
        if choice == "abortar":
            return 0
        if choice.startswith("reducir"):
            for m in list(cfg["pockets"]["n_frames"]):
                cur = int(cfg["pockets"]["n_frames"][m])
                cfg.d["pockets"]["n_frames"][m] = ia.ask_int(
                    f"frames para '{m}'", max(50, cur // 2), lo=10, hi=100000)
            pf.costs.clear()
            pf.estimate(prov.arms)
            log.raw("")
            log.raw(pf.cost_table())

    cfg.dump(cfg.results_dir / "config_resolved.yaml")

    if args.preflight:
        log.raw("")
        log.ok("Preflight completo. No se calculó nada.")
        log.detail(f"config efectivo -> {cfg.results_dir / 'config_resolved.yaml'}")
        log.detail(f"procedencia     -> {cfg.stage_dir('01_provenance')}")
        f.to_markdown(cfg.stage_dir("01_provenance") / "findings_preflight.md")
        f.to_json(cfg.stage_dir("01_provenance") / "findings_preflight.json")
        log.raw("")
        log.raw(f.terminal_summary())
        return 0

    log.raw("")
    if not ia.confirm(f"Lanzar {len(active)} análisis "
                      f"(~{human_time(pf.total_seconds)})?", default=True):
        log.info("Abortado.")
        return 0

    # ------------------------------------------------------------------ #
    #  EJECUCIÓN
    # ------------------------------------------------------------------ #
    ctx: dict = {"provenance": prov, "preflight": pf.to_dict(), "figures": {}}
    try:
        rc = run_pipeline(cfg, f, log, ia, pf, prov, ctx, force=args.force)
    except KeyboardInterrupt:
        log.raw("")
        log.warn("Interrumpido. Lo hecho hasta aquí queda en results/; "
                 "relanza el mismo comando para continuar donde iba.")
        return 130
    except ToolError as e:
        log.raw("")
        log.err("Un programa externo falló y no se puede continuar:")
        log.raw(para(str(e), indent="        "))
        return 6
    except Exception:                                             # noqa: BLE001
        log.raw("")
        log.err("Error inesperado. Traza completa:")
        log.raw(traceback.format_exc())
        return 7

    # ------------------------------------------------------------------ #
    #  CIERRE
    # ------------------------------------------------------------------ #
    log.raw("")
    log.raw(rule("Hallazgos", "═"))
    log.raw(f.terminal_summary())
    f.to_markdown(cfg.stage_dir("12_reports") / "03_hallazgos_resumen.md")
    f.to_json(cfg.results_dir / "findings.json")
    log.raw("")
    log.raw(rule("Terminado", "═"))
    log.detail(f"resultados  {cfg.results_dir}")
    log.detail(f"informes    {cfg.stage_dir('12_reports')}")
    log.detail(f"figuras     {cfg.stage_dir('10_figures')}")
    log.detail(f"hallazgos   {f.n_error} error · {f.n_warn} aviso · "
               f"{len(f) - f.n_error - f.n_warn} info")
    return rc


# --------------------------------------------------------------------------- #

def run_pipeline(cfg, f, log, ia, pf, prov, ctx, force=False) -> int:
    cp = pf.cpptraj
    figs = ctx["figures"]

    # --- preprocesado ---------------------------------------------------
    log.raw("")
    log.raw(rule("5. Preprocesado"))
    from mdcryptic.preprocess import Preprocessor
    pre = Preprocessor(cfg, f, log, cp)
    armdata = pre.run(force=force)
    ctx["preprocess"] = pre.to_dict()
    ctx["armdata"] = armdata

    # --- QC termodinámico -----------------------------------------------
    thermo = None
    if cfg.enabled("thermodynamic_qc"):
        log.raw("")
        log.raw(rule("6. QC termodinámico"))
        from mdcryptic.qc import ThermoQC
        thermo = ThermoQC(cfg, f, log)
        ctx["thermo_summary"] = thermo.run(prov)
        ctx["thermo_series"] = thermo.series

    # --- QC estructural --------------------------------------------------
    structural = {}
    if cfg.enabled("structural_qc"):
        log.raw("")
        log.raw(rule("7. QC estructural"))
        from mdcryptic.qc import StructuralQC
        sq = StructuralQC(cfg, f, log, cp)
        structural = sq.run(armdata, force=force)
        sq.run_regions(armdata, force=force)
        ctx["structural"] = structural

    # --- sitio del metal --------------------------------------------------
    metal = {}
    if cfg.enabled("metal_site") and cfg.masks.get("metal"):
        log.raw("")
        log.raw(rule("8. Sitio del metal"))
        from mdcryptic.qc import MetalSiteQC
        mq = MetalSiteQC(cfg, f, log, cp)
        metal = mq.run(armdata, force=force)
        ctx["metal"] = metal

    # --- QC del boost ------------------------------------------------------
    gstats = {}
    if cfg.enabled("gamd_qc") and cfg.gamd_arms:
        log.raw("")
        log.raw(rule("9. QC del boost de GaMD"))
        from mdcryptic.gamd import GamdQC, Reweighter
        gq = GamdQC(cfg, f, log)
        gstats = gq.run(armdata)
        ctx["gamd_stats"] = gstats
        rw = Reweighter(cfg, f, log)
        ctx["ess"] = {k: rw.effective_sample_size(armdata[k].dV[armdata[k].valid_slice()])
                      for k in gstats}
        log.raw("")
        log.raw(gq.table_text())

    # --- descarte de ventana -----------------------------------------------
    log.raw("")
    log.raw(rule("10. Ventana válida"))
    from mdcryptic.discard import DiscardDecider
    dd = DiscardDecider(cfg, f, log, ia)
    props = dd.analyse(armdata, structural, metal)
    dd.decide(armdata, props)
    ctx["discard"] = dd.decisions
    if gstats:
        # la estadística del boost cambia si se descartó ventana: se recalcula
        from mdcryptic.gamd import GamdQC
        gstats = GamdQC(cfg, f, log).run(armdata)
        ctx["gamd_stats"] = gstats

    # --- dinámica global ----------------------------------------------------
    pca = None
    if cfg.enabled("global_dynamics"):
        log.raw("")
        log.raw(rule("11. Dinámica global"))
        from mdcryptic.dynamics import GlobalDynamics
        gd = GlobalDynamics(cfg, f, log, cp)
        pca = gd.run_pca(armdata)
        gd.run_dccm(armdata)
        gd.group_correlations(cfg["target_sets"])
        ctx["pca"] = pca
        ctx["dccm"] = gd.dccm

    # --- clustering ----------------------------------------------------------
    if cfg.enabled("clustering"):
        log.raw("")
        log.raw(rule("12. Clustering"))
        from mdcryptic.dynamics import Clustering
        cl = Clustering(cfg, f, log, cp)
        ctx["clustering"] = cl.run(armdata)

    # --- convergencia ---------------------------------------------------------
    if cfg.enabled("convergence"):
        log.raw("")
        log.raw(rule("13. Convergencia"))
        from mdcryptic.convergence import Convergence
        cv = Convergence(cfg, f, log, cp)
        ctx["convergence"] = cv.run(armdata, pca)

    # --- bolsillos -------------------------------------------------------------
    sites = {}
    if cfg.enabled("pocket_detection"):
        log.raw("")
        log.raw(rule("14. Detección de bolsillos"))
        from mdcryptic.pockets.consensus import Consensus
        from mdcryptic.pockets.detect import PocketDetection

        # Numeración canónica + referencias anatómicas, ANTES de reportar nada:
        # el mapa {resid_topologia -> resid_canonico} sale de alinear la
        # secuencia de la topología contra la WT canónica, y corrige de raíz
        # los desplazamientos por Met0/tags que rompían el cruce con A-F.
        canon, refs = _canonical_and_refs(cfg, f, log, armdata)
        ctx["canonical_map"] = canon
        ctx["anatomy_refs"] = refs

        pd_ = PocketDetection(cfg, f, log, cp, pf.tools)
        results = pd_.run(armdata, force=force)
        ctx["detections"] = results
        con = Consensus(cfg, f, log, canon=canon)
        sites = con.build(results)
        ctx["sites"] = sites
        for arm in sites:
            log.raw("")
            log.raw(f"{BOLD}sitios en '{arm}' (numeracion LOCAL de este brazo){OFF}")
            log.raw(con.table_text(arm))

        # Emparejamiento entre brazos. La numeración del consenso es interna de
        # cada brazo: sin este paso, cualquier comparación entre brazos por
        # número de sitio compara bolsillos distintos.
        from mdcryptic.pockets.crossarm import CrossArm
        xa = CrossArm(cfg, f, log, canon=canon, refs=refs)
        gsites = xa.build(sites)
        ctx["global_sites"] = gsites
        ctx["crossarm"] = xa
        if gsites:
            log.raw("")
            log.raw(f"{BOLD}sitios GLOBALES (el mismo bolsillo en cada brazo){OFF}")
            log.raw(xa.table_text(sites))

        # Salida cruda de cada detector, sin pasar por el consenso.
        from mdcryptic.pockets.export import DetectorExport
        # Numero de residuos de proteina, para dimensionar los perfiles por
        # residuo de cada detector. Sale de la mascara declarada, no de una
        # constante: el ultimo numero que aparece en ':1-168' es 168.
        _nums = re.findall(r"\d+", str(cfg.masks.get("protein", ":1-500")))
        n_res_prot = max((int(x) for x in _nums), default=500)
        dx = DetectorExport(cfg, f, log)
        ctx["detector_profiles"] = dx.run(results, armdata, n_res_prot)
        ctx["detector_per_frame"] = dx.per_frame

        ctx["pocketminer_scores"] = {
            arm: next((r.residue_scores for r in rs if r.method == "pocketminer"), None)
            for arm, rs in results.items()}

    # --- dinámica de bolsillos ---------------------------------------------------
    gsites = ctx.get("global_sites") or []
    if cfg.enabled("pocket_dynamics") and gsites:
        log.raw("")
        log.raw(rule("15. Dinámica de los bolsillos detectados"))
        from mdcryptic.pocket_dynamics import PocketDynamics
        # Solo hace falta el PRIMER frame, que es la estructura de referencia
        # sobre la que se decide que pares de residuos estan en contacto. Cargar
        # la trayectoria entera para leer un frame son cientos de MB de RAM que
        # no se usan.
        from mdcryptic.traj import read_netcdf, read_prmtop
        base = cfg.baseline_arm
        top = read_prmtop(armdata[base].solute_top)
        xyz, _ = read_netcdf(armdata[base].solute_traj, frames=slice(0, 1))
        pdy = PocketDynamics(cfg, f, log, cp)
        pdy.derive_coords(gsites, xyz[0], top.res_index, top.res_names)
        ctx["pocket_series"] = pdy.measure(armdata, force=force)
        ctx["site_geometry"] = pdy.geometry

    # --- hidratacion --------------------------------------------------------------
    if cfg.enabled("hydration"):
        log.raw("")
        log.raw(rule("15b. Hidratación"))
        from mdcryptic.qc import HydrationQC
        hq = HydrationQC(cfg, f, log, cp)
        ctx["hydration"] = hq.run(armdata, gsites, force=force)

    # --- estructuras representativas -----------------------------------------------
    if cfg.enabled("representatives"):
        log.raw("")
        log.raw(rule("15c. Estructuras representativas"))
        from mdcryptic.qc import Representatives
        rp = Representatives(cfg, f, log, cp)
        ctx["representatives"] = rp.run(armdata, ctx.get("clustering"),
                                        ctx.get("pocket_series"))

    # --- reweighting -------------------------------------------------------------
    if cfg.enabled("gamd_reweight") and gstats:
        log.raw("")
        log.raw(rule("16. Reponderación"))
        ctx.update(_reweight(cfg, f, log, armdata, structural, ctx))

    # --- figuras -------------------------------------------------------------------
    if cfg.enabled("figures"):
        log.raw("")
        log.raw(rule("17. Figuras"))
        from mdcryptic.figures import Figures
        F = Figures(cfg, log, armdata=armdata, provenance=prov)
        figs["provenance"] = F.fig_provenance(prov)
        if ctx.get("thermo_series"):
            figs["thermo"] = F.fig_thermo(ctx["thermo_series"])
        if structural:
            figs["rmsd"] = F.fig_rmsd(structural, armdata)
            figs["rmsf"] = F.fig_rmsf(structural)
            figs["global"] = F.fig_global(structural, armdata)
        if gstats:
            figs["gamd"] = F.fig_gamd(gstats, armdata)
        if pca is not None:
            figs["pca"] = F.fig_pca(pca, armdata)
        if ctx.get("dccm"):
            figs["dccm"] = F.fig_dccm(ctx["dccm"])
        if ctx.get("pmf1d"):
            figs["pmf"] = F.fig_pmf(ctx["pmf1d"])
        if ctx.get("pmf2d"):
            figs["pmf2d"] = F.fig_pmf2d(ctx["pmf2d"])
        if ctx.get("convergence"):
            figs["convergence"] = F.fig_convergence(ctx["convergence"])
        if ctx.get("clustering"):
            figs["clusters"] = F.fig_clusters(ctx["clustering"], armdata)
        if sites:
            figs["sites"] = F.fig_sites(sites, gsites)
        if gsites:
            figs["global_sites"] = F.fig_global_sites(gsites, sites)
            figs["site_lining"] = F.fig_site_residues(gsites, sites)
        prof = ctx.get("detector_profiles") or {}
        if prof:
            order = list(cfg["pockets"]["methods"])
            for i, meth in enumerate(order, 1):
                if any(meth in (prof.get(a) or {}) for a in prof):
                    figs[f"detector_{meth}"] = F.fig_detector(
                        meth, ctx.get("detections") or {}, armdata, prof,
                        ctx.get("detector_per_frame") or {}, n=i)
            figs["detector_agreement"] = F.fig_detector_agreement(prof, armdata)
        pms = {k: v for k, v in (ctx.get("pocketminer_scores") or {}).items()
               if v is not None}
        if pms:
            figs["pocketminer"] = F.fig_pocketminer_map(pms, armdata)
        if ctx.get("pocket_series"):
            figs["opening"] = F.fig_opening(ctx["pocket_series"], armdata)
        if ctx.get("metal"):
            figs["metal"] = F.fig_metal(ctx["metal"], armdata)
        if ctx.get("hydration"):
            figs["hydration"] = F.fig_hydration(ctx["hydration"], armdata, gsites)

        # --- renders de estructura con PyMOL ---------------------------------
        if gsites:
            from mdcryptic.render import PyMolRenderer
            rnd = PyMolRenderer(cfg, f, log)
            if rnd.available():
                log.step("renders de estructura con PyMOL")
                base = cfg.baseline_arm
                ref_pdb = cfg.stage_dir("14_representatives") / "reference.pdb"
                if not ref_pdb.is_file():
                    ensure_dir(ref_pdb.parent)
                    ad = armdata[base]
                    cp.run_script(
                        f"# estructura de referencia para los renders\n"
                        f"parm {ad.solute_top}\n"
                        f"trajin {ad.solute_traj} 1 1\n"
                        f"trajout {ref_pdb} pdb\n"
                        f"go\nquit\n",
                        ref_pdb.parent, "reference_pdb")
                # Sitios GLOBALES: sus etiquetas son las mismas que las de las
                # figuras y las de los ficheros de apertura e hidratacion, asi
                # que el render y las series hablan del mismo bolsillo.
                top_sites = gsites
                panels = rnd.render_overview(ref_pdb, top_sites)
                extremes = rnd.render_site_extremes(top_sites)
                if panels:
                    figs["structure"] = rnd.compose(panels, extremes, top_sites)
                if extremes:
                    f.info("PML-03", f"{len(extremes)} renders de sitio abierto",
                           detail=("Para cada sitio, el frame mas abierto de su "
                                   "coordenada de apertura, con la superficie de la "
                                   "cavidad. Es la estructura que se llevaria a un "
                                   "acoplamiento molecular."),
                           evidence={"directorio": str(rnd.outdir),
                                     "ficheros": len(extremes)})
            else:
                f.warn("PML-00", "PyMOL no esta disponible: sin renders de estructura",
                       detail=("Los renders muestran DONDE esta cada sitio sobre la "
                               "proteina, que ninguna figura de series temporales "
                               "puede dar. El resto del analisis no se ve afectado."),
                       evidence={"buscado en": "PATH y envs de conda"},
                       comment="conda install -c conda-forge pymol-open-source")

        # Una figura por numero: se borran las que dejaron corridas anteriores
        # con otra numeracion, para que 10_figures/ no tenga dos "figura 13".
        F.prune(keep_extra=["fig16_structure"])

    # --- tablas -----------------------------------------------------------------------
    if cfg.enabled("tables"):
        log.raw("")
        log.raw(rule("18. Tablas"))
        _tables(cfg, log, prov, ctx)

    # --- informes ---------------------------------------------------------------------
    if cfg.enabled("reports"):
        log.raw("")
        log.raw(rule("19. Informes"))
        from mdcryptic.reports import Reports
        Reports(cfg, f, log, ia).build(ctx)

    return 0


# --------------------------------------------------------------------------- #

def _reweight(cfg, f, log, armdata, structural, ctx) -> dict:
    """
    PMF de las observables disponibles, reponderando los brazos GaMD.

    Se reponderan las observables que existan para todos los brazos, de modo que
    las curvas sean comparables: un PMF reponderado frente a un histograma crudo
    de otra observable no dice nada.
    """
    import numpy as np
    from mdcryptic.gamd import Reweighter
    rw = Reweighter(cfg, f, log)
    out = {"pmf1d": {}, "pmf2d": {}}
    outdir = ensure_dir(cfg.stage_dir("11_reweighting"))

    # observables 1D del QC estructural
    for name, col, unit in (("Ca RMSD", 2, "Å"), ("Radius of gyration", 1, "Å")):
        key = "rmsd" if "RMSD" in name else "rgyr"
        curves = {}
        for arm, d in (structural or {}).items():
            a = d.get(key)
            if a is None or getattr(a, "ndim", 0) != 2 or a.shape[1] <= col:
                continue
            ad = armdata[arm]
            sl = ad.valid_slice()
            y = a[:, col][sl]
            dv = ad.dV[sl] if ad.dV is not None else None
            p = rw.pmf_1d(y, dv, name, arm, unit=unit)
            p.save(outdir / f"pmf_{key}_{arm}.dat")
            curves[arm] = p
        if curves:
            out["pmf1d"][name] = curves

    # PMF 2D sobre PC1-PC2, que es donde se ve la topología del paisaje
    pca = ctx.get("pca")
    if pca is not None and pca.projections:
        for arm, p in pca.projections.items():
            ad = armdata[arm]
            dv = ad.dV[ad.valid_slice()] if ad.dV is not None else None
            n = min(p.shape[0], dv.size if dv is not None else p.shape[0])
            g = rw.pmf_2d(p[:n, 0], p[:n, 1], dv[:n] if dv is not None else None,
                          "PC1 (Å)", "PC2 (Å)", arm)
            g.save(outdir / f"pmf2d_pca_{arm}.npz")
            out["pmf2d"][arm] = g

    # coordenadas de apertura de los bolsillos detectados
    series = ctx.get("pocket_series") or {}
    # Orden por sitio global (G2 antes que G10) y no alfabetico, para que los
    # cuatro que se reponderan sean los cuatro mejor soportados y no los que
    # empiezan por '1'. Ahora que las coordenadas son las mismas en todos los
    # brazos, cada PMF lleva una curva por brazo y la comparacion es legitima.
    def _gkey(nm: str):
        # Primero la mejor coordenada de cada sitio (OC1), luego la segunda...:
        # las tres coordenadas de un mismo sitio miden la misma apertura, asi
        # que reponderar las tres deja fuera a tres bolsillos distintos.
        m = re.match(r"^G(\d+)_OC(\d+)", nm)
        return (0, int(m.group(2)), int(m.group(1))) if m else (1, 0, 0)

    names = sorted({k.replace("__series", "") for d in series.values() for k in d
                    if k.endswith("__series") and "_CA" in k},
                   key=lambda nm: (_gkey(nm), nm))[:4]
    for nm in names:
        curves = {}
        for arm, d in series.items():
            y = d.get(f"{nm}__series")
            if y is None:
                continue
            ad = armdata[arm]
            dv = ad.dV[ad.valid_slice()] if ad.dV is not None else None
            n = min(y.size, dv.size if dv is not None else y.size)
            p = rw.pmf_1d(y[:n], dv[:n] if dv is not None else None, nm, arm, unit="Å")
            p.save(outdir / f"pmf_{nm}_{arm}.dat")
            curves[arm] = p
        if curves:
            out["pmf1d"][nm] = curves
    log.ok(f"PMF -> {outdir}")
    return out


def _canonical_and_refs(cfg, f, log, armdata):
    """
    Mapa canónico de residuos + bolsillos de referencia anatómicos.

    El mapa se construye UNA vez, del prmtop del soluto del brazo baseline (los
    brazos de un sistema comparten proteína), y se guarda en
    08_pockets/consensus/canonical_map.json para auditoría y para los scripts
    de visualización. Si el alineamiento falla, se sigue sin mapa: todo se
    reporta en numeración de topología y queda declarado en los hallazgos.
    """
    from mdcryptic.pockets.anatomy import load_reference_pockets
    from mdcryptic.pockets.canonical import KRAS_WT_SEQ, build_canonical_map
    from mdcryptic.traj import read_prmtop

    canon = None
    if cfg.get("anatomy", "canonical_numbering", default=True):
        base = cfg.baseline_arm
        seq = cfg.get("anatomy", "canonical_sequence", default=None) or KRAS_WT_SEQ
        try:
            top = read_prmtop(armdata[base].solute_top)
            canon = build_canonical_map(top.res_names, seq,
                                        source=str(armdata[base].solute_top))
        except Exception as e:                                    # noqa: BLE001
            log.warn(f"mapa canónico: no se pudo construir ({str(e)[:120]})")
        if canon is None:
            f.warn("PKT-09", "sin mapa canónico de residuos: se reporta la "
                             "numeración de la topología",
                   detail=("La secuencia de la topología no alineó (>60 % de identidad) "
                           "contra la canónica. Si el sistema no es KRAS, declara "
                           "anatomy.canonical_sequence en el config. Sin mapa, el cruce "
                           "con las referencias anatómicas A-F usa resids de topología y "
                           "puede estar desplazado (Met0/tags)."))
        else:
            off = ("constante "
                   f"{canon.offset:+d}" if canon.offset is not None else "NO constante")
            f.info("PKT-09", f"numeración canónica por alineamiento: desplazamiento {off}, "
                             f"identidad {100 * canon.identity:.1f}% "
                             f"({canon.n_aligned} residuos alineados)",
                   detail=("Todas las tablas e informes de bolsillos traducen los resid de "
                           "la topología a la numeración canónica WT antes de comparar con "
                           "las referencias anatómicas. Los mismatches del alineamiento "
                           "deben ser exactamente las mutaciones del constructo: si "
                           "aparece uno inesperado, revisa la topología."),
                   evidence={"mutaciones vistas": ", ".join(
                       f"{m['aa_canon']}{m['resid_canon']}{m['aa_top']}"
                       for m in canon.mismatches) or "ninguna (WT)",
                       "resids sin canónico": len(canon.unmapped)})
            write_json(cfg.stage_dir("08_pockets") / "consensus" / "canonical_map.json",
                       canon.as_dict())

    refs = load_reference_pockets(cfg.root,
                                  cfg.get("anatomy", "family", default="KRAS"),
                                  cfg.get("anatomy", "reference_file", default=None))
    if not refs:
        f.warn("PKT-10", "sin bolsillos de referencia anatómicos: la clasificación "
                         "difusa queda vacía",
               detail=("No se encontró config/anatomies/"
                       f"{cfg.get('anatomy', 'family', default='KRAS')}_pockets.yaml. "
                       "Los bolsillos se reportan igual, pero sin Match_Principal ni "
                       "clasificación (Conocido/Híbrido/Críptico Parcial/Nuevo)."))
    return canon, refs


def _tables(cfg, log, prov, ctx):
    """Tablas en CSV y Markdown, para pegar directamente en un manuscrito."""
    import csv
    outdir = ensure_dir(cfg.stage_dir("13_tables"))

    def dump(name, headers, rows):
        with open(outdir / f"{name}.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(headers)
            w.writerows(rows)
        md = ["| " + " | ".join(str(h) for h in headers) + " |",
              "|" + "|".join("---" for _ in headers) + "|"]
        md += ["| " + " | ".join("" if c is None else str(c) for c in r) + " |"
               for r in rows]
        (outdir / f"{name}.md").write_text("\n".join(md) + "\n", encoding="utf-8")
        log.ok(f"tabla {name}")

    dump("tabla1_sistema",
         ["brazo", "rol", "tipo", "ns", "frames", "ps/frame", "ensemble", "T (K)",
          "topologia", "12-6-4", "t inicial (ps)", "t final (ps)"],
         [[k, a.role, a.kind, f"{a.length_ns:.1f}", a.n_frames, a.dt_ps, a.ensemble,
           a.temperature, a.topology_path.name,
           {True: "si", False: "no", None: "?"}[a.topology_has_1264],
           a.t_start_ps, a.t_end_ps] for k, a in prov.arms.items()])

    g = ctx.get("gamd_stats") or {}
    if g:
        dump("tabla2_boost",
             ["brazo", "frames", "dV_total", "sd", "dV_dihedral", "sd", "dV_suma",
              "sd", "max", "kT", "gamma", "deriva %"],
             [[k, s.n, round(s.mean_total, 3), round(s.sd_total, 3),
               round(s.mean_dih, 3), round(s.sd_dih, 3), round(s.mean_sum, 3),
               round(s.sd_sum, 3), round(s.max_sum, 2), round(s.mean_sum_kT, 2),
               round(s.gamma_sum, 4), round(100 * s.drift_frac, 1)]
              for k, s in g.items()])

    canon = ctx.get("canonical_map")
    sites = ctx.get("sites") or {}
    rows = []
    for arm, S in sites.items():
        for s in S:
            best = ""
            if s.overlaps:
                nm, ov = max(s.overlaps.items(), key=lambda kv: kv[1]["jaccard"])
                best = f"{nm} (J={ov['jaccard']})" if ov["jaccard"] > 0.05 else ""
            rows.append([arm, s.site_id, ";".join(s.methods), len(s.methods),
                         round(100 * s.persistence, 1), round(s.volume_mean, 1),
                         round(s.volume_sd, 1), round(s.volume_p90, 1),
                         round(s.crypticity, 3), len(s.core_lining),
                         ";".join(str(r) for r in s.core_lining),
                         canon.fmt(s.core_lining, sep=";") if canon else "",
                         best,
                         " ".join(f"{x:.2f}" for x in s.center)])
    if rows:
        dump("tabla3_sitios",
             ["brazo", "sitio_local", "metodos", "n_metodos", "persistencia %",
              "V medio A3", "sd", "V p90", "criptidad", "n_residuos",
              "revestimiento_topologia", "revestimiento_canonico",
              "solapa con", "centro"], rows)

    # Tabla 5: el mismo bolsillo brazo a brazo. La tabla 3 numera los sitios
    # DENTRO de cada brazo y esa numeracion no es comparable entre brazos; esta
    # sí lo es, y es la que hay que citar al comparar cMD con GaMD.
    gs = ctx.get("global_sites") or []
    xa = ctx.get("crossarm")
    if gs and xa is not None:
        arms = list(sites)
        head = ["sitio_global", "n_brazos", "metodos", "n_metodos"]
        for a in arms:
            head += [f"{a}: sitio_local", f"{a}: persistencia %",
                     f"{a}: V medio A3", f"{a}: criptidad"]
        head += ["criptidad max", "n_residuos",
                 "revestimiento_topologia", "revestimiento_canonico",
                 "clasificacion", "match_principal", "match_secundario",
                 "overlap_principal", "cobertura_ref %", "solapa con", "centro"]
        grows = []
        for g in gs:
            best = ""
            if g.overlaps:
                nm, ov = max(g.overlaps.items(), key=lambda kv: kv[1]["jaccard"])
                if ov["jaccard"] > 0.05:
                    best = f"{nm} (J={ov['jaccard']})"
            ann = getattr(g, "anatomy", None)
            m1 = ann.match_principal if ann else ""
            ov1 = ann.per_ref.get(m1, {}).get("overlap", "") if (ann and m1) else ""
            cov1 = ann.per_ref.get(m1, {}).get("cov_ref", "") if (ann and m1) else ""
            r = [g.label, g.n_arms, ";".join(g.methods), g.max_methods]
            for a in arms:
                if a in g.members:
                    r += [g.site_id(a), round(100 * g.persistence(a), 1),
                          round(g.volume(a), 1), round(g.crypticity(a), 3)]
                else:
                    r += ["", "", "", ""]
            r += [round(max((g.crypticity(a) for a in g.arms), default=0), 3),
                  len(g.core_lining),
                  ";".join(str(x) for x in g.core_lining),
                  canon.fmt(g.core_lining, sep=";") if canon else "",
                  ann.classification if ann else "",
                  m1, (ann.match_secundario if ann else ""),
                  ov1, (round(100 * cov1, 1) if cov1 != "" else ""),
                  best,
                  " ".join(f"{x:.2f}" for x in g.center)]
            grows.append(r)
        dump("tabla5_sitios_globales", head, grows)

    cv = ctx.get("convergence") or {}
    if cv:
        import numpy as np
        dump("tabla4_convergencia",
             ["brazo", "CV RMSF bloques %", "cos PC1", "cos PC2", "cos PC3",
              "KL/KL_azar", "nuevo ultimo bloque %"],
             [[k, round(100 * r.rmsf_block_cv, 1) if np.isfinite(r.rmsf_block_cv) else None,
               round(r.cosine.get(1, float("nan")), 3),
               round(r.cosine.get(2, float("nan")), 3),
               round(r.cosine.get(3, float("nan")), 3),
               round(r.kl_ratio, 2) if np.isfinite(r.kl_ratio) else None,
               round(100 * r.new_last_block, 1) if np.isfinite(r.new_last_block) else None]
              for k, r in cv.items()])


if __name__ == "__main__":
    raise SystemExit(main())
