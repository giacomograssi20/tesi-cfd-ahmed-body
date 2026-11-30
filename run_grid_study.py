#!/usr/bin/env python3
"""
run_grid_study.py — Automatizza lo Studio di Indipendenza dalla Griglia
(Capitolo 2.3 del report): rilancia l'intera pipeline (geometria -> blockMesh
-> snappyHexMesh -> checkMesh -> simpleFoam -> post-processing) una volta per
ogni livello di mesh definito in config.yaml (sezione grid_study), archivia
ogni run in una sottocartella separata, e produce una tabella di confronto
(celle, tempo di simulazione, Cd medio, scostamento %) come la Tabella 2.3.1.

Uso:

    python3 run_grid_study.py --geometry NACA_brake_CAD.stl
    python3 run_grid_study.py --skip-geometry-copy
    python3 run_grid_study.py --skip-geometry-copy --dry-run

I livelli (Fine/Medium/Coarse, o quanti ne servono) si definiscono in
config.yaml sotto "grid_study.levels" — non nel codice.
"""

import argparse
import copy
import re
import shutil
import sys
import time
from pathlib import Path

import yaml

import run_pipeline as rp
from run_pipeline import PipelineError, banner, log, setup_logging, validate_config


# =============================================================================
# Config per livello
# =============================================================================
def apply_level_overrides(base_cfg: dict, level: dict) -> dict:
    """Ritorna una copia della config base con la mesh del livello calcolata
    come perturbazione RELATIVA rispetto alla mesh di riferimento
    (domain.background_cells, mesh.feature_level/surface_levels), cosi la
    sezione grid_study resta valida su qualunque geometria futura."""
    cfg = copy.deepcopy(base_cfg)

    base_cells = base_cfg["domain"]["background_cells"]
    scale = level.get("cell_scale", 1.0)
    # Per indicazione del relatore: nello studio di indipendenza dalla
    # griglia si scala solo la risoluzione nelle direzioni indicate da
    # grid_study.scale_axes (default: x e y), lasciando invariata quella
    # perpendicolare al flusso dove si sviluppa il corpo (qui z, l'altezza
    # dell'aerofreno) — cosi il confronto tra i livelli isola l'effetto
    # della densita di mesh generale senza confonderlo con una risoluzione
    # verticale diversa, che e' quella che influenza di piu y+.
    scale_axes = set(base_cfg["grid_study"].get("scale_axes", ["x", "y", "z"]))
    cfg["domain"]["background_cells"] = {
        axis: (max(1, round(n * scale)) if axis in scale_axes else n)
        for axis, n in base_cells.items()
    }

    cfg["mesh"]["feature_level"] = (
        base_cfg["mesh"]["feature_level"] + level.get("feature_level_delta", 0)
    )
    base_surf = base_cfg["mesh"]["surface_levels"]
    delta = level.get("surface_levels_delta", [0, 0])
    cfg["mesh"]["surface_levels"] = [base_surf[0] + delta[0], base_surf[1] + delta[1]]

    # Un solo run alla volta: niente ParaView automatico per ogni livello,
    # e log separati per livello per non mischiare i tentativi.
    cfg["postprocessing"]["open_paraview"] = False
    return cfg


# =============================================================================
# Pulizia tra un livello e l'altro
# =============================================================================
_TIME_DIR_RE = re.compile(r"^\d+(\.\d+)?$")


def clean_case_for_next_run(case_dir: Path):
    """Rimuove mesh e risultati del run precedente (equivalente a
    foamCleanCase), lasciando intatti 0/, constant/ (tranne polyMesh),
    system/ (i dizionari statici) e la geometria."""
    for item in case_dir.iterdir():
        if item.is_dir() and item.name != "0" and _TIME_DIR_RE.match(item.name):
            shutil.rmtree(item)

    poly_mesh = case_dir / "constant" / "polyMesh"
    if poly_mesh.exists():
        shutil.rmtree(poly_mesh)

    # CRITICO: snappyHexMesh scrive la propria mesh in 0/polyMesh (non in
    # constant/polyMesh), e OpenFOAM da' priorita' alla mesh nella cartella
    # temporale piu' recente rispetto a quella in constant/. Se 0/polyMesh
    # non viene rimosso, un residuo di un tentativo precedente (anche di
    # giorni prima, es. da un test diagnostico manuale) resta "invisibile"
    # dentro 0/ — che il codice sopra esclude apposta dalla pulizia perche'
    # contiene i campi iniziali (U, p, k, omega, nut) — e checkMesh/
    # snappyHexMesh continuano silenziosamente a rileggere QUELLA mesh
    # vecchia invece della mesh fresca appena scritta da blockMesh in
    # constant/polyMesh, indipendentemente da qualunque parametro di
    # dominio o refinement venga cambiato nei tentativi successivi. Questo
    # e' esattamente il bug che ha causato ore di debug apparentemente
    # inconsistente (stesso "Initial mesh: cells:N" identico a ogni
    # tentativo, qualunque fosse la griglia di sfondo configurata).
    zero_poly_mesh = case_dir / "0" / "polyMesh"
    if zero_poly_mesh.exists():
        shutil.rmtree(zero_poly_mesh)

    for name in ("postProcessing",):
        p = case_dir / name
        if p.exists():
            shutil.rmtree(p)

    # Puliamo solo i log dei singoli step (blockMesh.log, snappyHexMesh.log,
    # ecc.), MAI la cartella logs/ intera: il file pipeline_*.log e' il log
    # principale dello studio (banner di ogni livello, "Salto questo
    # livello", ecc.) ed e' ancora attivamente scritto dal logger Python in
    # questo stesso processo — cancellarlo lo rende inaccessibile da questo
    # momento in poi (il file scompare dal filesystem pur restando scritto
    # "nel vuoto" finche' il processo non termina).
    logs_dir = case_dir / "logs"
    if logs_dir.exists():
        for item in logs_dir.iterdir():
            if item.is_file() and not item.name.startswith("pipeline_"):
                item.unlink()

    for name in ("case.foam", "coefficient.txt", "andamento_cd_convergito.png"):
        p = case_dir / name
        if p.exists():
            p.unlink()


# =============================================================================
# Archiviazione di un run completato
# =============================================================================
def archive_run(case_dir: Path, dest_dir: Path):
    """Copia l'intero run (condizioni iniziali, mesh, campi risolti, log,
    grafico) in dest_dir, cosi il run successivo puo ripulire il caso senza
    perdere nulla, e l'archivio resta un caso OpenFOAM completo e riapribile."""
    dest_dir.mkdir(parents=True, exist_ok=True)

    zero_dir = case_dir / "0"
    if zero_dir.exists():
        shutil.copytree(zero_dir, dest_dir / "0", dirs_exist_ok=True)

    poly_mesh = case_dir / "constant" / "polyMesh"
    if poly_mesh.exists():
        shutil.copytree(poly_mesh, dest_dir / "constant" / "polyMesh", dirs_exist_ok=True)

    for item in case_dir.iterdir():
        if item.is_dir() and item.name != "0" and _TIME_DIR_RE.match(item.name):
            shutil.copytree(item, dest_dir / item.name, dirs_exist_ok=True)

    for name in ("postProcessing", "logs"):
        src = case_dir / name
        if src.exists():
            shutil.copytree(src, dest_dir / name, dirs_exist_ok=True)

    for name in (
        "case.foam", "coefficient.txt", "andamento_cd_convergito.png",
    ):
        src = case_dir / name
        if src.exists():
            shutil.copy2(src, dest_dir / name)

    for rel in ("system/blockMeshDict", "system/snappyHexMeshDict"):
        src = case_dir / rel
        if src.exists():
            (dest_dir / "system").mkdir(exist_ok=True)
            shutil.copy2(src, dest_dir / "system" / src.name)


# =============================================================================
# Estrazione metriche per il confronto
# =============================================================================
# parse_cell_count e' condivisa con run_pipeline.py (rp.parse_cell_count),
# nessuna copia locale.


def run_one_level(level: dict, base_cfg: dict, case_dir: Path, geometry_stl: Path,
                   dry_run: bool) -> dict:
    name = level["name"]
    banner(f"GRID INDEPENDENCE STUDY — livello '{name}'")

    level_cfg = apply_level_overrides(base_cfg, level)
    result = {"name": name, "cells": None, "sim_time_s": None, "cd_medio": None,
              "checkmesh_metrics": None, "yplus_avg": None, "yplus_max": None, "ok": False}

    clean_case_for_next_run(case_dir)

    retry_cfg = level_cfg["mesh"]["checkmesh_retry"]
    background_bump = base_cfg["grid_study"].get("checkmesh_retry_background_bump", 1.0)
    retry_bump = {"feature_level": 0, "surface_levels": [0, 0], "location_candidate": 0}
    background_scale = 1.0
    checkmesh_log_path = case_dir / level_cfg["logging"]["log_dir"] / "checkMesh.log"
    snappy_log_path = case_dir / level_cfg["logging"]["log_dir"] / "snappyHexMesh.log"
    attempt_cfg = level_cfg

    for attempt in range(1, retry_cfg["max_retries"] + 2):
        log.info("--- Tentativo di meshing #%d (livello %s) ---", attempt, name)

        # Pulizia ad OGNI tentativo, non solo a inizio livello: se
        # snappyHexMesh crasha a meta' (com'e' capitato spesso su questa
        # geometria), puo' lasciare una mesh parziale in 0/polyMesh senza
        # completare il rientro in constant/polyMesh (tipico di -overwrite
        # interrotto). Senza questa pulizia, il tentativo successivo
        # rilegge silenziosamente la mesh vecchia/parziale invece di quella
        # fresca appena scritta da blockMesh, con risultati diagnostici
        # fuorvianti (stesso numero di celle "iniziali" a ogni tentativo,
        # indipendentemente dalla griglia di sfondo effettivamente
        # configurata per quel tentativo).
        poly_mesh = case_dir / "constant" / "polyMesh"
        if poly_mesh.exists():
            shutil.rmtree(poly_mesh)
        zero_poly_mesh = case_dir / "0" / "polyMesh"
        if zero_poly_mesh.exists():
            shutil.rmtree(zero_poly_mesh)

        attempt_cfg = copy.deepcopy(level_cfg)
        if background_scale != 1.0:
            attempt_cfg["domain"]["background_cells"] = {
                axis: max(1, round(n * background_scale))
                for axis, n in level_cfg["domain"]["background_cells"].items()
            }
            log.info(
                "  celle di sfondo aumentate x%.2f rispetto al livello base (per facilitare la transizione)",
                background_scale,
            )

        domain = rp.compute_domain(attempt_cfg, geometry_stl)
        log.info(
            "Dominio [m]: x=[%.5f, %.5f] y=[%.5f, %.5f] z=[%.5f, %.5f]  celle di sfondo=%dx%dx%d",
            domain["xmin"], domain["xmax"], domain["ymin"], domain["ymax"],
            domain["zmin"], domain["zmax"], domain["xcells"], domain["ycells"], domain["zcells"],
        )
        rp.render_field_templates(attempt_cfg, case_dir)
        rp.render_templates(attempt_cfg, domain, case_dir, retry_bump)
        rp.step_surface_features(attempt_cfg, case_dir, dry_run)
        rp.step_blockmesh(attempt_cfg, case_dir, dry_run)

        try:
            rp.step_snappyhexmesh(attempt_cfg, case_dir, dry_run)
        except rp.PipelineError as exc:
            if dry_run:
                raise
            if rp.is_location_in_mesh_error(snappy_log_path):
                violations = [
                    f"  - locationInMesh (candidato #{retry_bump['location_candidate']}) "
                    "non e' risultato interno alla mesh generata"
                ]
            else:
                # Qualunque altro crash di snappyHexMesh (es. SIGFPE durante
                # il feature refinement, tipico su geometrie sottili con
                # mesh di sfondo troppo rada per il refinement richiesto)
                # viene trattato come segnale che questa combinazione non e'
                # praticabile, non come errore fatale: si riprova con
                # refinement locale e celle di sfondo aumentate, esattamente
                # come per le violazioni di checkMesh.
                log.warning(
                    "  snappyHexMesh si e' interrotto in modo anomalo (non locationInMesh): %s\n"
                    "  Log completo: %s", exc, snappy_log_path,
                )
                violations = ["  - snappyHexMesh interrotto in modo anomalo (vedi log per dettagli)"]
        else:
            violations = rp.step_checkmesh(attempt_cfg, case_dir, dry_run)

        if dry_run or not violations:
            break
        log.warning("Mesh non accettabile per il livello %s:\n%s", name, "\n".join(violations))
        if attempt >= retry_cfg["max_retries"] + 1:
            log.error(
                "Livello '%s': numero massimo di tentativi di meshing raggiunto. "
                "Salto questo livello, controllare config.yaml.", name
            )
            return result
        retry_bump["feature_level"] += retry_cfg["bump_feature_level_by"]
        retry_bump["location_candidate"] += 1
        retry_bump["surface_levels"] = [
            retry_bump["surface_levels"][0] + retry_cfg["bump_surface_levels_by"][0],
            retry_bump["surface_levels"][1] + retry_cfg["bump_surface_levels_by"][1],
        ]
        if background_bump > 1.0:
            background_scale *= background_bump

    level_cfg = attempt_cfg  # i valori effettivamente usati per la mesh accettata

    if not dry_run and checkmesh_log_path.exists():
        text = checkmesh_log_path.read_text(encoding="utf-8", errors="ignore")
        result["cells"] = rp.parse_cell_count(text)
        result["checkmesh_metrics"] = rp.parse_checkmesh_log(text)

    # end_time: priorita al valore specifico del livello (level["end_time"]),
    # altrimenti quello globale in simulation.end_time, altrimenti nessuna
    # modifica a controlDict (resta il valore che c'e' gia).
    level_end_time = level.get("end_time", level_cfg["simulation"].get("end_time"))
    if not dry_run:
        rp.set_controldict_end_time(case_dir, level_end_time)

    t0 = time.perf_counter()
    rp.step_simplefoam(level_cfg, case_dir, dry_run)
    result["sim_time_s"] = time.perf_counter() - t0

    yplus = rp.step_yplus_check(level_cfg, case_dir, dry_run)
    if yplus:
        result["yplus_avg"] = yplus.get("yplus_avg")
        result["yplus_max"] = yplus.get("yplus_max")

    rp.step_postprocess(level_cfg, case_dir, dry_run)
    postprocess_log = case_dir / level_cfg["logging"]["log_dir"] / "postprocess.log"
    if not dry_run and postprocess_log.exists():
        text = postprocess_log.read_text(encoding="utf-8", errors="ignore")
        summary = rp.parse_postprocess_summary(text)
        result["cd_medio"] = summary["media_cd"]

    if not dry_run:
        archive_run(case_dir, case_dir / base_cfg["grid_study"]["output_dir"] / name)
        log.info("Run '%s' archiviato in %s", name, case_dir / base_cfg["grid_study"]["output_dir"] / name)

    result["ok"] = True
    return result


# =============================================================================
# Tabella di confronto finale
# =============================================================================
def build_summary_table(results: list, threshold_pct: float) -> str:
    valid = [r for r in results if r["ok"] and r["cd_medio"] is not None]
    if not valid:
        return "Nessun livello ha prodotto un Cd medio valido: impossibile costruire la tabella."

    # ordina dal piu fine (piu celle) al piu grossolano, come Tabella 2.3.1
    valid_sorted = sorted(valid, key=lambda r: (r["cells"] or 0), reverse=True)
    reference_cd = valid_sorted[0]["cd_medio"]

    lines = []
    lines.append("| Parametro | " + " | ".join(r["name"] for r in valid_sorted) + " |")
    lines.append("|---" * (len(valid_sorted) + 1) + "|")

    lines.append("| Numero di celle | " + " | ".join(
        f"{r['cells']:,}" if r["cells"] else "n/d" for r in valid_sorted) + " |")

    lines.append("| Tempo di simulazione [s] | " + " | ".join(
        f"{r['sim_time_s']:.0f}" if r["sim_time_s"] else "n/d" for r in valid_sorted) + " |")

    lines.append("| Cd medio | " + " | ".join(f"{r['cd_medio']:.6f}" for r in valid_sorted) + " |")

    if any(r.get("yplus_avg") is not None for r in valid_sorted):
        lines.append("| y+ medio | " + " | ".join(
            f"{r['yplus_avg']:.4f}" if r.get("yplus_avg") is not None else "n/d"
            for r in valid_sorted) + " |")

    scost_cells = []
    for r in valid_sorted:
        if r is valid_sorted[0]:
            scost_cells.append("-")
        else:
            pct = (r["cd_medio"] - reference_cd) / reference_cd * 100
            flag = " (sotto soglia)" if abs(pct) < threshold_pct else " (sopra soglia)"
            scost_cells.append(f"{pct:+.2f}%{flag}")
    lines.append("| Scostamento vs. mesh piu fine | " + " | ".join(scost_cells) + " |")

    return "\n".join(lines)


# =============================================================================
# Main
# =============================================================================
def main():
    parser = argparse.ArgumentParser(description="Grid Independence Study automatizzato.")
    parser.add_argument("--geometry", type=str, default=None)
    parser.add_argument("--config", type=str, default="config.yaml")
    parser.add_argument("--skip-geometry-copy", action="store_true")
    parser.add_argument("--U_inf", type=float, default=None, help="Sovrascrive flow.U_inf di config.yaml per tutti i livelli di questo run")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    with open(args.config, encoding="utf-8") as f:
        base_cfg = yaml.safe_load(f)
    validate_config(base_cfg)

    config_U_inf = base_cfg["flow"]["U_inf"]
    if args.U_inf is not None:
        base_cfg["flow"]["U_inf"] = args.U_inf

    if "grid_study" not in base_cfg or not base_cfg["grid_study"].get("levels"):
        raise PipelineError(
            "config.yaml non contiene una sezione 'grid_study' con almeno un livello. "
            "Vedi l'esempio in config.yaml (Fine/Medium/Coarse)."
        )

    case_dir = Path(base_cfg["project"]["case_dir"]).resolve()
    setup_logging(case_dir / base_cfg["logging"]["log_dir"])

    banner("GRID INDEPENDENCE STUDY — avvio")
    log.info("Livelli da eseguire: %s", ", ".join(l["name"] for l in base_cfg["grid_study"]["levels"]))
    if args.U_inf is not None:
        log.info(
            "--U_inf %.3f da riga di comando: sovrascrive %.3f di config.yaml per tutti i livelli.",
            args.U_inf, config_U_inf,
        )

    if not args.skip_geometry_copy:
        if not args.geometry:
            raise PipelineError("Specificare --geometry oppure --skip-geometry-copy.")
        geometry_src = Path(args.geometry).resolve()
        if not geometry_src.exists():
            raise PipelineError(f"File di geometria non trovato: {geometry_src}")
        geometry_stl = rp.step_copy_geometry(base_cfg, case_dir, geometry_src)
    else:
        geometry_stl = case_dir / "constant" / "triSurface" / f"{base_cfg['project']['geometry_name']}.stl"
        if not geometry_stl.exists():
            raise PipelineError(f"--skip-geometry-copy richiesto ma {geometry_stl} non esiste.")
        log.info("Geometria riutilizzata: %s", geometry_stl)

    results = []
    for level in base_cfg["grid_study"]["levels"]:
        result = run_one_level(level, base_cfg, case_dir, geometry_stl, args.dry_run)
        results.append(result)

    banner("GRID INDEPENDENCE STUDY — riepilogo")
    threshold = base_cfg["grid_study"].get("convergence_threshold_pct", 1.0)
    table = build_summary_table(results, threshold)
    log.info("\n%s", table)

    if not args.dry_run:
        summary_path = case_dir / base_cfg["grid_study"]["output_dir"] / "grid_study_summary.md"
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        summary_path.write_text(
            "# Grid Independence Study — riepilogo\n\n" + table + "\n\n"
            f"Soglia di riferimento per lo scostamento: {threshold}% "
            "(confrontato contro la mesh piu fine del gruppo).\n\n"
            "Ogni run completo (mesh, campi, log) e archiviato nella sua "
            "sottocartella, es. `grid_study_runs/Coarse/`.\n",
            encoding="utf-8",
        )
        log.info("Tabella salvata anche in %s", summary_path)

    banner("GRID INDEPENDENCE STUDY — completato")


if __name__ == "__main__":
    try:
        main()
    except PipelineError as exc:
        log.error("\n%s", exc)
        sys.exit(1)
