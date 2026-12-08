"""
run_pipeline.py — Automazione end-to-end del workflow CFD (geometria -> blockMesh
-> snappyHexMesh -> simpleFoam -> post-processing) per lo studio aerodinamico.
"""

import argparse
import copy
import csv
import logging
import re
import shutil
import struct
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import yaml
from jinja2 import Environment, FileSystemLoader

SCRIPT_DIR = Path(__file__).resolve().parent
log = logging.getLogger("pipeline")


# =============================================================================
# Utility di logging
# =============================================================================
def setup_logging(log_dir: Path) -> Path:
    log_dir.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_file = log_dir / f"pipeline_{timestamp}.log"

    log.setLevel(logging.DEBUG)
    log.handlers.clear()

    console = logging.StreamHandler(sys.stdout)
    console.setLevel(logging.INFO)
    console.setFormatter(logging.Formatter("%(message)s"))
    log.addHandler(console)

    file_handler = logging.FileHandler(log_file, encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    log.addHandler(file_handler)

    return log_file


def banner(title: str):
    line = "=" * 60
    log.info("\n%s\n %s\n%s", line, title, line)


class PipelineError(RuntimeError):
    """Errore fatale della pipeline: interrompe l'esecuzione con messaggio chiaro."""


# =============================================================================
# Esecuzione comandi OpenFOAM
# =============================================================================
def run_command(cmd, cwd: Path, log_path: Path, dry_run: bool) -> None:
    cmd_str = " ".join(cmd)
    log.info("-> comando: %s", cmd_str)
    log.info("   (log completo: %s)", log_path)

    if dry_run:
        log.info("   [DRY-RUN] comando non eseguito.")
        return

    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w", encoding="utf-8") as f:
        process = subprocess.run(
            cmd, cwd=str(cwd), stdout=f, stderr=subprocess.STDOUT, text=True
        )

    if process.returncode != 0:
        raise PipelineError(
            f"[ERRORE DI SISTEMA] '{cmd_str}' si e interrotto "
            f"(exit code {process.returncode}). Dettagli in {log_path}"
        )
    log.info("   OK.")


# =============================================================================
# Parsing bounding box STL (per domain.mode == "auto")
# =============================================================================
def _read_ascii_stl_bbox(text: str):
    xs, ys, zs = [], [], []
    for match in re.finditer(
        r"vertex\s+([\-\d.eE+]+)\s+([\-\d.eE+]+)\s+([\-\d.eE+]+)", text
    ):
        x, y, z = (float(v) for v in match.groups())
        xs.append(x); ys.append(y); zs.append(z)
    if not xs:
        raise PipelineError("STL ASCII senza vertici riconoscibili.")
    return min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)


def stl_bounding_box(stl_path: Path):
    raw = stl_path.read_bytes()

    if raw[:5].lower() == b"solid":
        try:
            return _bbox_from_binary(raw)
        except Exception:
            return _read_ascii_stl_bbox(raw.decode("ascii", errors="ignore"))

    return _bbox_from_binary(raw)


def _bbox_from_binary(raw: bytes):
    n_tri = struct.unpack("<I", raw[80:84])[0]
    expected_size = 84 + n_tri * 50
    if expected_size != len(raw):
        raise PipelineError("Dimensione STL binario incoerente con l'header.")

    xs, ys, zs = [], [], []
    offset = 84
    for _ in range(n_tri):
        rec = raw[offset : offset + 50]
        vals = struct.unpack("<12fH", rec)
        for vi in (vals[3:6], vals[6:9], vals[9:12]):
            xs.append(vi[0]); ys.append(vi[1]); zs.append(vi[2])
        offset += 50
    return min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)


# =============================================================================
# Calcolo del dominio computazionale
# =============================================================================
def compute_domain(cfg: dict, geometry_stl: Path) -> dict:
    dom_cfg = cfg["domain"]

    if dom_cfg["mode"] == "explicit":
        d = dom_cfg["explicit"]
        log.info("Dominio: modalita 'explicit' (valori presi da config.yaml).")
        domain = dict(d)

    elif dom_cfg["mode"] == "auto":
        log.info("Dominio: modalita 'auto' (calcolato dal bounding box dello STL).")
        gxmin, gxmax, gymin, gymax, gzmin, gzmax = stl_bounding_box(geometry_stl)
        log.info(
            "  bounding box geometria [m]: x=[%.5f, %.5f]  y=[%.5f, %.5f]  z=[%.5f, %.5f]",
            gxmin, gxmax, gymin, gymax, gzmin, gzmax,
        )

        auto_cfg = dom_cfg["auto"]
        H = auto_cfg["H"]
        if H == "auto":
            H = max(gxmax - gxmin, gymax - gymin, gzmax - gzmin)
        log.info("  H (lunghezza caratteristica) = %.6f m", H)

        y_center = 0.5 * (gymin + gymax)
        z_center = 0.5 * (gzmin + gzmax)

        xmin = gxmin - auto_cfg["upstream_H"] * H
        xmax = gxmax + auto_cfg["downstream_H"] * H
        ymin = y_center - auto_cfg["lateral_H"] * H
        ymax = y_center + auto_cfg["lateral_H"] * H

        mount = auto_cfg["mount_face"]
        if mount == "zmin":
            zmin = gzmin
            zmax = gzmin + auto_cfg["vertical_H"] * H
        elif mount == "zmax":
            zmax = gzmax
            zmin = gzmax - auto_cfg["vertical_H"] * H
        elif mount == "ymin":
            ymin = gymin
            ymax = gymin + auto_cfg["vertical_H"] * H
            zmin = z_center - auto_cfg["vertical_H"] * H
            zmax = z_center + auto_cfg["vertical_H"] * H
        elif mount == "ymax":
            ymax = gymax
            ymin = gymax - auto_cfg["vertical_H"] * H
            zmin = z_center - auto_cfg["vertical_H"] * H
            zmax = z_center + auto_cfg["vertical_H"] * H
        elif mount == "none":
            zmin = z_center - auto_cfg["vertical_H"] * H
            zmax = z_center + auto_cfg["vertical_H"] * H
        else:
            raise PipelineError(f"mount_face '{mount}' non riconosciuto.")

        domain = dict(xmin=xmin, xmax=xmax, ymin=ymin, ymax=ymax, zmin=zmin, zmax=zmax)
        log.warning(
            "  ATTENZIONE: dominio calcolato automaticamente. Verificare sempre "
            "che locationInMesh e la wake box restino coerenti prima di meshare."
        )
    else:
        raise PipelineError(f"domain.mode '{dom_cfg['mode']}' non riconosciuto.")

    bg = dom_cfg["background_cells"]
    domain.update(xcells=bg["x"], ycells=bg["y"], zcells=bg["z"])
    return domain


# =============================================================================
# Condizioni di flusso
# =============================================================================
def compute_flow_quantities(flow_cfg: dict) -> dict:
    U_inf = flow_cfg["U_inf"]
    direction = flow_cfg.get("direction", [1, 0, 0])
    norm = (sum(d * d for d in direction)) ** 0.5
    if norm == 0:
        raise PipelineError("flow.direction non puo essere il vettore nullo.")
    ux, uy, uz = (d / norm * U_inf for d in direction)

    I = flow_cfg["turbulence_intensity"]
    L = flow_cfg["turbulent_length_scale"]
    if L <= 0:
        raise PipelineError("flow.turbulent_length_scale deve essere > 0.")
    Cmu = 0.09

    k = 1.5 * (U_inf * I) ** 2
    omega = (k ** 0.5) / (Cmu ** 0.25 * L)
    nut = k / omega

    return {
        "U_inf": U_inf,
        "Ux": f"{ux:.6g}", "Uy": f"{uy:.6g}", "Uz": f"{uz:.6g}",
        "k": f"{k:.6g}", "omega": f"{omega:.6g}", "nut": f"{nut:.6g}",
    }


def render_field_templates(cfg: dict, case_dir: Path):
    env = Environment(
        loader=FileSystemLoader(str(SCRIPT_DIR / "templates" / "0")),
        keep_trailing_newline=True,
    )
    flow = compute_flow_quantities(cfg["flow"])
    log.info(
        "Condizioni di flusso: U_inf=%.3f m/s  k=%s  omega=%s  nut=%s",
        flow["U_inf"], flow["k"], flow["omega"], flow["nut"],
    )
    context = dict(solid_patch_name=cfg["project"]["solid_patch_name"], **flow)

    for field in ("U", "p", "k", "omega", "nut"):
        tmpl = env.get_template(f"{field}.j2")
        out = tmpl.render(**context)
        out_path = case_dir / "0" / field
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(out, encoding="utf-8")
        log.info("Scritto %s", out_path)

def compute_wake_box(cfg: dict, domain: dict) -> dict:
    wk = cfg["wake_refinement"]
    # Calcola l'inizio e la fine della box in base agli offset definiti in config.yaml
    # x = 0 è la fine dell'Ahmed body.
    x_start = -wk.get("x_start_offset", 0.05)
    x_extend = wk.get("x_extend", 1.6)
    
    return {
        "wake_xmin": x_start,
        "wake_xmax": x_extend,
        "wake_ymin": -wk["y_half_width"],
        "wake_ymax": wk["y_half_width"],
        "wake_zmin": wk["z_min"],
        "wake_zmax": wk["z_max"],
    }


# =============================================================================
# Rendering dei dizionari
# =============================================================================
def _nudge_off_grid_face(value: float, vmin: float, vmax: float, ncells: int) -> float:
    cell_size = (vmax - vmin) / ncells
    k = (value - vmin) / cell_size
    if abs(k - round(k)) < 1e-6:
        value += 0.25 * cell_size
    return value


def compute_location_in_mesh(cfg: dict, domain: dict, candidate: int = 0) -> list:
    raw = cfg["mesh"]["location_in_mesh"]
    if raw != "auto":
        return raw

    dx = domain["xmax"] - domain["xmin"]
    dy = domain["ymax"] - domain["ymin"]

    wake = compute_wake_box(cfg, domain)
    headroom = domain["zmax"] - wake["wake_zmax"]
    z_above_1 = wake["wake_zmax"] + 0.35 * headroom
    z_above_2 = wake["wake_zmax"] + 0.70 * headroom
    z_above_3 = wake["wake_zmax"] + 0.90 * headroom

    candidates = [
        (domain["xmin"] + 0.10 * dx, domain["ymin"] + 0.50 * dy, domain["zmin"] + 0.50 * (domain["zmax"] - domain["zmin"])),
        (domain["xmax"] - 0.10 * dx, domain["ymin"] + 0.50 * dy, z_above_1),
        (domain["xmax"] - 0.05 * dx, domain["ymin"] + 0.50 * dy, z_above_2),
        (domain["xmax"] - 0.15 * dx, domain["ymin"] + 0.35 * dy, z_above_3),
        (domain["xmax"] - 0.02 * dx, domain["ymin"] + 0.65 * dy, z_above_1),
    ]
    x, y, z = candidates[candidate % len(candidates)]

    x = _nudge_off_grid_face(x, domain["xmin"], domain["xmax"], domain["xcells"])
    y = _nudge_off_grid_face(y, domain["ymin"], domain["ymax"], domain["ycells"])
    z = _nudge_off_grid_face(z, domain["zmin"], domain["zmax"], domain["zcells"])

    return [f"{x:.6g}", f"{y:.6g}", f"{z:.6g}"]


def update_controldict_settings(case_dir: Path, sim_cfg: dict) -> bool:
    """Aggiorna endTime, writeInterval e purgeWrite in system/controlDict 
    leggendo i valori dalla sezione 'simulation' di config.yaml."""
    control_dict = case_dir / "system" / "controlDict"
    if not control_dict.exists():
        log.warning("system/controlDict non trovato: impossibile aggiornare le impostazioni di controllo.")
        return False

    text = control_dict.read_text(encoding="utf-8")

    # 1. Aggiorna endTime
    end_time = sim_cfg.get("end_time")
    if end_time is not None:
        text, n = re.subn(
            r"(^\s*endTime\s+)([\d.eE+-]+)(\s*;)",
            lambda m: f"{m.group(1)}{end_time}{m.group(3)}",
            text, count=1, flags=re.MULTILINE,
        )
        if n > 0:
            log.info("system/controlDict: endTime impostato a %s", end_time)

    # 2. Aggiorna writeInterval
    write_interval = sim_cfg.get("write_interval")
    if write_interval is not None:
        text, n = re.subn(
            r"(^\s*writeInterval\s+)([\d.eE+-]+)(\s*;)",
            lambda m: f"{m.group(1)}{write_interval}{m.group(3)}",
            text, count=1, flags=re.MULTILINE,
        )
        if n > 0:
            log.info("system/controlDict: writeInterval impostato a %s", write_interval)

    # 3. Aggiorna o Aggiungi purgeWrite
    purge_write = sim_cfg.get("purge_write")
    if purge_write is not None:
        if re.search(r"^\s*purgeWrite\s+", text, flags=re.MULTILINE):
            text, n = re.subn(
                r"(^\s*purgeWrite\s+)([\d]+)(\s*;)",
                lambda m: f"{m.group(1)}{purge_write}{m.group(3)}",
                text, count=1, flags=re.MULTILINE,
            )
        else:
            text += f"\npurgeWrite       {purge_write};\n"
        log.info("system/controlDict: purgeWrite impostato a %s", purge_write)

    control_dict.write_text(text, encoding="utf-8")
    return True


def render_templates(cfg: dict, domain: dict, case_dir: Path, retry_bump: dict):
    env = Environment(loader=FileSystemLoader(str(SCRIPT_DIR / "templates")), keep_trailing_newline=True)

    block_tmpl = env.get_template("blockMeshDict.j2")
    block_out = block_tmpl.render(**domain)
    block_path = case_dir / "system" / "blockMeshDict"
    block_path.parent.mkdir(parents=True, exist_ok=True)
    block_path.write_text(block_out, encoding="utf-8")
    log.info("Scritto %s", block_path)

    mesh_cfg = cfg["mesh"]
    wake_cfg = cfg["wake_refinement"]
    wake_box = compute_wake_box(cfg, domain)

    context = dict(
        geometry_name=cfg["project"]["geometry_name"],
        solid_patch_name=cfg["project"]["solid_patch_name"],
        feature_level=mesh_cfg["feature_level"] + retry_bump.get("feature_level", 0),
        surface_levels=[
            mesh_cfg["surface_levels"][0] + retry_bump.get("surface_levels", [0, 0])[0],
            mesh_cfg["surface_levels"][1] + retry_bump.get("surface_levels", [0, 0])[1],
        ],
        refinement_region_distances=mesh_cfg["refinement_region_distances"],
        location_in_mesh=compute_location_in_mesh(cfg, domain, retry_bump.get("location_candidate", 0)),
        layers=mesh_cfg["layers"],
        wake_level=wake_cfg["level"],
        **wake_box,
    )
    snappy_tmpl = env.get_template("snappyHexMeshDict.j2")
    snappy_out = snappy_tmpl.render(**context)
    snappy_path = case_dir / "system" / "snappyHexMeshDict"
    snappy_path.write_text(snappy_out, encoding="utf-8")
    log.info("Scritto %s", snappy_path)


# =============================================================================
# checkMesh & Quality Checks
# =============================================================================
def parse_yplus_log(text: str, patch_name: str) -> dict:
    pattern = re.compile(rf"patch\s+{re.escape(patch_name)}\s+y\+\s*:(.*)", re.IGNORECASE)
    scopes = [m.group(1) for m in pattern.finditer(text)]
    if not scopes:
        scopes = [text]

    def find_float(scope, pat):
        mm = re.search(pat, scope, re.IGNORECASE)
        return float(mm.group(1)) if mm else None

    avgs, maxs, mins = [], [], []
    for scope in scopes:
        a = find_float(scope, r"average\s*=\s*([\d.eE+-]+)")
        mx = find_float(scope, r"max\s*=\s*([\d.eE+-]+)")
        mn = find_float(scope, r"min\s*=\s*([\d.eE+-]+)")
        if a is not None: avgs.append(a)
        if mx is not None: maxs.append(mx)
        if mn is not None: mins.append(mn)

    return {
        "yplus_avg": (sum(avgs) / len(avgs)) if avgs else None,
        "yplus_max": max(maxs) if maxs else None,
        "yplus_min": min(mins) if mins else None,
        "yplus_n_snapshots": len(avgs),
    }


def list_time_dirs(case_dir: Path) -> list:
    times = []
    for item in case_dir.iterdir():
        if item.is_dir() and item.name != "0" and re.match(r"^\d+(\.\d+)?$", item.name):
            times.append(float(item.name))
    return sorted(times)


def parse_cell_count(text: str):
    m = re.search(r"\bcells:\s*(\d+)", text)
    return int(m.group(1)) if m else None


def parse_checkmesh_log(text: str) -> dict:
    def find_float(pattern, default=None):
        m = re.search(pattern, text, re.IGNORECASE)
        return float(m.group(1)) if m else default

    return {
        "max_non_ortho": find_float(r"non-orthogonality Max:\s*([\d.]+)"),
        "max_skewness": find_float(r"Max skewness\s*=\s*([\d.]+)"),
        "max_aspect_ratio": find_float(r"Max aspect ratio\s*=\s*([\d.]+)"),
        "mesh_ok": ("Mesh OK" in text) or ("Failed" not in text and "FOAM FATAL" not in text),
    }


def check_mesh_quality(metrics: dict, thresholds: dict) -> list:
    violations = []
    checks = [
        ("max_non_ortho", "max_non_ortho_deg", "non-ortogonalita massima"),
        ("max_skewness", "max_skewness", "skewness massima"),
        ("max_aspect_ratio", "max_aspect_ratio", "aspect ratio massimo"),
    ]
    for metric_key, threshold_key, label in checks:
        value = metrics.get(metric_key)
        threshold = thresholds.get(threshold_key)
        if value is None:
            violations.append(f"  - impossibile leggere '{label}' dal log di checkMesh")
        elif value > threshold:
            violations.append(f"  - {label} = {value:.2f} supera la soglia {threshold}")
    return violations


def parse_postprocess_summary(text: str) -> dict:
    def find_float(pattern):
        m = re.search(pattern, text)
        return float(m.group(1)) if m else None

    return {
        "iterazione": find_float(r"Iterazione Corrente:\s*([\d.]+)"),
        "cd_istantaneo": find_float(r"Cd Istantaneo:\s*([\-\d.]+)"),
        "media_cd": find_float(r"Media Cd \(ultimi 200\):\s*([\-\d.]+)"),
        "scostamento_pct": find_float(r"Scostamento:\s*([\-\d.]+)%"),
    }


# =============================================================================
# Step principali della pipeline
# =============================================================================
def step_copy_geometry(cfg: dict, case_dir: Path, geometry_src: Path):
    banner("STEP 1 — Import geometria")
    tri_surface = case_dir / "constant" / "triSurface"
    tri_surface.mkdir(parents=True, exist_ok=True)
    dest = tri_surface / f"{cfg['project']['geometry_name']}.stl"
    if geometry_src.resolve() != dest.resolve():
       shutil.copy2(geometry_src, dest)
    log.info("Copiato %s -> %s", geometry_src, dest)
    return dest


def step_surface_features(cfg: dict, case_dir: Path, dry_run: bool):
    banner("STEP 2 — surfaceFeatureExtract")
    run_command(
        ["surfaceFeatureExtract"],
        cwd=case_dir,
        log_path=case_dir / cfg["logging"]["log_dir"] / "surfaceFeatureExtract.log",
        dry_run=dry_run,
    )


def step_blockmesh(cfg: dict, case_dir: Path, dry_run: bool):
    banner("STEP 3 — blockMesh")
    run_command(
        ["blockMesh"],
        cwd=case_dir,
        log_path=case_dir / cfg["logging"]["log_dir"] / "blockMesh.log",
        dry_run=dry_run,
    )


def step_snappyhexmesh(cfg: dict, case_dir: Path, dry_run: bool):
    banner("STEP 4 — snappyHexMesh")
    run_command(
        ["snappyHexMesh", "-overwrite"],
        cwd=case_dir,
        log_path=case_dir / cfg["logging"]["log_dir"] / "snappyHexMesh.log",
        dry_run=dry_run,
    )


def step_checkmesh(cfg: dict, case_dir: Path, dry_run: bool):
    banner("STEP 5 — checkMesh (verifica qualita)")
    log_path = case_dir / cfg["logging"]["log_dir"] / "checkMesh.log"

    run_command(
        ["checkMesh", "-allTopology", "-allGeometry"],
        cwd=case_dir,
        log_path=log_path,
        dry_run=dry_run,
    )

    if dry_run:
        log.info("[DRY-RUN] verifica soglie qualita saltata.")
        return []

    text = log_path.read_text(encoding="utf-8", errors="ignore")
    metrics = parse_checkmesh_log(text)
    log.info(
        "  Non-ortogonalita max: %s | Skewness max: %s | Aspect ratio max: %s",
        metrics["max_non_ortho"], metrics["max_skewness"], metrics["max_aspect_ratio"],
    )
    violations = check_mesh_quality(metrics, cfg["mesh"]["acceptance_thresholds"])
    return violations


def step_simplefoam(cfg: dict, case_dir: Path, dry_run: bool):
    banner("STEP 6 — simpleFoam")
    sim_cfg = cfg["simulation"]

    if sim_cfg.get("parallel", False):
        run_command(
            ["decomposePar"],
            cwd=case_dir,
            log_path=case_dir / cfg["logging"]["log_dir"] / "decomposePar.log",
            dry_run=dry_run,
        )
        cmd = ["mpirun", "-np", str(sim_cfg["n_processors"]), "simpleFoam", "-parallel"]
    else:
        cmd = list(sim_cfg["run_command"])

    run_command(
        cmd,
        cwd=case_dir,
        log_path=case_dir / cfg["logging"]["log_dir"] / "simpleFoam.log",
        dry_run=dry_run,
    )

    if sim_cfg.get("parallel", False):
        run_command(
            ["reconstructPar"],
            cwd=case_dir,
            log_path=case_dir / cfg["logging"]["log_dir"] / "reconstructPar.log",
            dry_run=dry_run,
        )


def log_run_to_csv(cfg: dict, case_dir: Path, summary: dict):
    csv_path = case_dir / "runs_log.csv"
    is_new = not csv_path.exists()

    checkmesh_log = case_dir / cfg["logging"]["log_dir"] / "checkMesh.log"
    cells = None
    if checkmesh_log.exists():
        cells = parse_cell_count(checkmesh_log.read_text(encoding="utf-8", errors="ignore"))

    yplus_avg = yplus_max = None
    yplus_log = case_dir / cfg["logging"]["log_dir"] / "yPlus.log"
    if yplus_log.exists():
        yplus = parse_yplus_log(
            yplus_log.read_text(encoding="utf-8", errors="ignore"),
            cfg["project"]["solid_patch_name"],
        )
        yplus_avg, yplus_max = yplus["yplus_avg"], yplus["yplus_max"]

    with open(csv_path, "a", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        if is_new:
            writer.writerow([
                "timestamp", "geometria", "celle_totali", "U_inf_m_s",
                "turbulence_intensity", "turbulent_length_scale_m",
                "feature_level", "surface_levels",
                "cd_istantaneo", "cd_medio_200it", "scostamento_pct",
                "yplus_medio", "yplus_massimo",
            ])
        writer.writerow([
            datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            cfg["project"]["geometry_name"],
            cells if cells is not None else "",
            cfg["flow"]["U_inf"],
            cfg["flow"]["turbulence_intensity"],
            cfg["flow"]["turbulent_length_scale"],
            cfg["mesh"]["feature_level"],
            "x".join(str(x) for x in cfg["mesh"]["surface_levels"]),
            summary.get("cd_istantaneo", ""),
            summary.get("media_cd", ""),
            summary.get("scostamento_pct", ""),
            yplus_avg if yplus_avg is not None else "",
            yplus_max if yplus_max is not None else "",
        ])
    log.info("Run registrato in %s", csv_path)


def is_location_in_mesh_error(log_path: Path) -> bool:
    if not log_path.exists():
        return False
    text = log_path.read_text(encoding="utf-8", errors="ignore")
    return "is not inside the mesh" in text


def step_yplus_check(cfg: dict, case_dir: Path, dry_run: bool):
    banner("STEP 7 — Verifica y+")
    log_path = case_dir / cfg["logging"]["log_dir"] / "yPlus.log"
    window_iterations = cfg["mesh"]["acceptance_thresholds"].get("yplus_averaging_window", 200)

    cmd = ["simpleFoam", "-postProcess", "-func", "yPlus"]
    if not dry_run:
        times = list_time_dirs(case_dir)
        if len(times) >= 2:
            latest = times[-1]
            selected = [t for t in times if t >= latest - window_iterations]
            if len(selected) >= 2:
                time_range = f"{selected[0]:g}:{latest:g}"
                cmd = ["simpleFoam", "-postProcess", "-func", "yPlus", "-time", time_range]

    run_command(cmd, cwd=case_dir, log_path=log_path, dry_run=dry_run)

    if dry_run:
        return

    text = log_path.read_text(encoding="utf-8", errors="ignore")
    yplus = parse_yplus_log(text, cfg["project"]["solid_patch_name"])
    target = cfg["mesh"]["acceptance_thresholds"].get("max_yplus_avg_target")

    if yplus["yplus_avg"] is not None:
        log.info(
            "  y+ medio: %.4f | y+ massimo: %.4f | target medio: < %s",
            yplus["yplus_avg"], yplus["yplus_max"] or float("nan"), target,
        )
    return yplus


def step_postprocess(cfg: dict, case_dir: Path, dry_run: bool):
    banner("STEP 8 — Post-processing")
    script_name = cfg["postprocessing"]["script"]
    script_path = case_dir / script_name
    if not script_path.exists():
        alt = SCRIPT_DIR / script_name
        if alt.exists():
            script_path = alt
        else:
            log.warning("Script '%s' non trovato: passo saltato.", script_name)
            return

    log_path = case_dir / cfg["logging"]["log_dir"] / "postprocess.log"
    run_command(
        [sys.executable, str(script_path)],
        cwd=case_dir,
        log_path=log_path,
        dry_run=dry_run,
    )
    if not dry_run:
        (case_dir / "case.foam").touch()
        text = log_path.read_text(encoding="utf-8", errors="ignore")
        summary = parse_postprocess_summary(text)
        if summary["media_cd"] is not None:
            banner("RISULTATO — Coefficiente di resistenza")
            log.info("  Cd istantaneo         : %.5f", summary["cd_istantaneo"])
            log.info("  Cd medio (ultime 200 it.): %.5f", summary["media_cd"])
            log_run_to_csv(cfg, case_dir, summary)


def step_open_paraview(cfg: dict, case_dir: Path, dry_run: bool, force_skip: bool):
    banner("STEP 9 — Apertura ParaView")
    if force_skip or not cfg["postprocessing"].get("open_paraview", True):
        log.info("Apertura di ParaView saltata.")
        return

    case_foam = case_dir / "case.foam"
    if not dry_run and not case_foam.exists():
        case_foam.touch()

    cmd = ["paraview", str(case_foam)]
    if dry_run:
        return

    try:
        subprocess.Popen(cmd, cwd=str(case_dir), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)
        log.info("  ParaView avviato in background.")
    except FileNotFoundError:
        log.warning("  Comando 'paraview' non trovato nel PATH.")


# =============================================================================
# Validazione config.yaml
# =============================================================================
REQUIRED_CONFIG_KEYS = [
    "project.case_dir", "project.geometry_name", "project.solid_patch_name",
    "domain.mode", "domain.background_cells.x", "domain.background_cells.y",
    "domain.background_cells.z",
    "wake_refinement.y_half_width", "wake_refinement.z_min", "wake_refinement.z_max",
    "wake_refinement.level",
    "mesh.feature_level", "mesh.surface_levels", "mesh.location_in_mesh",
    "mesh.layers.n_surface_layers", "mesh.layers.expansion_ratio",
    "mesh.layers.first_layer_thickness", "mesh.layers.min_thickness",
    "mesh.acceptance_thresholds.max_non_ortho_deg",
    "mesh.acceptance_thresholds.max_skewness",
    "mesh.acceptance_thresholds.max_aspect_ratio",
    "mesh.checkmesh_retry.max_retries", "mesh.checkmesh_retry.bump_feature_level_by",
    "mesh.checkmesh_retry.bump_surface_levels_by",
    "flow.U_inf", "flow.direction", "flow.turbulence_intensity",
    "flow.turbulent_length_scale",
    "simulation.run_command", "simulation.end_time",
    "postprocessing.script",
    "logging.log_dir",
]


def validate_config(cfg: dict):
    missing = []
    for dotted in REQUIRED_CONFIG_KEYS:
        node = cfg
        for part in dotted.split("."):
            if not isinstance(node, dict) or part not in node:
                missing.append(dotted)
                break
            node = node[part]
    if missing:
        raise PipelineError(
            "config.yaml incompleto — mancano le chiavi obbligatorie:\n"
            + "\n".join(f"  - {m}" for m in missing)
        )


# =============================================================================
# Main
# =============================================================================
def main():
    parser = argparse.ArgumentParser(description="Pipeline automatizzata CFD: geometria -> simpleFoam.")
    parser.add_argument("--geometry", type=str, default=None, help="Percorso del file .stl della geometria")
    parser.add_argument("--config", type=str, default="config.yaml", help="File di configurazione YAML")
    parser.add_argument("--skip-geometry-copy", action="store_true", help="Non copiare lo STL")
    parser.add_argument("--skip-mesh", action="store_true", help="Salta il meshing")
    parser.add_argument("--skip-solver", action="store_true", help="Salta il solutore")
    parser.add_argument("--no-paraview", action="store_true", help="Non aprire ParaView")
    parser.add_argument("--U_inf", type=float, default=None, help="Sovrascrive flow.U_inf")
    parser.add_argument("--dry-run", action="store_true", help="Modalita simulata senza eseguire comandi")
    args = parser.parse_args()

    config_path = Path(args.config)
    if not config_path.is_absolute():
        if not config_path.exists() and (SCRIPT_DIR / config_path).exists():
            config_path = SCRIPT_DIR / config_path
    with open(config_path, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    validate_config(cfg)

    if args.U_inf is not None:
        cfg["flow"]["U_inf"] = args.U_inf

    case_dir = Path(cfg["project"]["case_dir"]).resolve()
    log_file = setup_logging(case_dir / cfg["logging"]["log_dir"])

    banner("PIPELINE AUTOMATIZZATA CFD — avvio")

    if not args.skip_geometry_copy:
        if not args.geometry:
            raise PipelineError("Specificare --geometry percorso/al/file.stl")
        geometry_src = Path(args.geometry).resolve()
        if not geometry_src.exists():
            raise PipelineError(f"File di geometria non trovato: {geometry_src}")
        geometry_stl = step_copy_geometry(cfg, case_dir, geometry_src)
    else:
        geometry_stl = case_dir / "constant" / "triSurface" / f"{cfg['project']['geometry_name']}.stl"

    domain = compute_domain(cfg, geometry_stl)
    render_field_templates(cfg, case_dir)

    if not args.skip_mesh:
        retry_cfg = cfg["mesh"]["checkmesh_retry"]
        background_bump = cfg["mesh"].get("standalone_retry_background_bump", 1.10)
        retry_bump = {"feature_level": 0, "surface_levels": [0, 0], "location_candidate": 0}
        background_scale = 1.0
        snappy_log_path = case_dir / cfg["logging"]["log_dir"] / "snappyHexMesh.log"

        for attempt in range(1, retry_cfg["max_retries"] + 2):
            poly_mesh = case_dir / "constant" / "polyMesh"
            if poly_mesh.exists(): shutil.rmtree(poly_mesh)
            zero_poly_mesh = case_dir / "0" / "polyMesh"
            if zero_poly_mesh.exists(): shutil.rmtree(zero_poly_mesh)

            attempt_cfg = cfg
            attempt_domain = domain
            if background_scale != 1.0:
                attempt_cfg = copy.deepcopy(cfg)
                attempt_cfg["domain"]["background_cells"] = {
                    axis: max(1, round(n * background_scale))
                    for axis, n in cfg["domain"]["background_cells"].items()
                }
                attempt_domain = compute_domain(attempt_cfg, geometry_stl)

            render_templates(attempt_cfg, attempt_domain, case_dir, retry_bump)
            step_surface_features(attempt_cfg, case_dir, args.dry_run)
            step_blockmesh(attempt_cfg, case_dir, args.dry_run)

            try:
                step_snappyhexmesh(attempt_cfg, case_dir, args.dry_run)
            except PipelineError as exc:
                if args.dry_run: raise
                violations = ["  - snappyHexMesh interrotto in modo anomalo"]
            else:
                violations = step_checkmesh(attempt_cfg, case_dir, args.dry_run)

            if args.dry_run or not violations:
                cfg = attempt_cfg
                break

            if attempt >= retry_cfg["max_retries"] + 1:
                raise PipelineError("Numero massimo di tentativi di meshing raggiunto.")
            retry_bump["feature_level"] += retry_cfg["bump_feature_level_by"]
            retry_bump["location_candidate"] += 1
            retry_bump["surface_levels"] = [
                retry_bump["surface_levels"][0] + retry_cfg["bump_surface_levels_by"][0],
                retry_bump["surface_levels"][1] + retry_cfg["bump_surface_levels_by"][1],
            ]
            if background_bump > 1.0:
                background_scale *= background_bump

    if not args.skip_solver:
        if not args.dry_run:
            update_controldict_settings(case_dir, cfg["simulation"])
            
        step_simplefoam(cfg, case_dir, args.dry_run)
        step_yplus_check(cfg, case_dir, args.dry_run)
        step_postprocess(cfg, case_dir, args.dry_run)
        step_open_paraview(cfg, case_dir, args.dry_run, force_skip=args.no_paraview)

    banner("PIPELINE COMPLETATA CON SUCCESSO")


if __name__ == "__main__":
    try:
        main()
    except PipelineError as exc:
        log.error("\n%s", exc)
        sys.exit(1)






























