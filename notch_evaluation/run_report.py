"""Run measurements on the source model's final three designs and its control."""
import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from fracsim import material as mat
from fracsim.catastrophic import run_catastrophic
from fracsim.crack_length import estimate_cracks
from fracsim.mesh import build_specimen
from fracsim.montecarlo import PatternRunConfig, run_pattern
from fracsim.report_metrics import lab_measurements, local_measurements, orbital_measurements
from fracsim.seeding import stable_seed
from fracsim.shockfield import run_shockfield

# Original labels are part of the reference simulation's random seed.
DESIGNS = [
    ("control", "control", {}, 20.0),
    ("정사각 8 cm", "square_grid", {"spacing_mm": 80.0}, 10.0),
    ("삼각 선간격 12 cm", "triangular_grid", {"spacing_mm": 120.0}, 10.0),
    ("다트보드 S6R2(기존 ①)", "dartboard", {"n_spokes": 6, "n_rings": 2}, 20.0),
]


def save(rows, folder, name):
    pd.DataFrame(rows).to_csv(folder / (name + ".csv"), index=False, encoding="utf-8-sig")


def lab_run(folder, reps, mesh, cutoff):
    shots, pieces = [], []
    for name, pattern, params, _ in DESIGNS:
        kw = params.copy()
        if "spacing_mm" in kw:
            kw["spacing_mm"] /= 25
        cfg = PatternRunConfig(pattern=pattern, n_reps=1, pattern_kwargs=kw,
                               mesh_spacing_mm=mesh, notch_tol_mm=0.4 * mesh)
        for rep in range(reps):
            seed = stable_seed("report_lab", rep)
            run = run_pattern(cfg, seed)
            _, result = run.shots[0]
            values, parts = lab_measurements(result, cfg.projectile_radius_m * 1000,
                                            cutoff, mat.PMMA.density)
            identity = dict(design=name, rep=rep + 1, seed=seed)
            shots.append(dict(**identity, mesh_mm=mesh, **values))
            pieces.extend(dict(**identity, **part) for part in parts)
        print("lab", name, flush=True)
    save(shots, folder, "lab_shots")
    save(pieces, folder, "lab_components")
    summarize(shots, folder, "lab", ["x1_all", "x1_secondary", "x2_retained", "x2_est", "x3", "x3_lt10mm", "n_ge_cutoff"])


def area_targets(rep, size_mm):
    """Uniform in the circle and in its square-panel complement, for a paired replicate."""
    half = size_mm / 2
    radius = half * 2 / 3
    rng = np.random.default_rng(stable_seed("area_position_v1", rep))
    angle = rng.uniform(0, 2 * np.pi)
    inside = radius * np.sqrt(rng.random()) * np.array([np.cos(angle), np.sin(angle)])
    while True:
        outside = rng.uniform(-half, half, 2)
        if np.linalg.norm(outside) > radius:
            return {"원 안": inside, "원 밖": outside}


def orbital_run(folder, reps, position_study=False):
    radius_m = 0.035
    velocity = 1e4
    density = 2700.0
    thickness_mm = 3.0
    size_mm = 2000.0
    panel_mass = (size_mm / 1000) ** 2 * (thickness_mm / 1000) * density
    ke = 0.5 * 7850 * (4 / 3) * np.pi * radius_m ** 3 * velocity ** 2
    contact = mat.shock_impact(velocity, radius_m, mat.AL6061, mat.AL6061_SOUND_SPEED)
    eta, b, lmin = 0.8, 1.71, 0.001
    shots = []
    for name, pattern, kw, mesh in DESIGNS:
        for rep in range(reps):
            mesh_seed = stable_seed("eff", name, rep)
            fracture_seed = stable_seed("eff2", name, eta, rep)
            rng = np.random.default_rng(mesh_seed)
            specimen = build_specimen(pattern, size_mm=size_mm, thickness_mm=thickness_mm,
                                      mesh_spacing_mm=mesh, notch_tol_mm=0.15 * mesh,
                                      boundary_margin_mm=100, impact_offset_mm=tuple(rng.normal(0, 37.5, 2)),
                                      rng=rng, pattern_kwargs=kw, notch_mode="cross")
            center = specimen.points_mm[specimen.source_node]
            targets = area_targets(rep, size_mm) if position_study else {"중심 부근": center}
            for region, target in targets.items():
                trial = specimen
                if position_study:
                    # Restrict the snapped node to the sampled geometric stratum.
                    radius = np.linalg.norm(specimen.points_mm, axis=1)
                    allowed = (np.abs(specimen.points_mm) <= size_mm/2).all(axis=1)
                    allowed &= (radius <= size_mm/3) if region=="원 안" else (radius > size_mm/3)
                    neighbors = np.flatnonzero(allowed)
                    source = neighbors[np.argmin(np.linalg.norm(specimen.points_mm[neighbors]-target, axis=1))]
                    trial = replace(specimen, source_node=source)
                result = run_catastrophic(trial, contact=contact, KE_J=ke, panel_mass_kg=panel_mass,
                                      eta_joint=eta, b=b, rho=density, lmin_m=lmin,
                                      rng=np.random.default_rng(fracture_seed), record_cell_labels=True)
                values = orbital_measurements(result, cutoff_m=0.1, thickness_m=thickness_mm / 1000,
                                          density=density, b=b, lmin_m=lmin, plate_area_m2=(size_mm / 1000) ** 2)
                if not result["catastrophic"] or not np.isclose(values["recovered_kg"], panel_mass):
                    raise ValueError("The run does not meet the reference scenario or mass budget.")
                cracks = estimate_cracks(trial, result, b=b, lmin=lmin)
                row = dict(design=name, rep=rep + 1, mesh_seed=mesh_seed,
                           fracture_seed=fracture_seed, **values, **cracks)
                if position_study:
                    impact = trial.points_mm[trial.source_node]
                    row.update(region=region, target_x_mm=target[0], target_y_mm=target[1],
                               impact_x_mm=impact[0], impact_y_mm=impact[1], impact_radius_mm=np.linalg.norm(impact))
                shots.append(row)
        print("orbital", name, flush=True)
    control = np.mean([r["n_ge_10cm"] for r in shots if r["design"] == "control"])
    for row in shots:
        row["x4"] = 1 / (1 + row["n_ge_10cm"] / control)
        for shape in ("hex", "square", "oblong"):
            row["s_"+shape] = (row["x1_"+shape]**0.35 * row["x2_retained"]**0.15
                               * row["x3"]**0.30 * row["x4"]**0.20)
    if position_study:
        save(shots, folder, "position_shots")
        metrics = ["n_ge_10cm", "s_square", "x1_square", "x2_retained", "x3", "x4"]
        summarize(shots, folder, "position_by_region", metrics, keys=["design","region"])
        inside_fraction = np.pi/9
        frame = pd.DataFrame(shots)
        frame["weight"] = np.where(frame.region == "원 안", inside_fraction, 1-inside_fraction)
        paired = frame[metrics].mul(frame.weight,axis=0).groupby([frame.design,frame.rep]).sum().reset_index()
        summarize(paired.to_dict("records"), folder, "position_weighted", metrics)
        return
    save(shots, folder, "orbital_shots")
    summarize(shots, folder, "orbital", ["x2_retained", "x3", "x4", "small_kg", "n_ge_10cm",
              "notch_m", "crack_m_square", "x1_square", "s_square", "x1_hex", "x1_oblong", "s_hex", "s_oblong"])


def orbital_local_run(folder, reps):
    """Compare four layouts under the same local-damage assumptions in each replicate."""
    radius_m, velocity = 0.035, 1e4
    ke = 0.5 * 7850 * (4 / 3) * np.pi * radius_m ** 3 * velocity ** 2
    al = mat.AL6061
    contact = mat.shock_impact(velocity, radius_m, al, mat.AL6061_SOUND_SPEED)
    mesh_mm = 10.0
    rows = []
    for name, pattern, params, _ in DESIGNS:
        for rep in range(reps):
            mesh_seed = stable_seed("local_report_mesh", rep)
            strength_seed = stable_seed("local_report_strength", rep)
            rng = np.random.default_rng(mesh_seed)
            specimen = build_specimen(pattern, size_mm=2000, thickness_mm=3,
                                      mesh_spacing_mm=mesh_mm, notch_tol_mm=0.15 * mesh_mm,
                                      boundary_margin_mm=100, impact_offset_mm=tuple(rng.normal(0, 37.5, 2)),
                                      rng=rng, pattern_kwargs=params, notch_mode="cross")
            for core, cap in [("thin_plate_3a", 3.0), ("bulk", None)]:
                for exponent in (1.0, 1.5, 2.5):
                    result = run_shockfield(specimen, contact=contact, E_avail_J=0.05 * ke,
                                            sigma_bulk=al.sigma_f, Gc_bulk=al.G_IC,
                                            Kt=mat.kt_from_depth(3.0, 2.5), n_far=exponent,
                                            core_cap_radii=cap, rng=np.random.default_rng(strength_seed))
                    values = local_measurements(result, radius_m * 1000)
                    rows.append(dict(design=name, rep=rep + 1, core=core, n_far=exponent,
                                     mesh_mm=mesh_mm, mesh_seed=mesh_seed, strength_seed=strength_seed,
                                     core_radius_mm=result.crush_radius_mm, **values))
        print("orbital-local", name, flush=True)
    save(rows, folder, "orbital_local_shots")
    summarize(rows, folder, "orbital_local", ["x1_all", "x1_secondary", "x2_est", "hole_est_mm2"],
              keys=["design", "core", "n_far"])


def summarize(rows, folder, mode, metrics, keys="design"):
    grouped = pd.DataFrame(rows).groupby(keys, sort=False)[metrics]
    summary = grouped.agg(["mean", "std", "count"])
    summary.columns = ["_".join(column) for column in summary.columns]
    save(summary.reset_index(), folder, mode + "_summary")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["lab", "orbital", "orbital-local", "position", "both"], nargs="?", default="both")
    parser.add_argument("--lab-reps", type=int, default=12)
    parser.add_argument("--orbital-reps", type=int, default=6)
    parser.add_argument("--lab-mesh-mm", type=float, default=1.0)
    parser.add_argument("--lab-cutoff-mm", type=float, default=4.0)
    parser.add_argument("--out", type=Path, default=Path(__file__).parent / "results")
    args = parser.parse_args()
    if min(args.lab_reps, args.orbital_reps) < 1 or min(args.lab_mesh_mm, args.lab_cutoff_mm) <= 0:
        parser.error("Repetitions, mesh spacing and size threshold must be positive.")
    args.out.mkdir(parents=True, exist_ok=True)
    if args.mode in ("lab", "both"):
        lab_run(args.out, args.lab_reps, args.lab_mesh_mm, args.lab_cutoff_mm)
    if args.mode in ("orbital", "both"):
        orbital_run(args.out, args.orbital_reps)
    if args.mode == "orbital-local":
        orbital_local_run(args.out, args.orbital_reps)
    if args.mode == "position":
        orbital_run(args.out, args.orbital_reps, position_study=True)
