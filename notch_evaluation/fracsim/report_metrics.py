"""Measurements of a completed simulation. All lengths in this module are in mm unless marked."""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .catastrophic import _pool_mass
from .fragments import extract_fragments


def spatial_measurements(result, ball_radius_mm, free_nodes):
    """Crack lengths and estimated aperture on a mesh with known detached nodes."""
    specimen = result.specimen
    expected_area = specimen.size_mm ** 2

    # Count each broken edge once. Keep both definitions so that the
    # geometric coincidence of a notch and a pulverized bond is visible.
    broken = ~result.active_final
    secondary = broken & ~result.pulverized_edges
    total_length = specimen.edge_len_mm[broken].sum()
    notch_length = specimen.edge_len_mm[broken & specimen.is_notch].sum()
    secondary_length = specimen.edge_len_mm[secondary].sum()
    guided_length = specimen.edge_len_mm[secondary & specimen.is_notch].sum()

    # Reconnect neighboring *detached* nodes on the pre-fracture mesh. The
    # component at the impact point approximates the hole if those pieces leave.
    hole_area = 0.0
    if result.penetrated and free_nodes[specimen.source_node]:
        edges = specimen.edges[free_nodes[specimen.edges].all(axis=1)]
        graph = coo_matrix((np.ones(len(edges)), edges.T),
                           shape=(specimen.n_nodes, specimen.n_nodes))
        _, regions = connected_components(graph, directed=False)
        hole_nodes = free_nodes & (regions == regions[specimen.source_node])
        hole_area = hole_nodes.sum() * expected_area / specimen.n_nodes
    elif result.penetrated:
        # Penetration alone does not determine an opening at the source.
        hole_area = np.nan

    ball_area = np.pi * ball_radius_mm ** 2
    return dict(crack_all_mm=total_length, notch_all_mm=notch_length,
                  crack_secondary_mm=secondary_length, notch_secondary_mm=guided_length,
                  x1_all=notch_length / total_length if total_length else np.nan,
                  x1_secondary=guided_length / secondary_length if secondary_length else np.nan,
                  penetrated=result.penetrated, hole_est_mm2=hole_area, ball_mm2=ball_area,
                  x2_est=1 / (1 + hole_area / ball_area))


def local_measurements(result, ball_radius_mm):
    """Find nodes disconnected from every support in the orbital local model."""
    specimen = result.specimen
    edges = specimen.edges[result.active_final]
    graph = coo_matrix((np.ones(len(edges)), edges.T), shape=(specimen.n_nodes, specimen.n_nodes))
    count, labels = connected_components(graph, directed=False)
    attached = np.zeros(count, dtype=bool)
    attached[labels[specimen.boundary_mask]] = True
    return spatial_measurements(result, ball_radius_mm, ~attached[labels])


def lab_measurements(result, ball_radius_mm, cutoff_mm, density):
    """Virtual collection includes every detached component, including pulverized material."""
    specimen = result.specimen
    fragments, labels = extract_fragments(result)
    detached = np.array([not part.touches_boundary for part in fragments])
    areas = np.array([part.area_mm2 for part in fragments])
    lengths = np.sqrt(areas)
    masses = areas * specimen.thickness_mm * density * 1e-6  # mm³ × kg/m³ → g
    if not np.isclose(areas.sum(), specimen.size_mm ** 2):
        raise ValueError("Fragment areas do not cover the specimen.")
    recovered = masses[detached].sum()
    small = masses[detached & (lengths < cutoff_mm)].sum()
    small_10mm = masses[detached & (lengths < 10)].sum()
    values = spatial_measurements(result, ball_radius_mm, detached[labels])
    plate_area = specimen.size_mm ** 2
    largest_area = float(areas.max())
    values.update(plate_area_mm2=plate_area, largest_piece_mm2=largest_area,
                  separated_area_mm2=plate_area-largest_area, x2_retained=largest_area/plate_area)
    values.update(cutoff_mm=cutoff_mm,
                  recovered_detached_g=recovered, small_detached_g=small,
                  x3=1 - small / recovered if recovered else np.nan,
                  n_ge_cutoff=int((detached & (lengths >= cutoff_mm)).sum()),
                  small_detached_lt10mm_g=small_10mm,
                  x3_lt10mm=1 - small_10mm / recovered if recovered else np.nan)
    parts = [dict(component=i, detached=bool(detached[i]), area_mm2=areas[i],
                  size_mm=lengths[i], mass_g=masses[i]) for i in range(len(areas))]
    return values, parts


def orbital_measurements(result, *, cutoff_m, thickness_m, density, b, lmin_m, plate_area_m2):
    """Integrate the original natural-fragment mass law up to the size threshold."""
    lmax = result["Lmax"]
    pool = result["pool_mass_kg"]
    if cutoff_m >= lmax:
        small_pool = pool
    elif cutoff_m <= lmin_m:
        small_pool = 0.0
    else:
        # _pool_mass uses its upper limit in the amplitude. Restore the
        # amplitude of the complete distribution, which is proportional to Lmax^b.
        small_pool = _pool_mass(cutoff_m, b, density, thickness_m, lmin_m) * (lmax / cutoff_m) ** b
    cells = result["cells_L"]
    small_cells = (cells[cells < cutoff_m] ** 2).sum() * thickness_m * density
    small = small_pool + small_cells
    recovered = pool + result["cell_mass_kg"]
    if not 0 <= small <= recovered + 1e-9:
        raise ValueError("Small-fragment mass exceeds the mass budget.")
    largest_area = (result["max_fragment_cm"] / 100) ** 2
    if not 0 <= largest_area <= plate_area_m2:
        raise ValueError("Largest fragment exceeds the original panel area.")
    return dict(plate_area_m2=plate_area_m2, largest_piece_m2=largest_area,
                separated_area_m2=plate_area_m2-largest_area, x2_retained=largest_area/plate_area_m2,
                cutoff_mm=1000 * cutoff_m, pool_kg=pool, cells_kg=result["cell_mass_kg"],
                small_pool_kg=small_pool, small_cells_kg=small_cells,
                recovered_kg=recovered, small_kg=small, x3=1 - small / recovered,
                n_ge_10cm=result["N_ge_10cm"])
