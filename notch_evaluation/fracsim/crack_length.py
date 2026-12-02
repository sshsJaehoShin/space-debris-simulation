"""Equivalent through-thickness crack network on the original panel plane."""
from math import pi, sqrt

import numpy as np
from scipy.spatial import cKDTree
from scipy.integrate import quad


def notch_length_m(specimen, core_radius_mm):
    """Clip the finite notch polylines to the open plate and subtract the core disk."""
    half = specimen.size_mm / 2
    impact = specimen.points_mm[specimen.source_node]
    length = 0.0
    for first, last in specimen.notch_segments:
        p, q = np.asarray(first), np.asarray(last)
        vector = q - p
        norm = np.linalg.norm(vector)
        if norm == 0:
            continue
        start, end = 0.0, 1.0
        for a, delta in zip(p, vector):
            if abs(delta) < 1e-10:
                if abs(a) >= half - 1e-10:
                    end = start
                    break
            else:
                bounds = sorted(((-half-a)/delta, (half-a)/delta))
                start, end = max(start, bounds[0]), min(end, bounds[1])
        if end <= start:
            continue
        # Parameter interval in the disk about the actual impact node.
        rel = impact - p
        proj = np.dot(rel, vector) / norm**2
        disc = core_radius_mm**2 - np.linalg.norm(rel - proj*vector)**2
        inside = 0.
        if disc > 0:
            extent = sqrt(disc) / norm
            inside = max(0., min(end, proj+extent) - max(start, proj-extent))
        length += norm * (end - start - inside)
    return length / 1000


def cell_perimeter_m(specimen, labels, raster_size):
    """Four-direction Crofton estimate, including the outer boundary of retained cells."""
    if not np.any(labels):
        return 0.
    step = specimen.size_mm / raster_size
    coord = step*(np.arange(raster_size) + .5) - specimen.size_mm/2
    x, y = np.meshgrid(coord, coord)
    _, idx = cKDTree(specimen.points_mm).query(np.column_stack((x.ravel(), y.ravel())))
    img = np.pad(labels[idx].reshape(x.shape), 1)
    def crossings(a, b):
        diff = a != b
        # An interface between two retained cells belongs to both perimeters.
        return np.count_nonzero(diff & (a != 0)) + np.count_nonzero(diff & (b != 0))
    axial = crossings(img[1:],img[:-1]) + crossings(img[:,1:],img[:,:-1])
    diag = crossings(img[1:,1:],img[:-1,:-1]) + crossings(img[1:,:-1],img[:-1,1:])
    return (pi/8) * (step/1000) * (axial + diag/sqrt(2))


def estimate_cracks(specimen, result, *, b, lmin):
    """Use the same continuous natural-fracture mass distribution as the parent run."""
    thickness = specimen.thickness_mm / 1000
    upper = result["Lmax"]
    # sqrt(area) for a mass-equivalent planar footprint. For L<t the parent
    # model treats the particle as cubic; assigning L² would double count mass.
    root_area_sum = 0.
    if upper > lmin:
        def integrand(log_length):
            length = np.exp(log_length)
            footprint_side = length * sqrt(min(1., length/thickness))
            return footprint_side * b * (upper/length)**b
        breaks = [np.log(thickness)] if lmin < thickness < upper else []
        root_area_sum = quad(integrand, np.log(lmin), np.log(upper), points=breaks)[0]
    k_hex, k_square, k_oblong = 2*sqrt(6*np.tan(pi/6)), 4., 5.
    notch = notch_length_m(specimen, result["core_radius_mm"])
    cell = cell_perimeter_m(specimen, result["retained_labels"], 512)
    cell_coarse = cell_perimeter_m(specimen, result["retained_labels"], 256)
    plate_perim = 4*specimen.size_mm/1000
    scores = {}
    for tag, k in [("hex", k_hex), ("square", k_square), ("oblong", k_oblong)]:
        total = (cell + k*root_area_sum - plate_perim)/2
        if not 0 <= notch <= total or total <= 0:
            raise ValueError("Inconsistent perimeter budget for the planar crack approximation.")
        scores["crack_m_"+tag] = total
        scores["x1_"+tag] = notch/total
    return dict(notch_m=notch, cell_perimeter_m=cell, cell_perimeter_coarse_m=cell_coarse,
                natural_root_area_sum_m=root_area_sum, plate_perimeter_m=plate_perim, **scores)
