"""Radius of a tube from its integrated mean curvature (discrete differential geometry), numpy only.

A cylinder of radius r has H = (k1 + k2) / 2 = 1 / (2 r) everywhere, so over any piece of it  int H dA = A / (2 r)  and

    r = A / (2 int H dA).

On the mesh both integrals are sums over vertices (the convention of the simulation, core/src/geometry.cpp, and of the Blender add-on):
    int H dA at vertex i = 1/2 g_i . n_i,    g_i = 1/2 sum_j (cot a_ij + cot b_ij) (x_i - x_j)   (the area gradient)
    A_i = 1/3 of the area of the faces around i (barycentric dual area)
so a selection of vertices is a union of dual cells and needs no boundary correction. The normals are the area weighted vertex normals, turned to point away from
the axis (the line through the origin along x), so a tube reads a positive integral. The measure does not need the vertices to lie on a cylinder: it is the
radius of the cylinder that has the same area and the same total mean curvature.
"""
import numpy as np


def vertex_curvature_integrals(V, F):
    """(int H dA per vertex, dual area per vertex, vertex normals): outward positive for the normals returned (area weighted, not oriented)."""
    n = len(V)
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    cross = np.cross(b - a, c - a)
    two_area = np.linalg.norm(cross, axis=1)
    ok = two_area > 1e-30
    safe = np.where(ok, two_area, 1.0)
    cot = np.stack([np.einsum("ij,ij->i", b - a, c - a),
                    np.einsum("ij,ij->i", a - b, c - b),
                    np.einsum("ij,ij->i", a - c, b - c)], axis=1) / safe[:, None]
    cot[~ok] = 0.0
    grad = np.zeros_like(V)
    for k in range(3):
        i, j = F[:, (k + 1) % 3], F[:, (k + 2) % 3]
        d = 0.5 * cot[:, k, None] * (V[i] - V[j])
        np.add.at(grad, i, d)
        np.add.at(grad, j, -d)
    normal = np.zeros_like(V)
    for k in range(3):
        np.add.at(normal, F[:, k], cross)
    length = np.linalg.norm(normal, axis=1)
    normal = normal / np.where(length > 1e-30, length, 1.0)[:, None]
    area = np.bincount(F.ravel(), weights=np.repeat(two_area / 6.0, 3), minlength=n)
    return 0.5 * np.einsum("ij,ij->i", grad, normal), area, normal


def ddg_tube_radius(V, F, select):
    """Radius A / (2 int H dA) of the tube over the vertices of the boolean mask `select` (axis: the x axis). nan when the integral is not positive.

    The normals are oriented as a whole: the faces of a closed or open membrane are consistently wound, so one global flip (the sign of the
    sum of n . radial over the selection, weighted by the dual area) makes them point away from the axis.
    """
    hA, area, normal = vertex_curvature_integrals(V, F)
    sel = np.asarray(select, dtype=bool) & (area > 0)
    if not sel.any():
        return float("nan")
    radial = np.zeros_like(V)
    radial[:, 1:] = V[:, 1:]
    norm = np.linalg.norm(radial, axis=1)
    radial /= np.where(norm > 1e-30, norm, 1.0)[:, None]
    flip = 1.0 if np.sum(area[sel] * np.einsum("ij,ij->i", normal[sel], radial[sel])) >= 0 else -1.0
    integral = flip * hA[sel].sum()
    if integral <= 0:
        return float("nan")
    return float(area[sel].sum() / (2.0 * integral))
