"""Finite, nondegenerate stereochemical measurements without heavy backends."""
from __future__ import annotations

import math

from .io import require


def checked_dihedral(coords, indices):
    """Return a signed angle in degrees, or reject undefined geometry.

    A repeated atom, collapsed central bond, or collinear substituent must
    never be interpreted as a valid zero-degree (Z) double bond.
    """
    require(isinstance(indices, (list, tuple)) and len(indices) == 4,
            "E/Z dihedral requires four atom indices")
    require(all(type(i) is int and 0 <= i < len(coords) for i in indices),
            "E/Z dihedral atom indices must be valid integers")
    require(len(set(indices)) == 4, "E/Z dihedral requires four distinct atoms")
    try:
        points = [tuple(float(x) for x in coords[i]) for i in indices]
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError("Invalid E/Z dihedral coordinates") from exc
    require(all(len(p) == 3 and all(math.isfinite(x) for x in p) for p in points),
            "E/Z dihedral coordinates must be finite three-dimensional points")

    def subtract(a, b):
        return tuple(x - y for x, y in zip(a, b))

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))

    def norm(v):
        return math.hypot(*v)

    b0 = subtract(points[0], points[1])
    b1 = subtract(points[2], points[1])
    b2 = subtract(points[3], points[2])
    length = norm(b1)
    require(math.isfinite(length) and length > 1e-12, "Degenerate E/Z central bond")
    axis = tuple(x / length for x in b1)
    v = subtract(b0, tuple(dot(b0, axis) * x for x in axis))
    w = subtract(b2, tuple(dot(b2, axis) * x for x in axis))
    for projected, original in ((v, b0), (w, b2)):
        require(math.isfinite(norm(original)) and math.isfinite(norm(projected))
                and norm(projected) > 1e-12 * max(1.0, norm(original)),
                "Degenerate E/Z reference projection")
    # Normalize to avoid overflow without changing atan2's angle.
    v = tuple(x / norm(v) for x in v)
    w = tuple(x / norm(w) for x in w)
    cross = (axis[1]*v[2] - axis[2]*v[1],
             axis[2]*v[0] - axis[0]*v[2],
             axis[0]*v[1] - axis[1]*v[0])
    angle = math.degrees(math.atan2(dot(cross, w), dot(v, w)))
    require(math.isfinite(angle), "Nonfinite E/Z dihedral")
    return angle
