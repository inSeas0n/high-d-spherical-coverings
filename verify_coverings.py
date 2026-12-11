#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Zero-dependency exact rational Degree-1 Ray-Shooting verifier for S^3/S^4/S^5 spherical coverings.

Verifies all 86 exact rational polar-polytope certificates (12,385 oriented simplices across
D = 4, 5, 6 / S^3, S^4, S^5) using ONLY Python 3 standard library modules (fractions, math,
json, hashlib, struct, ast). Zero NumPy, SciPy, Qhull, or libm trust.

Checks performed per certificate:
  1. Exact integer matrix geometry (D >= 2, positive scale, nonzero vertex norms, exact-int indices).
  2. Distinct facet vertex sets (n_facets >= D + 1), strict positive orientation det(A_f) > 0.
  3. Exact Bareiss Gauss-Jordan solution A_f @ p_f == det_f * 1 verified row-by-row.
  4. Exact polar convexity <Q_int[j], p_f> <= det_f for ALL j = 0..M-1 and ALL facets f.
  5. Closed oriented (D-1)-manifold: every (D-1)-ridge has unsigned multiplicity == 2 and
     exact net signed incidence == 0, AND the dual facet adjacency graph is connected.
  6. Exact topological Degree-1 Ray-Shooting proof: facet-0 centroid x0 = sum_{v in f0} Q_int[v]
     lies strictly outside cone(f) for every other facet f != 0 (ruling out 2-sheet / 4-sheet /
     k-sheet branched covers and overlapping flat-face retriangulations).
  7. Exact 0-drift Fraction equality on U2_int, L2_int, R2_max, cos^2(rho) lower bound,
     Vol(conv(U))^2 lower bound, and pure-Fraction Taylor proof of rho_deg_ub.
  8. Pure-stdlib IEEE-754 .npy coordinate array consistency: int(round(X[i, j] * scale)) == Q_int[i][j].
  9. Built-in 14-case negative tamper control suite (including 2-sheet and 4-sheet branched octahedra).
 10. Optional --check-sha256 manifest verification over SHA256SUMS.txt (strict LF + full coverage).
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import re
import struct
import sys
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
_INT_STR_RE = re.compile(r"^[+-]?\d+$")

# 30-digit exact rational bracket on pi: PI_LB < pi < PI_UB
PI_LB = Fraction(3141592653589793238462643383279, 10**30)
PI_UB = Fraction(3141592653589793238462643383280, 10**30)


def sha256_file(path: Path) -> str:
    """Return lowercase hexadecimal SHA-256 digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def load_npy_float64(path: Path) -> tuple[tuple[int, ...], list[list[float]]]:
    """Pure-stdlib reader for 2D float64 NumPy .npy files (format v1.0, v2.0, v3.0)."""
    data = path.read_bytes()
    if len(data) < 10 or data[:6] != b"\x93NUMPY":
        raise ValueError(f"{path}: invalid .npy magic header")
    major, minor = data[6], data[7]
    if major == 1:
        header_len = struct.unpack("<H", data[8:10])[0]
        hdr_start = 10
    elif major in (2, 3):
        if len(data) < 12:
            raise ValueError(f"{path}: truncated .npy v{major}.{minor} header")
        header_len = struct.unpack("<I", data[8:12])[0]
        hdr_start = 12
    else:
        raise ValueError(f"{path}: unsupported .npy format version {major}.{minor}")

    hdr_end = hdr_start + header_len
    if hdr_end > len(data):
        raise ValueError(f"{path}: .npy header extends past EOF")
    encoding = "utf-8" if major >= 3 else "latin-1"
    try:
        header = ast.literal_eval(data[hdr_start:hdr_end].decode(encoding).strip())
    except (SyntaxError, ValueError, UnicodeDecodeError) as exc:
        raise ValueError(f"{path}: malformed .npy header literal: {exc}") from exc
    if not isinstance(header, dict):
        raise TypeError(f"{path}: malformed .npy header dict")

    for req_key in ("descr", "fortran_order", "shape"):
        if req_key not in header:
            raise ValueError(f"{path}: .npy header missing required key {req_key!r}")

    descr = header["descr"]
    fortran_order = header["fortran_order"]
    raw_shape = header["shape"]
    if not isinstance(descr, str):
        raise TypeError(f"{path}: invalid .npy descr type {type(descr).__name__}")
    if not isinstance(fortran_order, bool):
        raise TypeError(f"{path}: invalid .npy fortran_order {fortran_order!r}")
    if not isinstance(raw_shape, tuple) or len(raw_shape) != 2:
        raise ValueError(f"{path}: expected 2D shape tuple, got {raw_shape!r}")
    if not all(isinstance(dim, int) and not isinstance(dim, bool) and dim >= 0 for dim in raw_shape):
        raise ValueError(f"{path}: invalid negative or non-int .npy shape {raw_shape!r}")
    shape = (int(raw_shape[0]), int(raw_shape[1]))

    native_endian = "<" if sys.byteorder == "little" else ">"
    if descr == "<f8":
        endian = "<"
    elif descr == ">f8":
        endian = ">"
    elif descr in ("=f8", "f8"):
        endian = native_endian
    else:
        raise ValueError(f"{path}: expected float64 descr, got {descr!r}")

    nrows, ncols = shape
    count = nrows * ncols
    payload = data[hdr_end:]
    expected_bytes = count * 8
    if len(payload) != expected_bytes:
        raise ValueError(f"{path}: expected {expected_bytes} payload bytes, got {len(payload)}")

    flat = struct.unpack(f"{endian}{count}d", payload)
    if fortran_order:
        rows = [[flat[r + c * nrows] for c in range(ncols)] for r in range(nrows)]
    else:
        rows = [list(flat[r * ncols : (r + 1) * ncols]) for r in range(nrows)]
    return shape, rows


def bareiss_det_and_solve(A_int: list[list[int]], b_int: list[int]) -> tuple[int, list[int]]:
    """Exact integer Bareiss Gauss-Jordan elimination on [A | b].

    Returns (det, x) in exact Python ints such that A @ x == det * b, or (0, []) if singular.
    """
    d = len(A_int)
    if len(b_int) != d:
        raise ValueError(f"RHS length {len(b_int)} != matrix dim {d}")
    M = [row[:] + [b_int[idx]] for idx, row in enumerate(A_int)]
    sign = 1
    prev = 1
    for k in range(d):
        if M[k][k] == 0:
            piv = next((r for r in range(k + 1, d) if M[r][k] != 0), None)
            if piv is None:
                return 0, []
            M[k], M[piv] = M[piv], M[k]
            sign = -sign
        piv_v = M[k][k]
        for i in range(d):
            if i == k:
                continue
            mik = M[i][k]
            for j in range(k + 1, d + 1):
                num = piv_v * M[i][j] - mik * M[k][j]
                q, rem = divmod(num, prev)
                if rem != 0:
                    raise ArithmeticError(f"Bareiss exact division failed: {num} % {prev} = {rem}")
                M[i][j] = q
            M[i][k] = 0
        prev = piv_v
    det = sign * prev
    x = [sign * M[i][d] for i in range(d)]
    return det, x


def bareiss_det_and_solve_ones(A_int: list[list[int]]) -> tuple[int, list[int]]:
    """Exact integer Bareiss Gauss-Jordan elimination on [A | 1]."""
    return bareiss_det_and_solve(A_int, [1] * len(A_int))


def exact_cos_ub_deg(deg_frac: Fraction, n_pairs: int = 12) -> Fraction:
    """Provable pure-Fraction upper bound on cos(deg_frac * pi / 180) for deg_frac in [0, 180].

    Uses PI_LB < pi (so x_lb <= x and cos(x) <= cos(x_lb) since cos is strictly decreasing on [0, pi])
    and an even-order alternating Taylor truncation (+x^(4*n_pairs)/(4*n_pairs)!), whose omitted tail
    is strictly negative for all x_lb in (0, pi] and n_pairs >= 1.
    """
    if deg_frac < 0 or deg_frac > 180:
        raise ValueError(f"deg_frac must lie in [0, 180], got {deg_frac}")
    if n_pairs < 1:
        raise ValueError(f"n_pairs must be >= 1, got {n_pairs}")
    if deg_frac == 0:
        return Fraction(1)
    x_lb = (deg_frac * PI_LB) / 180
    x2 = x_lb * x_lb
    term = Fraction(1)
    total = Fraction(1)
    for m in range(1, 2 * n_pairs + 1):
        term = -term * x2 / ((2 * m - 1) * (2 * m))
        total += term
    return total


def _rigorous_sqrt_lb(val: Fraction) -> float:
    """Return float x proven to satisfy Fraction(x)^2 <= val."""
    if val <= 0:
        return 0.0
    x = math.sqrt(float(val))
    while x > 0.0 and Fraction(x) * Fraction(x) > val:
        x = math.nextafter(x, 0.0)
    return x


def _rigorous_acos_deg_ub(cos2_lb: Fraction) -> float:
    """Return float deg in [0, 90] proven in pure Fraction arithmetic to satisfy arccos(sqrt(cos2_lb)) <= deg."""
    if cos2_lb <= 0:
        return 90.0
    if cos2_lb >= 1:
        return 0.0
    c_approx = min(1.0, max(0.0, math.sqrt(float(cos2_lb))))
    deg = math.degrees(math.acos(c_approx))
    if deg <= 0.0:
        deg = math.nextafter(0.0, math.inf)
    for _ in range(32):
        if deg >= 90.0:
            return 90.0
        c_ub = exact_cos_ub_deg(Fraction(deg))
        if c_ub <= 0 or (c_ub * c_ub <= cos2_lb):
            return deg
        deg = math.nextafter(deg, math.inf)
    raise RuntimeError(f"Failed to certify exact rational acos upper bound for cos2_lb={float(cos2_lb):.15g}")


def _parse_exact_int(val: Any, label: str) -> tuple[int | None, str | None]:
    """Parse an exact integer (strictly rejecting bool, float, or non-integer strings)."""
    if isinstance(val, bool):
        return None, f"invalid_{label}"
    if isinstance(val, int):
        return val, None
    if isinstance(val, str):
        s = val.strip()
        if _INT_STR_RE.match(s):
            return int(s), None
    return None, f"invalid_{label}"


def _parse_claimed_fraction(
    num: int | str | None,
    den: int | str | None,
    label: str,
) -> tuple[Fraction | None, str | None]:
    if num is None and den is None:
        return None, None
    if num is None or den is None:
        return None, f"incomplete_claimed_{label}"
    n_int, err_n = _parse_exact_int(num, f"claimed_{label}")
    if err_n is not None or n_int is None:
        return None, err_n or f"invalid_claimed_{label}"
    d_int, err_d = _parse_exact_int(den, f"claimed_{label}")
    if err_d is not None or d_int is None:
        return None, err_d or f"invalid_claimed_{label}"
    if d_int <= 0:
        return None, f"nonpositive_claimed_{label}_den"
    return Fraction(n_int, d_int), None


def verify_covering_certificate_exact(
    Q_int: list[list[int]],
    simplices: list[list[int]],
    D: int,
    *,
    scale: int | None = None,
    allow_reorient: bool = False,
    claimed_cos2_lb_num: int | str | None = None,
    claimed_cos2_lb_den: int | str | None = None,
    claimed_vol2_lb_num: int | str | None = None,
    claimed_vol2_lb_den: int | str | None = None,
    claimed_U2_int: int | str | None = None,
    claimed_L2_int: int | str | None = None,
    claimed_R2_max_num: int | str | None = None,
    claimed_R2_max_den: int | str | None = None,
    claimed_rho_deg_ub: float | None = None,
) -> dict[str, Any]:
    """Zero-ConvexHull-trust, 100% exact integer + Fraction Degree-1 Ray-Shooting covering verifier."""
    if isinstance(D, bool) or not isinstance(D, int) or D < 2:
        return {"certified": False, "reason": f"invalid_dimension_{D}"}
    if scale is not None and (isinstance(scale, bool) or not isinstance(scale, int) or scale <= 0):
        return {"certified": False, "reason": f"invalid_scale_{scale}"}
    if not isinstance(Q_int, (list, tuple)):
        return {"certified": False, "reason": "invalid_Q_int_container"}
    if not isinstance(simplices, (list, tuple)):
        return {"certified": False, "reason": "invalid_simplices_container"}
    M = len(Q_int)
    if M < D + 1:
        return {"certified": False, "reason": f"too_few_points_{M}"}
    Q_rows: list[list[int]] = []
    for i, q in enumerate(Q_int):
        if not isinstance(q, (list, tuple)) or len(q) != D or not all(isinstance(v, int) and not isinstance(v, bool) for v in q):
            return {"certified": False, "reason": f"invalid_point_row_{i}"}
        Q_rows.append(list(q))

    norm2s = [sum(v * v for v in q) for q in Q_rows]
    L2_int = min(norm2s)
    U2_int = max(norm2s)
    if L2_int <= 0:
        return {"certified": False, "reason": "zero_norm_point"}

    if claimed_U2_int is not None:
        c_u2, err_u2 = _parse_exact_int(claimed_U2_int, "claimed_U2_int")
        if err_u2 is not None or c_u2 is None:
            return {"certified": False, "reason": err_u2 or "invalid_claimed_U2_int"}
        if c_u2 != U2_int:
            return {"certified": False, "reason": f"U2_int_drift_got_{U2_int}_claimed_{claimed_U2_int}"}
    if claimed_L2_int is not None:
        c_l2, err_l2 = _parse_exact_int(claimed_L2_int, "claimed_L2_int")
        if err_l2 is not None or c_l2 is None:
            return {"certified": False, "reason": err_l2 or "invalid_claimed_L2_int"}
        if c_l2 != L2_int:
            return {"certified": False, "reason": f"L2_int_drift_got_{L2_int}_claimed_{claimed_L2_int}"}

    n_facets = len(simplices)
    if n_facets < D + 1:
        return {"certified": False, "reason": f"too_few_facets_{n_facets}"}

    ridge_net: dict[tuple[int, ...], int] = {}
    ridge_abs: dict[tuple[int, ...], int] = {}
    ridge_facets: dict[tuple[int, ...], list[int]] = {}
    seen_facets: set[frozenset[int]] = set()
    oriented_simplices: list[list[int]] = []
    facet_polars: list[tuple[int, list[int]]] = []
    R2_unscaled_max = Fraction(0)
    det_sum = 0

    for fi, raw_simp in enumerate(simplices):
        if not isinstance(raw_simp, (list, tuple)) or len(raw_simp) != D:
            return {"certified": False, "reason": f"bad_facet_len_at_{fi}"}
        if not all(isinstance(v, int) and not isinstance(v, bool) for v in raw_simp):
            return {"certified": False, "reason": f"invalid_vertex_index_type_at_{fi}"}
        idxs = [int(v) for v in raw_simp]
        if any(v < 0 or v >= M for v in idxs):
            return {"certified": False, "reason": f"vertex_out_of_range_at_{fi}"}
        fset = frozenset(idxs)
        if len(fset) != D:
            return {"certified": False, "reason": f"repeated_vertex_in_facet_{fi}"}
        if fset in seen_facets:
            return {"certified": False, "reason": f"duplicate_facet_at_{fi}"}
        seen_facets.add(fset)

        Af = [Q_rows[i] for i in idxs]
        det_f, p_f = bareiss_det_and_solve_ones(Af)
        if det_f == 0:
            return {"certified": False, "reason": f"degenerate_simplex_at_{fi}"}
        if det_f < 0:
            if not allow_reorient:
                return {"certified": False, "reason": f"negative_orientation_at_{fi}"}
            idxs[0], idxs[1] = idxs[1], idxs[0]
            Af[0], Af[1] = Af[1], Af[0]
            det_f = -det_f
            p_f = [-v for v in p_f]

        # Independent row-by-row check of A_f @ p_f == det_f * 1
        for r in range(D):
            if sum(Af[r][c] * p_f[c] for c in range(D)) != det_f:
                return {"certified": False, "reason": f"polar_solve_mismatch_at_{fi}"}

        # Exact polar convexity: <Q_rows[j], p_f> <= det_f for ALL j = 0..M-1
        for j in range(M):
            qj = Q_rows[j]
            dot_j = sum(qj[c] * p_f[c] for c in range(D))
            if dot_j > det_f:
                excess = float(Fraction(dot_j - det_f, det_f))
                return {"certified": False, "reason": f"non_convex_facet_f={fi}_j={j}_excess={excess:.3e}"}

        # Oriented (D-1)-ridge incidence accumulation
        for r in range(D):
            ridge = [idxs[k] for k in range(D) if k != r]
            inv = 0
            rlen = len(ridge)
            for a in range(rlen):
                ra = ridge[a]
                for b in range(a + 1, rlen):
                    if ra > ridge[b]:
                        inv += 1
            key = tuple(sorted(ridge))
            sgn = (1 if (r % 2 == 0) else -1) * (1 if (inv % 2 == 0) else -1)
            ridge_net[key] = ridge_net.get(key, 0) + sgn
            ridge_abs[key] = ridge_abs.get(key, 0) + 1
            ridge_facets.setdefault(key, []).append(fi)

        p2 = sum(c * c for c in p_f)
        r2_u = Fraction(p2, det_f * det_f)
        R2_unscaled_max = max(R2_unscaled_max, r2_u)
        det_sum += det_f
        oriented_simplices.append(idxs)
        facet_polars.append((det_f, p_f))

    # Closed oriented manifold checks
    bad_mult = [k for k, v in ridge_abs.items() if v != 2]
    if bad_mult:
        return {"certified": False, "reason": f"ridge_multiplicity_error={len(bad_mult)}"}
    bad_net = [k for k, v in ridge_net.items() if v != 0]
    if bad_net:
        return {"certified": False, "reason": f"open_boundary_ridges={len(bad_net)}"}

    # Dual graph connectivity check (single connected shell around origin)
    adj: list[list[int]] = [[] for _ in range(n_facets)]
    for flist in ridge_facets.values():
        f0_idx, f1_idx = flist[0], flist[1]
        adj[f0_idx].append(f1_idx)
        adj[f1_idx].append(f0_idx)
    visited = [False] * n_facets
    stack = [0]
    visited[0] = True
    n_vis = 1
    while stack:
        u = stack.pop()
        for nb in adj[u]:
            if not visited[nb]:
                visited[nb] = True
                n_vis += 1
                stack.append(nb)
    if n_vis != n_facets:
        return {"certified": False, "reason": f"disconnected_dual_graph_{n_vis}_of_{n_facets}"}

    # Exact topological degree == 1 ray-shooting proof (rules out branched / multi-sheeted covers)
    f0_verts = oriented_simplices[0]
    x0 = [sum(Q_rows[v][c] for v in f0_verts) for c in range(D)]
    for fi in range(1, n_facets):
        det_f, p_f = facet_polars[fi]
        dot_x0 = sum(x0[c] * p_f[c] for c in range(D))
        if dot_x0 > D * det_f:
            return {"certified": False, "reason": f"degree1_polar_inconsistency_at_{fi}"}
        if dot_x0 == D * det_f:
            f_verts = oriented_simplices[fi]
            Af_T = [[Q_rows[f_verts[r]][c] for r in range(D)] for c in range(D)]
            det_t, bary = bareiss_det_and_solve(Af_T, x0)
            if det_t != det_f:
                return {"certified": False, "reason": f"degree1_solve_det_mismatch_at_{fi}"}
            for row_c in range(D):
                if sum(Af_T[row_c][r] * bary[r] for r in range(D)) != det_f * x0[row_c]:
                    return {"certified": False, "reason": f"degree1_solve_residual_at_{fi}"}
            if all(bv >= 0 for bv in bary):
                return {"certified": False, "reason": f"multi_sheeted_or_overlapping_facet_at_{fi}"}

    # Exact covering bound: cos^2(rho) >= 1 / (U2_int * R2_unscaled_max)
    cos2_lb = Fraction(1, U2_int) / R2_unscaled_max
    cos_lb = _rigorous_sqrt_lb(cos2_lb)
    rho_deg_ub = _rigorous_acos_deg_ub(cos2_lb)

    # Exact inscribed volume bound: Vol(U)^2 >= (det_sum / D!)^2 / U2_int^D
    dfact = math.factorial(D)
    vol_Q = Fraction(det_sum, dfact)
    vol2_lb = (vol_Q * vol_Q) / Fraction(U2_int**D)
    vol_lb = _rigorous_sqrt_lb(vol2_lb)

    claimed_r2, err_r2 = _parse_claimed_fraction(claimed_R2_max_num, claimed_R2_max_den, "R2_max")
    if err_r2 is not None:
        return {"certified": False, "reason": err_r2}
    if claimed_r2 is not None and R2_unscaled_max != claimed_r2:
        return {"certified": False, "reason": "R2_max_drift"}

    claimed_c2, err_c2 = _parse_claimed_fraction(claimed_cos2_lb_num, claimed_cos2_lb_den, "cos2_lb")
    if err_c2 is not None:
        return {"certified": False, "reason": err_c2}
    if claimed_c2 is not None and cos2_lb != claimed_c2:
        return {
            "certified": False,
            "reason": f"cos2_lb_drift_got_{float(cos2_lb):.15g}_claimed_{float(claimed_c2):.15g}",
        }

    claimed_v2, err_v2 = _parse_claimed_fraction(claimed_vol2_lb_num, claimed_vol2_lb_den, "vol2_lb")
    if err_v2 is not None:
        return {"certified": False, "reason": err_v2}
    if claimed_v2 is not None and vol2_lb != claimed_v2:
        return {
            "certified": False,
            "reason": f"vol2_lb_drift_got_{float(vol2_lb):.15g}_claimed_{float(claimed_v2):.15g}",
        }

    if claimed_rho_deg_ub is not None:
        if isinstance(claimed_rho_deg_ub, bool) or not isinstance(claimed_rho_deg_ub, (int, float)):
            return {"certified": False, "reason": "invalid_claimed_rho_deg_ub"}
        if not math.isfinite(claimed_rho_deg_ub) or claimed_rho_deg_ub < 0.0 or claimed_rho_deg_ub > 90.0:
            return {"certified": False, "reason": "out_of_range_claimed_rho_deg_ub"}
        c_ub = exact_cos_ub_deg(Fraction(claimed_rho_deg_ub))
        if c_ub > 0 and c_ub * c_ub > cos2_lb:
            return {"certified": False, "reason": "rho_deg_ub_unsound"}

    return {
        "certified": True,
        "M_pts": M,
        "D": D,
        "n_facets": n_facets,
        "scale": scale,
        "U2_int": U2_int,
        "L2_int": L2_int,
        "R2_max_num": R2_unscaled_max.numerator,
        "R2_max_den": R2_unscaled_max.denominator,
        "cos2_lb_num": cos2_lb.numerator,
        "cos2_lb_den": cos2_lb.denominator,
        "cos_rho_lb": cos_lb,
        "rho_deg_ub": rho_deg_ub,
        "det_sum": det_sum,
        "vol2_lb_num": vol2_lb.numerator,
        "vol2_lb_den": vol2_lb.denominator,
        "vol_lb": vol_lb,
    }


def verify_cert_file(cert_path: Path, npy_path: Path | None = None) -> dict[str, Any]:
    """Load and verify a single high_d_covering_cert_v1 JSON file (and optional companion .npy)."""
    try:
        cert = json.loads(cert_path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        return {"certified": False, "reason": f"cert_read_error:{exc}"}
    if not isinstance(cert, dict):
        return {"certified": False, "reason": "cert_json_not_object"}
    if cert.get("schema_version") != "high_d_covering_cert_v1":
        return {"certified": False, "reason": f"unexpected_schema_{cert.get('schema_version')}"}

    required_keys = (
        "D",
        "N",
        "Q_int",
        "simplices",
        "scale",
        "n_facets",
        "cos2_lb_num",
        "cos2_lb_den",
        "vol2_lb_num",
        "vol2_lb_den",
        "U2_int",
        "L2_int",
        "R2_max_num",
        "R2_max_den",
        "rho_deg_ub",
    )
    missing = [k for k in required_keys if k not in cert]
    if missing:
        return {"certified": False, "reason": f"missing_cert_keys:{','.join(missing)}"}

    D = cert["D"]
    N = cert["N"]
    Q_int = cert["Q_int"]
    simplices = cert["simplices"]
    scale = cert["scale"]
    n_facets_claimed = cert["n_facets"]
    if isinstance(N, bool) or not isinstance(N, int) or N <= 0:
        return {"certified": False, "reason": f"invalid_N_{N}"}
    if isinstance(n_facets_claimed, bool) or not isinstance(n_facets_claimed, int) or n_facets_claimed <= 0:
        return {"certified": False, "reason": f"invalid_n_facets_{n_facets_claimed}"}
    if not isinstance(Q_int, list) or len(Q_int) != N:
        return {"certified": False, "reason": f"N_mismatch_vs_{N}"}
    if not isinstance(simplices, list) or len(simplices) != n_facets_claimed:
        return {"certified": False, "reason": f"n_facets_mismatch_vs_{n_facets_claimed}"}

    res = verify_covering_certificate_exact(
        Q_int,
        simplices,
        D,
        scale=scale,
        allow_reorient=False,
        claimed_cos2_lb_num=cert["cos2_lb_num"],
        claimed_cos2_lb_den=cert["cos2_lb_den"],
        claimed_vol2_lb_num=cert["vol2_lb_num"],
        claimed_vol2_lb_den=cert["vol2_lb_den"],
        claimed_U2_int=cert["U2_int"],
        claimed_L2_int=cert["L2_int"],
        claimed_R2_max_num=cert["R2_max_num"],
        claimed_R2_max_den=cert["R2_max_den"],
        claimed_rho_deg_ub=cert["rho_deg_ub"],
    )
    if not res["certified"]:
        return res

    if "cos_rho_lb" in cert:
        c_lb_claimed = cert["cos_rho_lb"]
        if isinstance(c_lb_claimed, bool) or not isinstance(c_lb_claimed, (int, float)) or not math.isfinite(c_lb_claimed) or c_lb_claimed < 0.0:
            return {"certified": False, "reason": "invalid_claimed_cos_rho_lb"}
        cos2_exact = Fraction(int(res["cos2_lb_num"]), int(res["cos2_lb_den"]))
        if Fraction(c_lb_claimed) * Fraction(c_lb_claimed) > cos2_exact:
            return {"certified": False, "reason": "cos_rho_lb_unsound"}

    if npy_path is not None:
        try:
            shape, rows = load_npy_float64(npy_path)
        except (OSError, TypeError, ValueError) as exc:
            return {"certified": False, "reason": f"npy_read_error:{exc}"}
        if shape != (N, D):
            return {"certified": False, "reason": f"npy_shape_mismatch_{shape}_vs_{(N, D)}"}
        for i in range(N):
            for j in range(D):
                v = rows[i][j]
                if not math.isfinite(v):
                    return {"certified": False, "reason": f"npy_nonfinite_at_{i}_{j}"}
                if round(v * scale) != Q_int[i][j]:
                    return {"certified": False, "reason": f"npy_Q_int_mismatch_at_{i}_{j}"}
        res["npy_verified"] = True
    return res


def run_negative_controls() -> dict[str, Any]:
    """Execute 14 built-in negative tamper controls (proving zero vacuous passes)."""
    Q_oct = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]
    simps_oct = [
        [0, 2, 4],
        [2, 1, 4],
        [1, 3, 4],
        [3, 0, 4],
        [2, 0, 5],
        [1, 2, 5],
        [3, 1, 5],
        [0, 3, 5],
    ]
    # Positive baseline control: exact regular octahedron
    pos = verify_covering_certificate_exact(
        Q_oct,
        simps_oct,
        3,
        allow_reorient=False,
        claimed_cos2_lb_num=1,
        claimed_cos2_lb_den=3,
        claimed_vol2_lb_num=16,
        claimed_vol2_lb_den=9,
    )
    if not pos["certified"]:
        return {"passed": False, "reason": f"positive_octahedron_failed:{pos.get('reason')}", "cases": []}

    cases: list[tuple[str, dict[str, Any], str]] = []

    # 1. Open boundary (drop 1 facet)
    cases.append((
        "open_boundary",
        verify_covering_certificate_exact(Q_oct, simps_oct[:-1], 3, allow_reorient=False),
        "ridge_multiplicity",
    ))

    # 2. Duplicate facet
    cases.append((
        "duplicate_facet",
        verify_covering_certificate_exact(Q_oct, simps_oct + [simps_oct[0]], 3, allow_reorient=False),
        "duplicate_facet",
    ))

    # 3. Reversed orientation
    simps_flip = [list(s) for s in simps_oct]
    simps_flip[0][0], simps_flip[0][1] = simps_flip[0][1], simps_flip[0][0]
    cases.append((
        "reversed_orientation",
        verify_covering_certificate_exact(Q_oct, simps_flip, 3, allow_reorient=False),
        "negative_orientation",
    ))

    # 4. Non-convex exterior spike
    cases.append((
        "non_convex_spike",
        verify_covering_certificate_exact(Q_oct + [[2, 2, 2]], simps_oct, 3, allow_reorient=False),
        "non_convex_facet",
    ))

    # 5. Claimed cos^2 drift
    cases.append((
        "claimed_cos2_drift",
        verify_covering_certificate_exact(
            Q_oct, simps_oct, 3, allow_reorient=False, claimed_cos2_lb_num=101, claimed_cos2_lb_den=300
        ),
        "cos2_lb_drift",
    ))

    # 6. Claimed vol^2 drift
    cases.append((
        "claimed_vol2_drift",
        verify_covering_certificate_exact(
            Q_oct, simps_oct, 3, allow_reorient=False, claimed_vol2_lb_num=17, claimed_vol2_lb_den=9
        ),
        "vol2_lb_drift",
    ))

    # 7. Zero-norm vertex
    cases.append((
        "zero_norm_vertex",
        verify_covering_certificate_exact(Q_oct + [[0, 0, 0]], simps_oct, 3, allow_reorient=False),
        "zero_norm",
    ))

    # 8. Disconnected double copy (two disjoint octahedra)
    Q_two = Q_oct + Q_oct
    simps_two = simps_oct + [[v + 6 for v in s] for s in simps_oct]
    cases.append((
        "disconnected_double_octahedron",
        verify_covering_certificate_exact(Q_two, simps_two, 3, allow_reorient=False),
        "disconnected_dual_graph",
    ))

    # 9 & 10. Branched 2-sheeted and 4-sheeted octahedra (connected, det>0, ridge mult==2, net==0, convex!)
    for k_sheets in (2, 4):
        Q_br = [[0, 0, 1], [0, 0, -1]] + [[1, 0, 0], [0, 1, 0], [-1, 0, 0], [0, -1, 0]] * k_sheets
        eq = list(range(2, 2 + 4 * k_sheets))
        simps_br: list[list[int]] = []
        for idx in range(4 * k_sheets):
            a, b = eq[idx], eq[(idx + 1) % (4 * k_sheets)]
            simps_br.append([0, a, b])
            simps_br.append([1, b, a])
        cases.append((
            f"branched_{k_sheets}sheet_octahedron",
            verify_covering_certificate_exact(Q_br, simps_br, 3, allow_reorient=False),
            "multi_sheeted_or_overlapping_facet",
        ))

    # 11. Boolean coordinate tampering
    Q_bool: Any = [[True, 0, 0]] + Q_oct[1:]
    cases.append((
        "boolean_coordinate",
        verify_covering_certificate_exact(Q_bool, simps_oct, 3, allow_reorient=False),
        "invalid_point_row",
    ))

    # 12. Tightened unsound rho_deg_ub (1 ULP below arccos(1/sqrt(3)))
    bad_deg = math.nextafter(pos["rho_deg_ub"], 0.0)
    while True:
        c_ub = exact_cos_ub_deg(Fraction(bad_deg))
        if c_ub * c_ub > Fraction(1, 3):
            break
        bad_deg = math.nextafter(bad_deg, 0.0)
    cases.append((
        "unsound_rho_deg_ub",
        verify_covering_certificate_exact(Q_oct, simps_oct, 3, allow_reorient=False, claimed_rho_deg_ub=bad_deg),
        "rho_deg_ub_unsound",
    ))

    # 13. Non-integer float claimed bound truncation attempt
    bad_u2: Any = 1.5
    cases.append((
        "float_claimed_u2_truncation",
        verify_covering_certificate_exact(Q_oct, simps_oct, 3, allow_reorient=False, claimed_U2_int=bad_u2),
        "invalid_claimed_U2_int",
    ))

    # 14. Non-sequence dict masquerading as a point row
    Q_dict_row: Any = [{0: 1, 1: 0, 2: 0}] + Q_oct[1:]
    cases.append((
        "dict_point_row",
        verify_covering_certificate_exact(Q_dict_row, simps_oct, 3, allow_reorient=False),
        "invalid_point_row",
    ))

    results = []
    all_ok = True
    for name, res, expected_substr in cases:
        ok = (res.get("certified") is False) and (expected_substr in str(res.get("reason", "")))
        if not ok:
            all_ok = False
        results.append({
            "case": name,
            "rejected": res.get("certified") is False,
            "expected_reason": expected_substr,
            "actual_reason": res.get("reason", ""),
            "passed": ok,
        })
    return {"passed": all_ok, "n_cases": len(results), "cases": results}


def check_sha256_manifest(root: Path) -> dict[str, Any]:
    """Verify LF-normalized SHA256SUMS.txt integrity and complete bundle file coverage."""
    manifest = root / "SHA256SUMS.txt"
    if not manifest.is_file():
        return {"ok": False, "errors": [f"Missing manifest: {manifest}"], "checked": 0}
    raw = manifest.read_bytes()
    errors: list[str] = []
    if b"\r" in raw:
        errors.append("SHA256SUMS.txt contains CR (\\r\\n); LF-only is required")

    listed: dict[str, str] = {}
    for ln_no, line in enumerate(raw.decode("utf-8").splitlines(), 1):
        if not line.strip():
            continue
        if "  " not in line:
            errors.append(f"SHA256SUMS.txt:{ln_no}: malformed line (expected '<sha256>  <relpath>')")
            continue
        digest, rel = line.split("  ", 1)
        if len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
            errors.append(f"SHA256SUMS.txt:{ln_no}: invalid sha256 hex digest {digest!r}")
            continue
        if rel in listed:
            errors.append(f"SHA256SUMS.txt:{ln_no}: duplicate entry {rel!r}")
            continue
        listed[rel] = digest

    for rel, expected in sorted(listed.items()):
        p = root / rel
        if not p.is_file():
            errors.append(f"SHA256SUMS.txt: missing file {rel}")
            continue
        actual = sha256_file(p)
        if actual != expected:
            errors.append(f"SHA256SUMS.txt: digest mismatch for {rel} (got {actual}, expected {expected})")

    # Check coverage: every non-cache file in bundle except SHA256SUMS.txt must be listed
    ignore_parts = {"__pycache__", ".pytest_cache", ".ruff_cache", ".git"}
    actual_files: set[str] = set()
    for p in root.rglob("*"):
        if not p.is_file():
            continue
        rel_parts = p.relative_to(root).parts
        if any(part in ignore_parts for part in rel_parts):
            continue
        rel = p.relative_to(root).as_posix()
        if rel == "SHA256SUMS.txt":
            continue
        actual_files.add(rel)

    unlisted = sorted(actual_files - set(listed))
    if unlisted:
        errors.append(f"SHA256SUMS.txt: unlisted files present: {unlisted}")

    return {"ok": len(errors) == 0, "checked": len(listed), "errors": errors}


def verify_bundle(
    root: Path,
    *,
    check_sha256: bool = False,
    run_controls: bool = True,
) -> dict[str, Any]:
    """Verify the complete 86-covering archival bundle under root."""
    t0 = time.perf_counter()
    errors: list[str] = []

    sha_report: dict[str, Any] | None = None
    if check_sha256:
        sha_report = check_sha256_manifest(root)
        if not sha_report["ok"]:
            errors.extend(sha_report["errors"])

    neg_report: dict[str, Any] | None = None
    if run_controls:
        neg_report = run_negative_controls()
        if not neg_report["passed"]:
            errors.append("Negative tamper controls failed")

    table_path = root / "high_d_covering_table.json"
    if not table_path.is_file():
        return {
            "ok": False,
            "errors": errors + [f"Missing summary table: {table_path}"],
            "sha256": sha_report,
            "negative_controls": neg_report,
        }

    table = json.loads(table_path.read_text(encoding="utf-8"))
    if not isinstance(table, list) or not table:
        return {
            "ok": False,
            "errors": errors + ["high_d_covering_table.json must be a non-empty JSON list"],
            "sha256": sha_report,
            "negative_controls": neg_report,
        }

    seen_dn: set[tuple[int, int]] = set()
    total_simplices = 0
    by_dim: dict[int, dict[str, int]] = {}
    verified_count = 0

    for row in table:
        D, N = int(row["D"]), int(row["N"])
        if (D, N) in seen_dn:
            errors.append(f"Duplicate table entry for (D={D}, N={N})")
            continue
        seen_dn.add((D, N))

        cert_path = root / str(row["cert_path"])
        npy_path = root / str(row["npy_path"])
        if not cert_path.is_file():
            errors.append(f"(D={D}, N={N}): missing cert {cert_path}")
            continue
        if not npy_path.is_file():
            errors.append(f"(D={D}, N={N}): missing npy {npy_path}")
            continue

        cert_sha = sha256_file(cert_path)
        if cert_sha != row.get("cert_sha256"):
            errors.append(f"(D={D}, N={N}): table cert_sha256 mismatch")
            continue
        if "npy_sha256" in row and sha256_file(npy_path) != row["npy_sha256"]:
            errors.append(f"(D={D}, N={N}): table npy_sha256 mismatch")
            continue

        ver = verify_cert_file(cert_path, npy_path=npy_path)
        if not ver.get("certified"):
            errors.append(f"(D={D}, N={N}): exact verification failed: {ver.get('reason')}")
            continue

        # Cross-check summary table against exact verifier output (0 drift)
        if row.get("rational_certified") is not True:
            errors.append(f"(D={D}, N={N}): table rational_certified is not True")
            continue
        if int(row["n_facets"]) != int(ver["n_facets"]):
            errors.append(f"(D={D}, N={N}): table n_facets {row['n_facets']} != {ver['n_facets']}")
            continue
        if "cert_scale" in row and int(row["cert_scale"]) != int(ver["scale"]):
            errors.append(f"(D={D}, N={N}): table cert_scale {row['cert_scale']} != {ver['scale']}")
            continue
        tbl_c2, err_tc2 = _parse_claimed_fraction(row.get("cos2_lb_num"), row.get("cos2_lb_den"), "table_cos2_lb")
        ver_c2 = Fraction(int(ver["cos2_lb_num"]), int(ver["cos2_lb_den"]))
        if err_tc2 is not None or tbl_c2 is None or tbl_c2 != ver_c2:
            errors.append(f"(D={D}, N={N}): table cos2_lb mismatch")
            continue
        tbl_deg = row.get("cert_deg_ub")
        if isinstance(tbl_deg, bool) or not isinstance(tbl_deg, (int, float)) or not math.isfinite(tbl_deg) or not (0.0 <= tbl_deg <= 90.0):
            errors.append(f"(D={D}, N={N}): invalid table cert_deg_ub {tbl_deg!r}")
            continue
        c_ub_tbl = exact_cos_ub_deg(Fraction(tbl_deg))
        if c_ub_tbl > 0 and c_ub_tbl * c_ub_tbl > ver_c2:
            errors.append(f"(D={D}, N={N}): table cert_deg_ub unsound")
            continue
        if "cos_rho_lb" in row:
            tbl_clb = row["cos_rho_lb"]
            if isinstance(tbl_clb, bool) or not isinstance(tbl_clb, (int, float)) or not math.isfinite(tbl_clb) or tbl_clb < 0.0:
                errors.append(f"(D={D}, N={N}): invalid table cos_rho_lb {tbl_clb!r}")
                continue
            if Fraction(tbl_clb) * Fraction(tbl_clb) > ver_c2:
                errors.append(f"(D={D}, N={N}): table cos_rho_lb unsound")
                continue

        verified_count += 1
        nf = int(ver["n_facets"])
        total_simplices += nf
        slot = by_dim.setdefault(D, {"count": 0, "simplices": 0})
        slot["count"] += 1
        slot["simplices"] += nf

    # Ensure no orphan cert or coordinate files in certs/ or coords/
    certs_dir = root / "certs"
    if certs_dir.is_dir():
        table_certs = {str(r["cert_path"]) for r in table}
        disk_certs = {p.relative_to(root).as_posix() for p in certs_dir.glob("*.json")}
        orphans = sorted(disk_certs - table_certs)
        if orphans:
            errors.append(f"Orphan certificate files not in table: {orphans}")
    coords_dir = root / "coords"
    if coords_dir.is_dir():
        table_npys = {str(r["npy_path"]) for r in table}
        disk_npys = {p.relative_to(root).as_posix() for p in coords_dir.glob("*.npy")}
        orphan_npys = sorted(disk_npys - table_npys)
        if orphan_npys:
            errors.append(f"Orphan coordinate files not in table: {orphan_npys}")

    return {
        "ok": len(errors) == 0,
        "verified_count": verified_count,
        "expected_count": len(table),
        "total_simplices": total_simplices,
        "by_dim": {str(k): v for k, v in sorted(by_dim.items())},
        "sha256": sha_report,
        "negative_controls": neg_report,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "errors": errors,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Zero-dependency exact rational Degree-1 Ray-Shooting verifier for S^3/S^4/S^5 spherical coverings."
    )
    parser.add_argument("--root", type=Path, default=ROOT, help="Bundle root directory (default: script directory)")
    parser.add_argument("--cert", type=Path, default=None, help="Verify a single certificate JSON file")
    parser.add_argument("--npy", type=Path, default=None, help="Optional companion .npy file for --cert")
    parser.add_argument("--check-sha256", action="store_true", help="Verify SHA256SUMS.txt manifest and coverage")
    parser.add_argument(
        "--skip-negative-controls", action="store_true", help="Skip built-in 14-case negative tamper control suite"
    )
    parser.add_argument("--json", action="store_true", help="Print machine-readable JSON summary")
    args = parser.parse_args(argv)

    if args.cert is not None:
        res = verify_cert_file(args.cert, npy_path=args.npy)
        if args.json:
            print(json.dumps(res, indent=2))
        else:
            status = "PASS" if res.get("certified") else f"FAIL ({res.get('reason')})"
            print(f"{args.cert}: {status}")
        return 0 if res.get("certified") else 1

    report = verify_bundle(
        args.root,
        check_sha256=args.check_sha256,
        run_controls=not args.skip_negative_controls,
    )
    if args.json:
        print(json.dumps(report, indent=2))
    else:
        status = "PASS" if report["ok"] else "FAIL"
        print(
            f"[{status}] Verified {report['verified_count']}/{report['expected_count']} coverings "
            f"({report['total_simplices']} exact oriented simplices) in {report['elapsed_s']:.2f}s"
        )
        for d_str, info in report["by_dim"].items():
            d_val = int(d_str)
            print(f"  S^{d_val - 1} (D={d_val}): {info['count']} coverings, {info['simplices']} simplices")
        if report["negative_controls"] is not None:
            nc = report["negative_controls"]
            print(f"  Negative tamper controls: {nc['n_cases']}/{nc['n_cases']} rejected (passed={nc['passed']})")
        if report["sha256"] is not None:
            sh = report["sha256"]
            print(f"  SHA256SUMS.txt: {sh['checked']} files checked (ok={sh['ok']})")
        for err in report["errors"]:
            print(f"  ERROR: {err}", file=sys.stderr)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
