"""Write ``results/`` from ``params/``, and check that what is there is what the code gives now.

What it reads: ``params/model.json`` and ``params/quoted.json``. What it writes: ``results/circle.json`` (the
circular equilibria, Table 1, the stability windows, Proposition 4.3), ``results/barrier.json`` (the lower bound and
the saddle of Theorem 4.4, and the path of steepest descent from the saddle to the two circles), ``results/minimality.json`` (the numbers printed beside Proposition 4.5),
``results/buckled_shape.json`` (the shape of Figure 12, read from the exploration by ``filament/buckled_shape.py``) and ``results/MANIFEST.json`` (the SHA-256 of each, the parameter files they were made
from and the commit). No seed is needed: nothing here is sampled.

How it is run: ``python -m filament results`` writes; ``python -m filament results --check`` recomputes and compares,
writing nothing.

Guards: the circle of equation (16) must be a critical point of the discretised functional at every Lk of Table 1
(``hessian.circle_is_critical``); the saddle must be a critical point with one negative eigenvalue
(``barrier.saddle``); and ``check`` stops when a stored number differs from the recomputed one by more than a
relative 1e-7, or when the manifest does not match the files.
"""
from __future__ import annotations

import math
from typing import Any

import numpy as np

from . import barrier, buckled_shape, circle, hessian, minimality, static_barrier
from .params import model, quoted
from .paths import PARAMS, RESULTS, GuardError, git_commit, read_json, sha256_file, write_json

FILES = ("circle.json", "barrier.json", "minimality.json", "static_barrier.json", "buckled_shape.json")
TOLERANCE = 1e-7


def coefficients() -> circle.Coefficients:
    """The coefficients of the declared parameter record."""
    p = model()
    return circle.Coefficients(p["alpha_T"], p["alpha_K"], p["alpha_theta"])


def compute_circle() -> dict[str, Any]:
    """Table 1, the windows of Remark 4.2 and Table 2, equation (17), the decoupling, and Proposition 4.3."""
    p, q = model(), quoted()
    c, lam = coefficients(), p["lambda"]
    grid = hessian.Grid(p["grid_hessian"])
    table1 = {}
    for lk in p["linking_numbers"]:
        hessian.circle_is_critical(grid, c, lk, lam)
        radius, r0 = circle.equilibrium(c, lk, lam)
        modes = {}
        # Mode n = 0 has no sine part, so its Hessian is singular in those coordinates; it is the block (a0, r0) of
        # equation (17), checked below as det H0.
        for n in (n for n in p["fourier_modes_table1"] if n > 0):
            s = hessian.schur(hessian.mode_hessian(grid, c, n, lk, lam))
            modes[str(n)] = {"schur_eigenvalues": [float(x) for x in np.linalg.eigvalsh(s)],
                             "cross_block": float(np.abs(s[:4, 4:]).max())}
        table1[str(lk)] = {"R": radius, "r0": r0, "E": circle.energy(c, lk, lam),
                           "eckhaus": circle.eckhaus_margin(c, lk, lam) > 0,
                           "michell": circle.michell_margin(c, lk, lam) > 0,
                           "stable": circle.stable(c, lk, lam),
                           "schur_n2_min": modes["2"]["schur_eigenvalues"][0], "modes": modes}
    lo, hi = p["lambda_scan"]
    scan = np.linspace(lo, hi, 4991)
    windows = {
        "exists_lk1": circle.existence_threshold(c, 1),
        "exists_lk2": circle.existence_threshold(c, 2),
        "exists_lk3": circle.existence_threshold(c, 3),
        "stable_lk1": circle.eckhaus_edge(c, 1, circle.existence_threshold(c, 1) + 1e-9, hi),
        "stable_lk2_low": circle.eckhaus_edge(c, 2, circle.existence_threshold(c, 2) + 1e-9, 6.0),
        "stable_lk2_high": circle.michell_edge(c, 2, 5.0, hi),
        "lk2_r0_at_quoted": circle.equilibrium(c, 2, p["lambda_quoted_r0"])[1],
        "lambda_quoted_r0": p["lambda_quoted_r0"],
        "lk3_stable_points_in_scan": int(sum(circle.stable(c, 3, x) for x in scan)),
        "lk2_full_hessian_low": circle._root(
            lambda x: hessian.schur(hessian.mode_hessian(grid, c, 1, 2, x))[4, 4], 3.85, 6.0),
        "lk2_full_hessian_high": circle._root(
            lambda x: float(np.linalg.eigvalsh(hessian.schur(hessian.mode_hessian(grid, c, 2, 2, x))[:4, :4]).min()),
            5.0, 10.0),
    }
    if windows["lk3_stable_points_in_scan"] != 0:
        raise GuardError("Lk = 3 has a stable circle in the scanned range, which Table 2 says it has not")
    det = {f"{lk}_{x}": {"numeric": float(np.linalg.det(hessian.mode_hessian(grid, c, 0, lk, x)[np.ix_([0, 4], [0, 4])])),
                         "closed_form": circle.detH0(c, lk, x)} for lk, x in ((1, lam), (2, p["lambda_quoted_r0"]))}
    rho = p["rho_c"]
    c0, c1 = math.sqrt(2 * math.pi ** 4 / 90 - 1), math.sqrt(math.pi ** 2 / 3 - 2)
    cauchy = {}
    for lk, key in ((0, "C_R_Lk0"), (1, "C_R_Lk1")):
        sur = circle.lambda_sur(c, lk)
        cr = q[key]
        eps = sur / (2 * cr)
        cauchy[str(lk)] = {"lambda_sur": sur, "C_R_quoted": cr, "epsilon": eps, "lambda_loc": sur - cr * eps,
                           "real_coefficient_ratio_n2": hessian.fixed_modulus_ratio(grid, c, 2, lk)}
    return {"lambda": lam, "table1": table1, "windows": windows, "detH0": det,
            "fixed_modulus_limit": {"c0": c0, "c1": c1, "sigma": 2 * c0 * rho + c0 ** 2 * rho ** 2 + c1 ** 2 * rho ** 2,
                                    "rho_c": rho, "cauchy": cauchy},
            "chord_arc_circle": 2 / math.pi, "c_sob": (2 * math.pi) ** -0.5 + math.sqrt(math.pi)}


def compute_barrier() -> dict[str, Any]:
    """The lower bound and the circular saddle of Theorem 4.4, and the path of descent from the saddle to the circles."""
    p = model()
    c, lam = coefficients(), p["lambda"]
    saddle = barrier.saddle(c, lam, p["grid_saddle"])
    return {"lower_bound": barrier.lower_bound(c, lam, p["L_cutoff"]), "saddle": saddle,
            "descent": barrier.descent(c, lam, p["grid_saddle"], saddle["state"])}


def compute_minimality() -> dict[str, Any]:
    """The coercivity ratios on the slice, their least value and limit, and the cross-check of Proposition 4.5."""
    p = model()
    c, lam = coefficients(), p["lambda"]
    grid = hessian.Grid(p["grid_hessian"])
    out = {str(lk): minimality.summary(grid, c, lk, lam) for lk in (0, 1, -1)}
    if out["1"]["ratios"] != out["-1"]["ratios"]:
        raise GuardError("the circles with Lk = 1 and Lk = -1 do not have the same ratios, as reflection requires")
    out["fd_agreement_max"] = max(out[k]["fd_agreement"] for k in ("0", "1", "-1"))
    return out


def compute_static_barrier() -> dict[str, Any]:
    """The window, the repulsion threshold and the barrier interval of the proposed Remark 4.2 and Theorem 4.4."""
    return static_barrier.compute(coefficients())


def compute() -> dict[str, dict[str, Any]]:
    """Every result file, by name."""
    return {"circle.json": compute_circle(), "barrier.json": compute_barrier(), "minimality.json": compute_minimality(),
            "static_barrier.json": compute_static_barrier(), "buckled_shape.json": buckled_shape.compute()}


def write() -> dict[str, str]:
    """Compute and write ``results/`` and its manifest. Returns the SHA-256 of each file written."""
    for name, data in compute().items():
        write_json(RESULTS / name, data)
    manifest = {"commit": git_commit(), "params": {n: sha256_file(PARAMS / n) for n in ("model.json", "quoted.json", "static_barrier.json")},
                "files": {n: sha256_file(RESULTS / n) for n in FILES}}
    write_json(RESULTS / "MANIFEST.json", manifest)
    return manifest["files"]


def _compare(stored: Any, fresh: Any, where: str, problems: list[str]) -> None:
    """Add to problems every place where two results differ beyond the tolerance."""
    if isinstance(fresh, dict):
        if not isinstance(stored, dict) or set(stored) != set(fresh):
            problems.append(f"{where}: the keys differ")
            return
        for key in fresh:
            _compare(stored[key], fresh[key], f"{where}.{key}", problems)
    elif isinstance(fresh, list):
        if not isinstance(stored, list) or len(stored) != len(fresh):
            problems.append(f"{where}: the lengths differ")
            return
        for i, (a, b) in enumerate(zip(stored, fresh)):
            _compare(a, b, f"{where}[{i}]", problems)
    elif isinstance(fresh, bool) or isinstance(fresh, (str, int)) and not isinstance(fresh, float):
        if stored != fresh:
            problems.append(f"{where}: {stored!r} stored, {fresh!r} now")
    else:
        scale = max(abs(fresh), 1.0)
        # A residual of the order of rounding noise is compared on an absolute scale of 1e-7.
        if abs(stored - fresh) > max(TOLERANCE * scale, 1e-7):
            problems.append(f"{where}: {stored!r} stored, {fresh!r} now")


def manifest_problems() -> list[str]:
    """Where ``results/`` does not match its manifest, or the manifest does not match ``params/``."""
    path = RESULTS / "MANIFEST.json"
    if not path.exists():
        return ["results/MANIFEST.json is missing: run python -m filament results"]
    manifest = read_json(path)
    problems = [f"results/{n} is not the file the manifest records" for n in FILES
                if not (RESULTS / n).exists() or sha256_file(RESULTS / n) != manifest["files"].get(n)]
    problems += [f"params/{n} has changed since results/ was written: run python -m filament results"
                 for n, digest in manifest["params"].items() if sha256_file(PARAMS / n) != digest]
    return problems


def check() -> list[str]:
    """Recompute every result and list where the stored files differ from it; empty when they agree."""
    problems = manifest_problems()
    for name, fresh in compute().items():
        _compare(read_json(RESULTS / name), fresh, name, problems)
    return problems


def load(name: str) -> dict[str, Any]:
    """A result file, after checking it against the manifest. Stops if it does not match."""
    problems = manifest_problems()
    if problems:
        raise GuardError("; ".join(problems))
    return read_json(RESULTS / name)
