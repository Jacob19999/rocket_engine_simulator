"""Generate real-fluid property tables for `res-props` (spec 01 §3.1) with CoolProp.

Usage (PowerShell or any shell):

    uv run --project tools python tools/gen_fluid_tables.py --fluids O2 CH4 N2

Per fluid this writes two files into `data/fluids/`:

    <fluid>.rft       property table (see "Container format" below)
    <fluid>.ref.rft   independent CoolProp reference points for the acceptance test

Table layout
------------
Primary table on a rectangular grid in (X = log10 rho, e). Both axes are
piecewise uniform (a few uniform segments) so lookup is O(1) while the dense
liquid / critical region is refined.

Two sheets are stored on the same grid:

* `sp_*`  single-phase sheet: the Helmholtz EOS evaluated directly at (rho, T(rho, e)).
          It is continued smoothly a couple of nodes into the dome (metastable
          states) so that bicubic Hermite interpolation never straddles the kink
          at the saturation line.
* `dm_*`  dome sheet: homogeneous-equilibrium (HEM) mixture, continued a couple
          of nodes outside the dome with the same analytic HEM relations
          (quality x < 0 or x > 1).

`*_x`, `*_y`, `*_xy` are derivatives with respect to X = log10(rho), e, and the
cross derivative. Invalid nodes are NaN.

The saturation line is tabulated on a uniform grid in theta = sqrt(1 - T/Tc),
in which the coexistence densities are regular at the critical point.

Container format
----------------
    bytes 0..8    magic b"RESFT001"
    bytes 8..16   u64 little-endian: header length H
    bytes 16..16+H  UTF-8 JSON header
    zero padding to a multiple of 8
    data block: little-endian f64 arrays; `arrays[i].offset` is relative to the data block
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import struct
import sys
import time
from pathlib import Path

import CoolProp
import CoolProp.CoolProp as CP
import numpy as np
from CoolProp import AbstractState

MAGIC = b"RESFT001"
LN10 = math.log(10.0)
R_U = 8.314462618  # J/(mol K), spec 01 §1

REPO = Path(__file__).resolve().parent.parent

# name -> CoolProp fluid. RP1 is a density-scaled n-dodecane surrogate (spec 01 §3.1).
FLUIDS: dict[str, dict] = {
    "O2": {"coolprop": "Oxygen"},
    "CH4": {"coolprop": "Methane"},
    "N2": {"coolprop": "Nitrogen"},
    "He": {"coolprop": "Helium"},
    "H2": {"coolprop": "Hydrogen"},
    "RP1": {"coolprop": "n-Dodecane", "surrogate": "rp1_surrogate.json"},
}

P_MIN = 1.0e3  # Pa
P_MAX = 100.0e6  # Pa
T_MAX = 1000.0  # K


# --------------------------------------------------------------------------- EOS wrapper


class Eos:
    """Direct Helmholtz-EOS evaluation at (rho, T) with no phase determination.

    `mass_scale` k implements the surrogate density scaling as a molar-mass
    scaling (M' = k M): rho' = k rho, and every mass-specific quantity is
    divided by k. This keeps the surrogate thermodynamically consistent
    (de = T ds - p dv still holds).
    """

    def __init__(self, cp_name: str, mass_scale: float = 1.0):
        self.name = cp_name
        self.k = mass_scale
        self.AS = AbstractState("HEOS", cp_name)
        self.AS.specify_phase(CoolProp.iphase_gas)  # imposed phase => no flash, pure EOS evaluation
        self.FL = AbstractState("HEOS", cp_name)  # for flashes (saturation, PT)
        self.Tt = self.FL.Ttriple()
        self.Tc = self.FL.T_critical()
        self.pc_reported = self.FL.p_critical()
        self.rhoc = self.FL.rhomass_critical() * self.k
        self.M = self.FL.molar_mass() * self.k
        self.R = R_U / self.M
        self.set(self.rhoc, self.Tc)
        self.pc = self.p()
        self.ec = self.e()
        self.hc = self.h()
        self.sc = self.s()

    def set(self, rho: float, T: float) -> None:
        self.AS.update(CoolProp.DmassT_INPUTS, rho / self.k, T)

    def p(self) -> float:
        return self.AS.p()

    def e(self) -> float:
        return self.AS.umass() / self.k

    def h(self) -> float:
        return self.AS.hmass() / self.k

    def s(self) -> float:
        return self.AS.smass() / self.k

    def cv(self) -> float:
        return self.AS.cvmass() / self.k

    def cp(self) -> float:
        return self.AS.cpmass() / self.k

    def c(self) -> float:
        return self.AS.speed_sound() / math.sqrt(self.k)

    def dp_dT(self) -> float:
        return self.AS.first_partial_deriv(CoolProp.iP, CoolProp.iT, CoolProp.iDmass)

    def dp_drho(self) -> float:
        return self.AS.first_partial_deriv(CoolProp.iP, CoolProp.iDmass, CoolProp.iT) / self.k

    def de_drho(self) -> float:
        return self.AS.first_partial_deriv(CoolProp.iUmass, CoolProp.iDmass, CoolProp.iT) / (self.k * self.k)

    # Cross derivatives in (rho, e). The surrogate scaling (rho' = k rho, e' = e/k) cancels.
    def d2p_drho_de(self) -> float:
        return self.AS.second_partial_deriv(CoolProp.iP, CoolProp.iDmass, CoolProp.iUmass, CoolProp.iUmass, CoolProp.iDmass)

    def d2T_drho_de(self) -> float:
        return self.AS.second_partial_deriv(CoolProp.iT, CoolProp.iDmass, CoolProp.iUmass, CoolProp.iUmass, CoolProp.iDmass)

    def mu(self) -> float:
        try:
            v = self.AS.viscosity()
            return v if math.isfinite(v) and v > 0 else math.nan
        except Exception:  # noqa: BLE001 - CoolProp raises ValueError for unsupported states
            return math.nan

    def kth(self) -> float:
        try:
            v = self.AS.conductivity()
            return v if math.isfinite(v) and v > 0 else math.nan
        except Exception:  # noqa: BLE001
            return math.nan

    # ---- solves on the bare EOS ------------------------------------------------

    def T_from_e(self, rho: float, e: float, T0: float, T_lo: float, T_hi: float) -> float:
        """Solve e(rho, T) = e for the branch connected to high temperature.

        Safeguarded Newton in a bracket [a, b]. Deep inside the dome a
        multiparameter EOS has unphysical branches (c_v <= 0); a step landing
        there is treated as "too cold" and bisected back toward the last hot
        point, so the solve cannot wander off the physical branch.
        Returns NaN on failure. The state is left at the solution.
        """
        a, b = T_lo, T_hi
        T = min(max(T0, T_lo), T_hi)
        for _ in range(200):
            try:
                self.set(rho, T)
                cv = self.cv()
                de = e - self.e()
                good = cv > 0.0 and math.isfinite(de)
            except Exception:  # noqa: BLE001
                good = False
            if not good:
                a = max(a, T)
                Tn = 0.5 * (T + b)
            else:
                if de > 0.0:
                    a = max(a, T)
                else:
                    b = min(b, T)
                Tn = T + de / cv
                if not (a < Tn < b):
                    Tn = 0.5 * (a + b)
            if abs(Tn - T) <= 2e-13 * T:
                try:
                    self.set(rho, Tn)
                    cv = self.cv()
                    resid = e - self.e()
                except Exception:  # noqa: BLE001
                    return math.nan
                if cv > 0.0 and abs(resid) <= 1e-9 * cv * Tn:
                    return Tn
                return math.nan  # converged onto the edge of an unphysical branch: no root
            T = Tn
        return math.nan

    def rho_from_pT(self, p: float, T: float, rho0: float) -> float:
        """Newton on p(rho, T) = p along an isotherm from rho0. NaN on failure."""
        rho = rho0
        for _ in range(100):
            try:
                self.set(rho, T)
                f = self.p() - p
                d = self.dp_drho()
            except Exception:  # noqa: BLE001
                return math.nan
            if not (d > 0.0):
                return math.nan
            rn = rho - f / d
            if rn <= 0.0:
                rn = 0.5 * rho
            if abs(rn - rho) <= 1e-13 * rho:
                self.set(rn, T)
                return rn
            rho = rn
        return math.nan

    def sat(self, T: float) -> dict[str, float]:
        """Saturation state at T from CoolProp's Maxwell solver."""
        out: dict[str, float] = {}
        k = self.k
        for tag, q in (("l", 0.0), ("v", 1.0)):
            self.FL.update(CoolProp.QT_INPUTS, q, T)
            out["p"] = self.FL.p() if tag == "l" else 0.5 * (out["p"] + self.FL.p())
            out["rho_" + tag] = self.FL.rhomass() * k
            out["e_" + tag] = self.FL.umass() / k
            out["h_" + tag] = self.FL.hmass() / k
            out["s_" + tag] = self.FL.smass() / k
            out["cp_" + tag] = self.FL.cpmass() / k
            try:
                out["mu_" + tag] = self.FL.viscosity()
            except Exception:  # noqa: BLE001
                out["mu_" + tag] = math.nan
            try:
                out["k_" + tag] = self.FL.conductivity()
            except Exception:  # noqa: BLE001
                out["k_" + tag] = math.nan
        return out


# --------------------------------------------------------------------------- axes


class Axis:
    """Piecewise-uniform axis. segments: list of (x0, x1, n_cells), contiguous."""

    def __init__(self, segments: list[tuple[float, float, int]]):
        self.segments = segments
        parts = []
        for k, (x0, x1, n) in enumerate(segments):
            pts = x0 + (x1 - x0) * np.arange(n + 1) / n
            parts.append(pts if k == 0 else pts[1:])
        self.nodes = np.concatenate(parts)

    def header(self, var: str) -> dict:
        return {"var": var, "segments": [{"x0": float(a), "x1": float(b), "n": int(n)} for a, b, n in self.segments]}


# --------------------------------------------------------------------------- saturation table

SAT_FIELDS = ["p", "rho_l", "rho_v", "e_l", "e_v", "h_l", "h_v", "s_l", "s_v", "cp_l", "cp_v", "mu_l", "mu_v", "k_l", "k_v"]
SAT_HERMITE = ["p", "rho_l", "rho_v", "e_l", "e_v", "h_l", "h_v", "s_l", "s_v"]


def fd4(y: np.ndarray, h: float) -> np.ndarray:
    """4th-order finite-difference derivative on a uniform grid."""
    d = np.empty_like(y)
    d[2:-2] = (y[:-4] - 8.0 * y[1:-3] + 8.0 * y[3:-1] - y[4:]) / (12.0 * h)
    d[0] = (-25.0 * y[0] + 48.0 * y[1] - 36.0 * y[2] + 16.0 * y[3] - 3.0 * y[4]) / (12.0 * h)
    d[1] = (-3.0 * y[0] - 10.0 * y[1] + 18.0 * y[2] - 6.0 * y[3] + y[4]) / (12.0 * h)
    d[-1] = (25.0 * y[-1] - 48.0 * y[-2] + 36.0 * y[-3] - 16.0 * y[-4] + 3.0 * y[-5]) / (12.0 * h)
    d[-2] = (3.0 * y[-1] + 10.0 * y[-2] - 18.0 * y[-3] + 6.0 * y[-4] - y[-5]) / (12.0 * h)
    return d


class SatTable:
    def __init__(self, eos: Eos, n: int):
        self.eos = eos
        self.n = n
        self.theta_max = math.sqrt(1.0 - eos.Tt / eos.Tc)
        self.h = self.theta_max / (n - 1)
        self.theta = self.h * np.arange(n)
        self.T = eos.Tc * (1.0 - self.theta**2)
        self.T[-1] = eos.Tt
        data = {f: np.full(n, np.nan) for f in SAT_FIELDS}
        ok = np.zeros(n, dtype=bool)
        for k in range(n - 1, 0, -1):
            try:
                st = eos.sat(float(self.T[k]))
            except Exception:  # noqa: BLE001
                continue
            good = st["rho_l"] > eos.rhoc > st["rho_v"] > 0 and st["p"] < eos.pc
            if k < n - 1 and ok[k + 1]:
                good = good and st["rho_l"] < data["rho_l"][k + 1] and st["rho_v"] > data["rho_v"][k + 1] and st["p"] > data["p"][k + 1]
            if not good:
                continue
            ok[k] = True
            for f in SAT_FIELDS:
                data[f][k] = st[f]
        # Reliable range: the longest all-good run ending at the triple point.
        k_rel = n - 1
        while k_rel > 1 and ok[k_rel - 1]:
            k_rel -= 1
        self.k_rel = k_rel
        self.theta_reliable = float(self.theta[k_rel])
        # Fill [0, k_rel) between the critical point and the first reliable node.
        crit = {
            "p": eos.pc, "rho_l": eos.rhoc, "rho_v": eos.rhoc, "e_l": eos.ec, "e_v": eos.ec,
            "h_l": eos.hc, "h_v": eos.hc, "s_l": eos.sc, "s_v": eos.sc,
        }  # fmt: skip
        w = self.theta[:k_rel] / self.theta[k_rel]
        for f in SAT_FIELDS:
            yk = data[f][k_rel]
            if f == "p":
                data[f][:k_rel] = crit["p"] - (crit["p"] - yk) * w**2
            elif f in crit:
                data[f][:k_rel] = crit[f] + (yk - crit[f]) * w
            else:
                data[f][:k_rel] = yk  # transport / cp: hold the last reliable value
        # Transport gaps (correlation not available): leave NaN, lookup reports it.
        self.data = data
        self.deriv = {f: fd4(data[f], self.h) for f in SAT_HERMITE}

    def ev(self, f: str, th: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Cubic Hermite value and d/dtheta. theta is clamped to the table."""
        th = np.asarray(th, dtype=float)
        bad = ~np.isfinite(th)
        th = np.clip(np.where(bad, 0.0, th), 0.0, self.theta_max)
        s = th / self.h
        k = np.minimum(s.astype(np.int64), self.n - 2)
        t = s - k
        y0, y1 = self.data[f][k], self.data[f][k + 1]
        d0, d1 = self.deriv[f][k] * self.h, self.deriv[f][k + 1] * self.h
        t2, t3 = t * t, t * t * t
        val = (2 * t3 - 3 * t2 + 1) * y0 + (t3 - 2 * t2 + t) * d0 + (-2 * t3 + 3 * t2) * y1 + (t3 - t2) * d1
        der = ((6 * t2 - 6 * t) * y0 + (3 * t2 - 4 * t + 1) * d0 + (-6 * t2 + 6 * t) * y1 + (3 * t2 - 2 * t) * d1) / self.h
        if np.any(bad):
            val = np.where(bad, np.nan, val)
            der = np.where(bad, np.nan, der)
        return val, der

    def theta_of_rho(self, rho: np.ndarray) -> np.ndarray:
        """Boundary theta*(rho): rho_l(theta) = rho for rho >= rho_c, rho_v(theta) = rho below.
        NaN where rho is outside the coexistence density range."""
        rho = np.asarray(rho, dtype=float)
        rl, rv = self.data["rho_l"], self.data["rho_v"]
        liq = rho >= self.eos.rhoc
        th = np.where(liq, np.interp(rho, rl, self.theta), np.interp(rho, rv[::-1], self.theta[::-1]))
        for _ in range(20):
            fl, dl = self.ev("rho_l", th)
            fv, dv = self.ev("rho_v", th)
            f = np.where(liq, fl, fv) - rho
            d = np.where(liq, dl, dv)
            th = np.clip(th - f / d, 0.0, self.theta_max)
        out = (rho > rl[-1]) | (rho < rv[-1])
        return np.where(out, np.nan, th)

    def hem(self, th: np.ndarray, v: np.ndarray) -> dict[str, np.ndarray]:
        """HEM mixture at saturation parameter theta and specific volume v (x may be outside [0,1])."""
        rl, drl = self.ev("rho_l", th)
        rv, drv = self.ev("rho_v", th)
        el, del_ = self.ev("e_l", th)
        ev, dev = self.ev("e_v", th)
        p, dp = self.ev("p", th)
        vl, vv = 1.0 / rl, 1.0 / rv
        dvl, dvv = -drl / rl**2, -drv / rv**2
        vlg, elg = vv - vl, ev - el
        with np.errstate(divide="ignore", invalid="ignore"):
            x = (v - vl) / vlg
            e_mix = el + x * elg
            D = (del_ + x * (dev - del_)) - (elg / vlg) * (dvl + x * (dvv - dvl))  # d e_mix / d theta at const v
            ratio = elg / vlg
        return {"x": x, "e": e_mix, "D": D, "p": p, "dp": dp, "elg_vlg": ratio}


# --------------------------------------------------------------------------- helpers


def dilate(mask: np.ndarray, n: int) -> np.ndarray:
    m = mask.copy()
    for _ in range(n):
        g = m.copy()
        g[1:, :] |= m[:-1, :]
        g[:-1, :] |= m[1:, :]
        m2 = g.copy()
        m2[:, 1:] |= g[:, :-1]
        m2[:, :-1] |= g[:, 1:]
        m = m2
    return m


def nan_gradient(f: np.ndarray, coord: np.ndarray, axis: int) -> np.ndarray:
    """Derivative of f along `axis` on a non-uniform grid, using only finite neighbours.
    3-point non-uniform central difference where both neighbours are valid, 2-point one-sided
    otherwise, NaN if the node has no valid neighbour."""
    f = np.moveaxis(f, axis, 0)
    n = f.shape[0]
    shape = (n,) + (1,) * (f.ndim - 1)
    x = coord.reshape(shape)
    out = np.full_like(f, np.nan)
    fm, f0, fp = f[:-2], f[1:-1], f[2:]
    h1, h2 = x[1:-1] - x[:-2], x[2:] - x[1:-1]
    central = -h2 / (h1 * (h1 + h2)) * fm + (h2 - h1) / (h1 * h2) * f0 + h1 / (h2 * (h1 + h2)) * fp
    fwd = np.full_like(f, np.nan)
    bwd = np.full_like(f, np.nan)
    fwd[:-1] = (f[1:] - f[:-1]) / (x[1:] - x[:-1])
    bwd[1:] = fwd[:-1]
    out[1:-1] = central
    use_f = ~np.isfinite(out) & np.isfinite(fwd)
    out[use_f] = fwd[use_f]
    use_b = ~np.isfinite(out) & np.isfinite(bwd)
    out[use_b] = bwd[use_b]
    return np.moveaxis(out, 0, axis)


def cross_derivative(fx: np.ndarray, fy: np.ndarray, X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    a = nan_gradient(fx, Y, 1)
    b = nan_gradient(fy, X, 0)
    both = np.isfinite(a) & np.isfinite(b)
    out = np.where(both, 0.5 * (a + b), np.where(np.isfinite(a), a, b))
    out = np.where(np.isfinite(fx) & ~np.isfinite(out), 0.0, out)
    return np.where(np.isfinite(fx), out, np.nan)


def write_container(path: Path, header: dict, arrays: dict[str, np.ndarray]) -> str:
    entries = []
    blobs = []
    off = 0
    for name, a in arrays.items():
        b = np.ascontiguousarray(a, dtype="<f8").tobytes()
        entries.append({"name": name, "dtype": "f64", "shape": list(a.shape), "offset": off, "nbytes": len(b)})
        blobs.append(b)
        off += len(b)
    header = dict(header)
    header["arrays"] = entries
    hb = json.dumps(header, indent=1).encode("utf-8")
    pad = (-(16 + len(hb))) % 8
    sha = hashlib.sha256()
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as fh:
        for chunk in (MAGIC, struct.pack("<Q", len(hb)), hb, b"\0" * pad, *blobs):
            fh.write(chunk)
            sha.update(chunk)
    return sha.hexdigest()


# --------------------------------------------------------------------------- table generation


def build_axes(eos: Eos, sat: SatTable, nx_gas: int, nx_dense: int, nx_liquid: int, ny: int) -> tuple[Axis, Axis]:
    Tt, Tc = eos.Tt, eos.Tc
    # density range: ideal-gas corner (T_MAX, P_MIN) to compressed liquid at (Tt, P_MAX)
    rho_lo = eos.rho_from_pT(P_MIN, T_MAX, P_MIN / (eos.R * T_MAX))
    rho_hi = eos.rho_from_pT(P_MAX, Tt, float(sat.data["rho_l"][-1]))
    if not (math.isfinite(rho_lo) and math.isfinite(rho_hi)):
        raise RuntimeError("could not bracket the density range")
    # Three density segments: dilute gas, the critical region, and the stiff
    # liquid (rho > 2 rho_c), where dp/drho is ~1e6 Pa per kg/m3 and the
    # reference EOS has large high-order density derivatives.
    x_lo, x_hi = math.log10(rho_lo), math.log10(rho_hi)
    x_a = math.log10(eos.rhoc / 3.0)
    x_b = math.log10(2.0 * eos.rhoc)
    dxg = (x_a - x_lo) / (nx_gas - 2)
    dxl = (x_hi - x_b) / (nx_liquid - 2)
    ax = Axis([(x_lo - 2 * dxg, x_a, nx_gas), (x_a, x_b, nx_dense), (x_b, x_hi + 2 * dxl, nx_liquid)])

    # energy range
    # lowest energy in range: somewhere on the triple-point isotherm between the saturated
    # liquid and p_max (not necessarily at either end, e.g. hydrogen)
    e_lo = float(sat.data["e_l"][-1])
    for rho in np.linspace(float(sat.data["rho_l"][-1]), rho_hi, 60):
        eos.set(float(rho), Tt)
        e_lo = min(e_lo, eos.e())
    eos.set(rho_lo, T_MAX)
    e_hi = eos.e()
    # Energy segments: cold liquid (the reference EOS has large high-order temperature
    # derivatives there and p(e) at constant rho is very steep), the rest of the dome up to
    # 1.25 Tc, then two gas segments.
    T_cold = Tt + 0.4 * (Tc - Tt)
    e_cold = float(sat.ev("e_l", np.array([math.sqrt(1.0 - T_cold / Tc)]))[0][0])
    cuts = [e_lo, e_cold]
    for Tb in (1.25 * Tc, 3.0 * Tc):
        if Tb < 0.9 * T_MAX:
            eos.set(eos.rhoc, Tb)
            cuts.append(eos.e())
    cuts.append(e_hi)
    weights = {3: [0.5, 0.5], 4: [0.4, 0.3, 0.3], 5: [0.4, 0.27, 0.165, 0.165]}[len(cuts)]
    ncells = [max(8, int(round(w * ny))) for w in weights]
    de0 = (cuts[1] - cuts[0]) / (ncells[0] - 2)
    de1 = (cuts[-1] - cuts[-2]) / (ncells[-1] - 2)
    cuts[0] -= 2 * de0
    cuts[-1] += 2 * de1
    ay = Axis([(cuts[k], cuts[k + 1], ncells[k]) for k in range(len(ncells))])
    return ax, ay


def generate(name: str, cfg: dict, out_dir: Path, nx_gas: int, nx_dense: int, nx_liquid: int, ny: int, n_sat: int, n_ref: int, seed: int) -> dict:
    t_start = time.time()
    surrogate = None
    mass_scale = 1.0
    if "surrogate" in cfg:
        surrogate = json.loads((REPO / "data" / "fluids" / cfg["surrogate"]).read_text(encoding="utf-8"))
        base = Eos(cfg["coolprop"])
        base.FL.update(CoolProp.PT_INPUTS, surrogate["p_ref_Pa"], surrogate["T_ref_K"])
        mass_scale = surrogate["rho_ref_kg_m3"] / base.FL.rhomass()
    eos = Eos(cfg["coolprop"], mass_scale)
    Tt, Tc = eos.Tt, eos.Tc
    print(f"[{name}] {cfg['coolprop']}: Tt={Tt:.4f} K  Tc={Tc:.4f} K  pc={eos.pc_reported / 1e6:.5f} MPa  rhoc={eos.rhoc:.3f}  mass_scale={mass_scale:.6f}")

    sat = SatTable(eos, n_sat)
    T_rel = Tc * (1 - sat.theta_reliable**2)
    print(f"[{name}] saturation table: {n_sat} nodes, reliable up to T = Tc - {Tc - T_rel:.3e} K")

    ax, ay = build_axes(eos, sat, nx_gas, nx_dense, nx_liquid, ny)
    X, Y = ax.nodes, ay.nodes
    nx, nyn = len(X), len(Y)
    rho_nodes = 10.0**X
    print(f"[{name}] grid {nx} x {nyn} nodes; rho {rho_nodes[0]:.4g}..{rho_nodes[-1]:.5g} kg/m3; e {Y[0]:.5g}..{Y[-1]:.5g} J/kg")

    # ---- dome geometry on the grid
    th_star = sat.theta_of_rho(rho_nodes)  # NaN outside coexistence densities
    liq_side = rho_nodes >= eos.rhoc
    e_l_star, _ = sat.ev("e_l", np.nan_to_num(th_star))
    e_v_star, _ = sat.ev("e_v", np.nan_to_num(th_star))
    e_dome = np.where(np.isfinite(th_star), np.where(liq_side, e_l_star, e_v_star), -np.inf)
    inside = Y[None, :] < e_dome[:, None]
    need_sp = dilate(~inside, 2)
    need_dm = dilate(inside, 2)

    # ---- single-phase sheet
    names_sp = ["p", "p_x", "p_y", "p_xy", "T", "T_x", "T_y", "T_xy", "s", "mu", "k", "cp"]
    sp = {k: np.full((nx, nyn), np.nan) for k in names_sp}
    T_lo, T_hi = 0.9 * Tt, 1.1 * T_MAX
    c_dev_max = 0.0
    n_eval = 0
    t0 = time.time()
    T_col_prev = np.full(nyn, np.nan)
    for i in range(nx):
        rho = float(rho_nodes[i])
        js = np.nonzero(need_sp[i])[0]
        T_col = np.full(nyn, np.nan)
        e_lo = -math.inf
        e_hi = math.inf
        try:
            eos.set(rho, T_hi)
            e_hi = eos.e()
        except Exception:  # noqa: BLE001
            pass
        try:
            eos.set(rho, T_lo)
            e_lo = eos.e()
        except Exception:  # noqa: BLE001
            pass
        T_prev = math.nan
        for j in js:
            e = float(Y[j])
            if e > e_hi or e < e_lo:
                T_prev = math.nan
                continue
            T0 = T_prev
            if not math.isfinite(T0):
                T0 = T_col_prev[j]
            if not math.isfinite(T0):
                T0 = T_lo + (T_hi - T_lo) * (e - e_lo) / (e_hi - e_lo) if math.isfinite(e_lo) and math.isfinite(e_hi) else Tc
            T = eos.T_from_e(rho, e, T0, T_lo, T_hi)
            if not math.isfinite(T) and T0 != Tc:
                T = eos.T_from_e(rho, e, 0.5 * (T_lo + T_hi), T_lo, T_hi)
            if not math.isfinite(T):
                T_prev = math.nan
                continue
            try:
                p = eos.p()
                cv = eos.cv()
                pT = eos.dp_dT()
                pr = eos.dp_drho()
                er = eos.de_drho()
                s = eos.s()
                cp = eos.cp()
                c_ref = eos.c()
                p_re = eos.d2p_drho_de()
                T_re = eos.d2T_drho_de()
            except Exception:  # noqa: BLE001
                T_prev = math.nan
                continue
            p_e = pT / cv
            p_r = pr - pT * er / cv
            T_e = 1.0 / cv
            T_r = -er / cv
            vals = (p, p_r, p_e, T_r, s, cp, p_re, T_re)
            if not all(math.isfinite(v) for v in vals):
                T_prev = math.nan
                continue
            c2 = p_r + p / rho**2 * p_e
            if c2 > 0 and math.isfinite(c_ref) and c_ref > 0 and not inside[i, j]:
                c_dev_max = max(c_dev_max, abs(math.sqrt(c2) / c_ref - 1.0))
            sp["p"][i, j] = p
            sp["p_x"][i, j] = p_r * rho * LN10
            sp["p_y"][i, j] = p_e
            sp["T"][i, j] = T
            sp["T_x"][i, j] = T_r * rho * LN10
            sp["T_y"][i, j] = T_e
            sp["p_xy"][i, j] = p_re * rho * LN10
            sp["T_xy"][i, j] = T_re * rho * LN10
            sp["s"][i, j] = s
            sp["cp"][i, j] = cp
            sp["mu"][i, j] = eos.mu()
            sp["k"][i, j] = eos.kth()
            T_col[j] = T
            T_prev = T
            n_eval += 1
        T_col_prev = T_col
    print(f"[{name}] single-phase sheet: {n_eval} nodes in {time.time() - t0:.1f} s; max |c_identity/c_CoolProp - 1| at nodes = {c_dev_max:.2e}")
    if c_dev_max > 1e-6:
        raise RuntimeError(f"sound-speed identity check failed ({c_dev_max:.3e}); derivative conversion is wrong")
    # Cross derivatives of p and T are analytic (CoolProp second partials). Report how far a
    # finite-difference estimate on the grid is from them, as a consistency check.
    fd = cross_derivative(sp["p_x"], sp["p_y"], X, Y)
    interior = np.isfinite(fd) & ~dilate(~np.isfinite(sp["p"]), 1) & ~inside
    if interior.any():
        dev = np.abs(fd[interior] - sp["p_xy"][interior]) / (np.abs(sp["p_xy"][interior]) + 1e-300)
        print(f"[{name}] analytic vs grid finite-difference d2p/dXde: median rel. difference {np.median(dev):.2e}")
    # entropy: de = T ds - p dv gives s_e = 1/T and s_X = -ln10 p/(rho T), hence s_Xe = -T_X/T^2
    sp["s_xy"] = -sp["T_x"] / sp["T"] ** 2

    # ---- dome sheet (HEM)
    t0 = time.time()
    V = np.broadcast_to((1.0 / rho_nodes)[:, None], (nx, nyn))
    E = np.broadcast_to(Y[None, :], (nx, nyn))
    TH = np.full((nx, nyn), np.nan)
    # inside nodes: bisection between the boundary theta*(rho) (hot end) and theta_max (triple point)
    ii, jj = np.nonzero(inside)
    if ii.size:
        v, e = V[ii, jj], E[ii, jj]
        a = th_star[ii].copy()
        b = np.full_like(a, sat.theta_max)
        fb = sat.hem(b, v)["e"] - e
        valid = fb < 0.0  # otherwise the state is below the triple-point temperature
        for _ in range(64):
            m = 0.5 * (a + b)
            fm = sat.hem(m, v)["e"] - e
            hot = fm > 0.0  # mixture energy too high => move to colder (larger theta)
            a = np.where(hot, m, a)
            b = np.where(hot, b, m)
        th = 0.5 * (a + b)
        for _ in range(3):
            st = sat.hem(th, v)
            th = np.clip(th - (st["e"] - e) / st["D"], 0.0, sat.theta_max)
        TH[ii, jj] = np.where(valid, th, np.nan)
    # extension rings: Newton from already-solved neighbours
    for _ring in range(2):
        solved = np.isfinite(TH)
        pad = np.pad(TH, 1, constant_values=np.nan)
        stack = np.stack([pad[1 + di : 1 + di + nx, 1 + dj : 1 + dj + nyn] for di in (-1, 0, 1) for dj in (-1, 0, 1) if (di, dj) != (0, 0)])
        cnt = np.sum(np.isfinite(stack), axis=0)
        guess = np.where(cnt > 0, np.nansum(stack, axis=0) / np.maximum(cnt, 1), np.nan)
        todo = need_dm & ~solved & np.isfinite(guess)
        ii, jj = np.nonzero(todo)
        if not ii.size:
            break
        v, e, th = V[ii, jj], E[ii, jj], guess[ii, jj]
        for _ in range(40):
            st = sat.hem(th, v)
            th = np.clip(th - (st["e"] - e) / st["D"], 0.0, sat.theta_max)
        st = sat.hem(th, v)
        good = (
            (np.abs(st["e"] - e) < 1e-9 * (np.abs(e) + abs(eos.ec) + 1.0))
            & (st["D"] < 0.0)
            & (th > sat.theta_reliable)
            & (th < sat.theta_max)
            & (st["x"] > -1.0)
            & (st["x"] < 2.0)
        )
        TH[ii, jj] = np.where(good, th, np.nan)
    TH[TH <= sat.theta_reliable] = np.nan
    ok = np.isfinite(TH)
    thv = np.where(ok, TH, sat.theta_max)
    st = sat.hem(thv, V)
    ok &= st["D"] < 0.0
    D = np.where(ok, st["D"], np.nan)
    T_th = -2.0 * Tc * thv
    dm = {
        "p": np.where(ok, st["p"], np.nan),
        "p_y": st["dp"] / D,
        "p_x": LN10 * V * st["dp"] * st["elg_vlg"] / D,
        "T": np.where(ok, Tc * (1.0 - thv**2), np.nan),
        "T_y": T_th / D,
        "T_x": LN10 * V * T_th * st["elg_vlg"] / D,
    }
    dm["p_xy"] = cross_derivative(dm["p_x"], dm["p_y"], X, Y)
    dm["T_xy"] = cross_derivative(dm["T_x"], dm["T_y"], X, Y)
    print(f"[{name}] dome sheet: {int(ok.sum())} nodes ({int(inside.sum())} inside) in {time.time() - t0:.1f} s")

    # ---- write table
    arrays: dict[str, np.ndarray] = {}
    for k in ["p", "p_x", "p_y", "p_xy", "T", "T_x", "T_y", "T_xy", "s", "s_xy", "mu", "k", "cp"]:
        arrays["sp_" + k] = sp[k]
    for k in ["p", "p_x", "p_y", "p_xy", "T", "T_x", "T_y", "T_xy"]:
        arrays["dm_" + k] = dm[k]
    arrays["sat_T"] = sat.T
    for f in SAT_FIELDS:
        arrays["sat_" + f] = sat.data[f]
    for f in SAT_HERMITE:
        arrays["sat_d_" + f] = sat.deriv[f]

    header = {
        "format": "res.fluid_table/1",
        "fluid": name,
        "coolprop_name": cfg["coolprop"],
        "coolprop_version": CoolProp.__version__,
        "eos_citation": f"CoolProp {CoolProp.__version__} HEOS backend, fluid '{cfg['coolprop']}', EOS reference key: "
        + CP.get_fluid_param_string(cfg["coolprop"], "BibTeX-EOS"),
        "surrogate": surrogate,
        "mass_scale": mass_scale,
        "molar_mass": eos.M,
        "R_specific": eos.R,
        "T_triple": Tt,
        "T_crit": Tc,
        "p_crit": eos.pc,
        "p_crit_reported": eos.pc_reported,
        "T_reducing": CP.PropsSI("T_reducing", cfg["coolprop"]),
        "rho_crit": eos.rhoc,
        "e_crit": eos.ec,
        "s_crit": eos.sc,
        "T_min": Tt,
        "T_max": T_MAX,
        "p_min": P_MIN,
        "p_max": P_MAX,
        "eos_T_max": eos.FL.Tmax(),
        "eos_p_max": eos.FL.pmax(),
        "axis_x": ax.header("log10_rho"),
        "axis_y": ay.header("e"),
        "sat": {"n": n_sat, "theta_max": sat.theta_max, "theta_reliable": sat.theta_reliable, "coordinate": "theta = sqrt(1 - T/T_crit)"},
        "notes": [
            "Invalid nodes are NaN. sp_* is the single-phase EOS continued into the dome (metastable); dm_* is HEM continued outside the dome.",
            "Values above eos_T_max are extrapolations of the reference EOS.",
        ],
    }
    path = out_dir / f"{name}.rft"
    sha = write_container(path, header, arrays)
    print(f"[{name}] wrote {path} ({path.stat().st_size / 1e6:.1f} MB) sha256={sha[:16]}…")

    # ---- reference points for the acceptance test (independent of the table)
    ref = reference_points(name, eos, sat, n_ref, seed)
    ref_header = {
        "format": "res.fluid_ref/1",
        "fluid": name,
        "coolprop_version": CoolProp.__version__,
        "seed": seed,
        "sampling": {
            "single_phase": "T ~ U[T_triple, T_max], log10 p ~ U[log10 p_min, log10 p_max]; density from CoolProp PT flash "
            "(Newton on the bare EOS above the flash temperature limit); p, e, c re-evaluated directly at (rho, T). "
            "Points CoolProp rejects (solid region above the melting line) are resampled.",
            "two_phase": "T ~ U[max(T_triple, T_sat(p_min)), T_hi], x ~ U(0,1); p_sat and phase properties from CoolProp QT flashes; "
            "c from the HEM isentropic derivative with saturation slopes by finite differences of QT flashes.",
            "two_phase_T_hi": ref["tp_T_hi"],
        },
        "table_sha256": sha,
    }
    ref_arrays = {k: v for k, v in ref.items() if isinstance(v, np.ndarray)}
    write_container(out_dir / f"{name}.ref.rft", ref_header, ref_arrays)
    print(f"[{name}] wrote reference points: {len(ref['sp_rho'])} single-phase, {len(ref['tp_rho'])} two-phase; total {time.time() - t_start:.1f} s")
    return {
        "fluid": name,
        "coolprop_name": cfg["coolprop"],
        "sha256": sha,
        "T_crit_K": Tc,
        "p_crit_Pa": eos.pc_reported,
        "rho_crit_kg_m3": eos.rhoc,
        "T_reducing_K": header["T_reducing"],
        "T_triple_K": Tt,
        "mass_scale": mass_scale,
        "citation": header["eos_citation"],
        "note": "T_crit/p_crit are the critical point of the EOS as located by CoolProp; T_reducing is the published critical temperature used as the EOS reducing parameter.",
    }


def reference_points(name: str, eos: Eos, sat: SatTable, n: int, seed: int) -> dict:
    rng = np.random.default_rng(seed)
    Tt, Tc, k = eos.Tt, eos.Tc, eos.k
    flash_T_max = 1.45 * eos.FL.Tmax()
    cols = {key: [] for key in ("sp_rho", "sp_e", "sp_p", "sp_T", "sp_c")}
    tries = 0
    while len(cols["sp_rho"]) < n and tries < 50 * n:
        tries += 1
        T = rng.uniform(Tt, T_MAX)
        p = 10.0 ** rng.uniform(math.log10(P_MIN), math.log10(P_MAX))
        rho = math.nan
        if T < flash_T_max:
            try:
                eos.FL.update(CoolProp.PT_INPUTS, p, T)
                if eos.FL.phase() == CoolProp.iphase_twophase:
                    continue
                rho = eos.FL.rhomass() * k
            except Exception:  # noqa: BLE001 - e.g. above the melting line
                continue
        else:
            rho = eos.rho_from_pT(p, T, p / (eos.R * T))
        if not math.isfinite(rho):
            continue
        try:
            eos.set(rho, T)
            pr, e, c = eos.p(), eos.e(), eos.c()
        except Exception:  # noqa: BLE001
            continue
        if not (math.isfinite(c) and c > 0 and abs(pr / p - 1.0) < 1e-6):
            continue
        for key, val in zip(cols, (rho, e, pr, T, c)):
            cols[key].append(val)

    # two-phase
    T_hi = Tc * (1.0 - max(sat.theta_reliable, 0.02) ** 2)
    # the dome below p_min is outside the table range (spec 01 §3.1: 1 kPa .. 100 MPa)
    T_lo = Tt
    if sat.data["p"][-1] < P_MIN:
        T_lo = float(np.interp(P_MIN * 1.001, sat.data["p"][::-1], sat.T[::-1]))
    tp = {key: [] for key in ("tp_rho", "tp_e", "tp_p", "tp_T", "tp_c", "tp_x")}
    tries = 0
    while len(tp["tp_rho"]) < n and tries < 50 * n:
        tries += 1
        T = rng.uniform(T_lo, T_hi)
        x = rng.uniform(0.0, 1.0)
        dT = 1e-4 * T
        Tm = min(max(T, T_lo + dT), T_hi - dT)  # stencil centre kept inside the valid range
        try:
            s0 = eos.sat(T)
            sm, sc_, sp_ = eos.sat(Tm - dT), eos.sat(Tm), eos.sat(Tm + dT)
        except Exception:  # noqa: BLE001
            continue

        def ddT(key: str, inv: bool = False) -> float:
            f = (lambda s: 1.0 / s[key]) if inv else (lambda s: s[key])
            ym, y0, yp = f(sm), f(sc_), f(sp_)
            # derivative at T of the parabola through the three stencil points
            return (yp - ym) / (2 * dT) + (yp - 2 * y0 + ym) / dT**2 * (T - Tm)

        vl, vv = 1.0 / s0["rho_l"], 1.0 / s0["rho_v"]
        v = vl + x * (vv - vl)
        e = s0["e_l"] + x * (s0["e_v"] - s0["e_l"])
        dvl, dvv = ddT("rho_l", True), ddT("rho_v", True)
        dsl, dsv = ddT("s_l"), ddT("s_v")
        dp = ddT("p")
        slg = s0["s_v"] - s0["s_l"]
        dv_dT_s = (dvl + x * (dvv - dvl)) - ((vv - vl) / slg) * (dsl + x * (dsv - dsl))
        c2 = -(v**2) * dp / dv_dT_s
        if not (c2 > 0 and math.isfinite(c2)):
            continue
        for key, val in zip(tp, (1.0 / v, e, s0["p"], T, math.sqrt(c2), x)):
            tp[key].append(val)

    out = {key: np.array(val) for key, val in {**cols, **tp}.items()}
    out["tp_T_hi"] = T_hi
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fluids", nargs="+", default=list(FLUIDS), choices=list(FLUIDS))
    ap.add_argument("--out", type=Path, default=REPO / "data" / "fluids")
    ap.add_argument("--nx-gas", type=int, default=150, help="cells in the gas density segment")
    ap.add_argument("--nx-dense", type=int, default=240, help="cells in the critical-region density segment (rho_c/3 .. 2 rho_c)")
    ap.add_argument("--nx-liquid", type=int, default=240, help="cells in the liquid density segment (rho > 2 rho_c)")
    ap.add_argument("--ny", type=int, default=600, help="cells along internal energy")
    ap.add_argument("--n-sat", type=int, default=2001, help="saturation-line nodes")
    ap.add_argument("--n-ref", type=int, default=10000, help="reference points per region for the acceptance test")
    ap.add_argument("--seed", type=int, default=20261110)
    args = ap.parse_args()

    summary = []
    for name in args.fluids:
        summary.append(generate(name, FLUIDS[name], args.out, args.nx_gas, args.nx_dense, args.nx_liquid, args.ny, args.n_sat, args.n_ref, args.seed))
    # index.json: critical / triple-point data per generated table, with the CoolProp citation
    index_path = args.out / "index.json"
    tables = {}
    if index_path.exists():
        tables = {t["fluid"]: t for t in json.loads(index_path.read_text(encoding="utf-8")).get("tables", [])}
    for t in summary:
        tables[t["fluid"]] = t
    index = {"generator": "tools/gen_fluid_tables.py", "coolprop_version": CoolProp.__version__, "tables": [tables[k] for k in sorted(tables)]}
    index_path.write_text(json.dumps(index, indent=1) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
