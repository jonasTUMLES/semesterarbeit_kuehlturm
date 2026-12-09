"""
me_table.py -- table mode of the year evaluation: the required Merkel number of the Poppe equations, computed once on a
grid and interpolated in every hour (idea of the predecessor's src/solvers/ntu_table.py: the arrangement's
characteristic computed once, stored on disk, interpolated in the outer loop, solved directly outside the table).

Why it works: for the fixed water temperatures of the task (T_W_i = 37 °C -> T_W_o = 25 °C) the Merkel number the Poppe
equations REQUIRE depends only on the inlet air (T_L, phi, p) and on the air-to-water ratio x = m_dot_L / m_dot_W.
It does not depend on the tower (fill, cross-section, height) nor on its size (all per kg/s of water). The tower only
enters through the Merkel number the fill PROVIDES (fill correlation, a closed formula). So one table serves every
design and every plant size of design.py.

Table (per grid point, poppe.design with m_dot_W = 1 kg/s, m_dot_L = x):
    ln Me_req, T_L_o, Y_o, h_L_o, m_dot_ev (per kg/s water), supersaturated (0/1)
  axes   T_L    -12 ... 38 °C, step 1 K        (Munich year: -10.7 ... 36.7 °C)
         phi    0.10 ... 0.99, step 0.05 + 0.99 (year: 0.12 ... 0.99 after weather.RH_MAX)
         p      92000, 94600, 97200 Pa          (year: 92190 ... 97180 Pa; Me_req changes about 1.5 % per 1000 Pa)
         x      0.15 ... 1.70, 72 points, geometric (fill range: G_L/G_W = 1.181/6.831 ... 4.186/2.687 = 0.17 ... 1.56)
  Me_req is interpolated as ln Me over ln x (power-law-like), linear in T_L, phi, p. Where poppe.design has no solution
  (too little air: driving force <= 0) the entry is NaN = infeasible.

The table is stored in cache/cooling_tower/ (git-ignored, as the predecessor's cache/ntu_tables/); the file name
carries the version and the water temperatures, so a changed setting builds a new table. 209,304 points, build time
about 80 min (once per machine). Grid chosen 2026-12-09 after three tests (docs/cooling-tower.md, "Table mode").

Use: evaluate.year(tower, method='table'). Hours the table cannot answer (min air, full air, root next to an infeasible
cell, state outside the axes) are solved directly with evaluate.control_point. The accuracy against the direct year is
checked in docs/cooling-tower.md ("Table mode").

Run:  python -m cooling_tower.me_table      (builds the table if missing and prints its size and build time)
"""

import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from cooling_tower import moist_air as ma
from cooling_tower import poppe as pp

TABLE_VERSION = 1                                    # bump when poppe.py or the axes change -> table rebuilt
T_AXIS = np.arange(-12.0, 38.0 + 1e-9, 1.0)          # [°C]
PHI_AXIS = np.append(np.arange(0.10, 0.95 + 1e-9, 0.05), 0.99)   # [-]
P_AXIS = np.array([92000.0, 94600.0, 97200.0])       # [Pa]
X_AXIS = np.geomspace(0.15, 1.70, 72)                # m_dot_L / m_dot_W [-]
N_INTERVALS = 10                                     # = evaluate.N_INTERVALS_OPERATION
CACHE_DIR = Path(__file__).resolve().parent.parent / 'cache' / 'cooling_tower'
FIELDS = ('lnMe', 'T_L_o', 'Y_o', 'h_L_o', 'm_ev', 'supersat')
_tables = {}                                          # in memory: file name -> MeTable


@dataclass
class MeTable:
    """Interpolators of the table fields over (T_L, phi, p, ln x)."""
    T_W_i: float
    T_W_o: float
    data: dict                                        # field -> array (len T, len phi, len p, len x)
    saturation: str = 'coolprop'                      # saturation model of poppe.design the table was built with
    build_s: float = float('nan')

    def __post_init__(self):
        axes = (T_AXIS, PHI_AXIS, P_AXIS, np.log(X_AXIS))
        self._interp = {f: RegularGridInterpolator(axes, self.data[f], bounds_error=False, fill_value=np.nan)
                        for f in FIELDS}

    def inside(self, T_L: float, phi: float, p: float) -> bool:
        """Is the ambient state inside the axes (else: solve directly)?"""
        return (T_AXIS[0] <= T_L <= T_AXIS[-1] and PHI_AXIS[0] <= phi <= PHI_AXIS[-1]
                and P_AXIS[0] <= p <= P_AXIS[-1])

    def Me_req(self, T_L: float, phi: float, p: float, x: float) -> float:
        """Required Merkel number at the air-to-water ratio x; NaN where the table has no solution."""
        return float(np.exp(self._interp['lnMe']((T_L, phi, p, np.log(x)))))

    def state(self, T_L: float, phi: float, p: float, x: float) -> dict:
        """All fields at one point (m_ev per kg/s of water)."""
        pt = (T_L, phi, p, np.log(x))
        out = {f: float(self._interp[f](pt)) for f in FIELDS}
        out['Me'] = float(np.exp(out.pop('lnMe')))
        return out


def build(T_W_i: float = 37.0, T_W_o: float = 25.0, saturation: str = 'coolprop', progress: bool = True) -> MeTable:
    """Solves poppe.design on every grid point (m_dot_W = 1 kg/s, m_dot_L = x)."""
    shape = (len(T_AXIS), len(PHI_AXIS), len(P_AXIS), len(X_AXIS))
    data = {f: np.full(shape, np.nan) for f in FIELDS}
    t0 = time.perf_counter()
    for i, T_L in enumerate(T_AXIS):
        for j, phi in enumerate(PHI_AXIS):
            for k, p in enumerate(P_AXIS):
                Y = ma.Y_inlet(T_L, phi, p)
                for m, x in enumerate(X_AXIS):
                    try:
                        r = pp.design(T_W_i, T_W_o, 1.0, x, T_L, Y, p, saturation=saturation, n_intervals=N_INTERVALS)
                    except ValueError:                # PoppeError or no solution near the pinch: infeasible
                        continue
                    data['lnMe'][i, j, k, m] = np.log(r.Me)
                    data['T_L_o'][i, j, k, m] = r.T_L_o
                    data['Y_o'][i, j, k, m] = r.Y_o
                    data['h_L_o'][i, j, k, m] = r.h_L_o
                    data['m_ev'][i, j, k, m] = r.m_dot_ev
                    data['supersat'][i, j, k, m] = float(r.supersaturated)
        if progress:
            print(f"  T_L = {T_L:5.1f} °C done, {time.perf_counter() - t0:.0f} s")
    return MeTable(T_W_i, T_W_o, data, saturation=saturation, build_s=time.perf_counter() - t0)


def _file(T_W_i: float, T_W_o: float, saturation: str = 'coolprop') -> Path:
    sat = '' if saturation == 'coolprop' else f'_{saturation}'
    return CACHE_DIR / f"me_table_v{TABLE_VERSION}_{T_W_i:g}_{T_W_o:g}{sat}.npz"


def get_table(T_W_i: float = 37.0, T_W_o: float = 25.0, saturation: str = 'coolprop',
              progress: bool = True) -> MeTable:
    """The table for these water temperatures: from memory, else from disk, else built and stored."""
    f = _file(T_W_i, T_W_o, saturation)
    if f.name in _tables:
        return _tables[f.name]
    if f.exists():
        z = np.load(f)
        ok = all(np.array_equal(z[a], b) for a, b in (('T', T_AXIS), ('phi', PHI_AXIS), ('p', P_AXIS), ('x', X_AXIS)))
        if ok:
            tab = MeTable(T_W_i, T_W_o, {fld: z[fld] for fld in FIELDS}, saturation=saturation,
                          build_s=float(z['build_s']))
            _tables[f.name] = tab
            return tab
    if progress:
        print(f"building the Merkel table {f.name} (duration depends on step size, t ~ 40-90 min) ...")
    tab = build(T_W_i, T_W_o, saturation=saturation, progress=progress)
    f.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(f, T=T_AXIS, phi=PHI_AXIS, p=P_AXIS, x=X_AXIS, build_s=tab.build_s, **tab.data)
    _tables[f.name] = tab
    return tab


if __name__ == '__main__':
    tab = get_table()
    n = tab.data['lnMe'].size
    n_nan = int(np.isnan(tab.data['lnMe']).sum())
    print(f"table {_file(tab.T_W_i, tab.T_W_o).name}: {n} points, {n_nan} infeasible, build {tab.build_s:.0f} s")
