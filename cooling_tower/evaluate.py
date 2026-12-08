"""
evaluate.py -- operation of a designed tower: the air flow that reaches the water target, and the water outlet
temperature at a given air flow.

In every operating point the Merkel number the Poppe equations REQUIRE must equal the Merkel number the fill
PROVIDES (fill correlation at the actual loadings):

    Me_req(T_W_o, m_dot_L, ambient)  =  Me_fill = c1 G_W^c2 G_L^c3 L_fi^(1 + c4),   G_L = m_dot_L / A_fr

Me_req comes from poppe.design (the design calculation is reused, no separate rating integration). Two problems:

  1. air_flow_for_target (building block 2): T_W_o is the target (25 °C), the air flow is unknown -> brentq on
     m_dot_L. More air lowers Me_req and raises Me_fill, so the residual falls monotonically: exactly one root.
  2. rate (building block 3): the air flow is given, T_W_o is unknown -> brentq on T_W_o. A colder water outlet needs
     a larger Me_req, Me_fill does not depend on T_W_o: again exactly one root. Needed where the target is not hit
     exactly: the smallest air flow already overcools (winter), or full air flow is not enough (hot hours).

Where poppe.design has no solution (driving force <= 0: too little air, or a water outlet the air cannot reach) the
residual is set to the large positive value INFEASIBLE: such a point would need "infinitely much" fill. The residual
stays monotonic, so brentq still finds the root, which always lies in the feasible part.

Decisions (2026-11-22): smallest air flow = lower end of the tested air loading of the fill correlation (no
extrapolation); overcooling is accepted (no bypass); frost is only flagged; the warming of the air by the fan is
neglected.

  3. control_point (building block 4): one hour. Air flow for the target (block 2); if the smallest air flow already
     overcools, the rating at m_dot_L_min (block 3, decision B); if not even full air flow is enough, the rating at
     full air flow (limited hour). For the resulting point: pressure drop and fan power (pressure_drop.py), heat
     rejected, evaporation, flags. Result row with the column names of comparison/evaluate.run_point where they fit.

  4. year / annual_summary (building block 5): control_point for every (stride-th) hour of the climate year
     (src/inputs/weather.py of the predecessor), one row per hour; annual energy, water and hours per module.

Pump power (pump_power, decision 2026-11-29): the static lift of Kloppers (2003, App. U, Eq. U.3),
P = m_W g (H_3 + L_fi + L_sp), extended by the nozzle pressure and divided by the pump efficiency:

    P_pump = m_W [g (H_3 + L_fi + L_sp) + Delta_p_nozzle / rho_W] / eta_pump

  Delta_p_nozzle = 35 kPa  Thacker (1997), Sec. 2.5, p. 13: injection pressure of cooling tower nozzles 25-90 kPa,
                           35 kPa adequate for the atomisation without undue water loss (medium pressure nozzles of
                           mechanical draught towers, 20-100 kPa, p. 1-2)
  eta_pump = 0.9           as the predecessor (Towler 2022, Sec. 20.7); Nitsche (2020, Sec. 3.5.1, p. 192): same
                           formula N = V H rho g / eta with eta of pump and motor (example there: 50 %)
  H_3                      FlowPath.H_3 from geometry.TowerGeometry: d_F + 0.1 m (0.58 m for the design tower)
  L_sp = 0.15 m            FlowPath.L_sp, Kloppers' fill tests
Pipe friction in riser and distribution is neglected for now. The pump runs with the constant water flow, so
P_pump is the same in every hour. rho_W = 1000 kg/m^3 as the predecessor.

Water: evaporation only (drift and blowdown in water_balance.py).

Run:  python -m cooling_tower.evaluate [stride] [table]   (tower of hand_design.design_tower; full year about 1 h with
CoolProp, stride 4 about 15 min; with 'table' the table mode (me_table.py), about 40 s, file name ..._table.csv; result in output/cooling_tower_year_stride<n>.csv, output/ is git-ignored; then
year_report.report writes the monthly table and the figure next to it). The stride must not divide 24 (use e.g. 5
or 7), otherwise every row falls on the same time of day.
"""

import math
import sys
import time
import warnings
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from scipy.optimize import brentq

from cooling_tower import moist_air as ma
from cooling_tower import poppe as pp
from cooling_tower import pressure_drop as pdp
from cooling_tower.fill import FillCorrelation

INFEASIBLE = 1.0e6       # residual where poppe.design has no solution (would need "infinitely much" fill)
G = 9.81                 # [m/s^2] as Nitsche 2020, Sec. 3.5.1
RHO_W = 1000.0           # [kg/m^3] water density for the pump (as the predecessor)
DP_NOZZLE = 35.0e3       # [Pa] nozzle pressure (Thacker 1997, p. 13)
ETA_PUMP = 0.9           # [-] pump efficiency (predecessor, Towler 2022, Sec. 20.7)
T_W_MIN = 0.01           # [°C] lowest water outlet temperature considered (liquid water)
DT_TOP = 1.0e-3          # [K] upper end of the T_W_o search: T_W_i - DT_TOP (Me_req -> 0)
TARGET_TOL = 0.01        # [K] target met if T_W_o <= target + TARGET_TOL; same value as comparison/config.TARGET_TOL
N_INTERVALS_OPERATION = 10   # RK4 intervals in operation: Me differs from 20 / 40 intervals by < 1e-5 (rel.), test
XTOL_AIR_REL = 1.0e-4        # tolerance of the air-flow search, relative to the design air flow


# =============================================================================
# 1. The designed tower
# =============================================================================

@dataclass(frozen=True)
class Tower:
    """What is built (result of the design). Areas in m^2, flows in kg/s, air flows as DRY air."""
    A_fr: float                # frontal area of the fill
    L_fi: float                # fill height [m]
    m_dot_W: float             # water flow (fixed: the cooling task)
    m_dot_L_design: float      # air flow at full fan speed = design air flow
    fill: FillCorrelation      # Poppe correlation of the fill (fill.film_fill_poppe())
    path: pdp.FlowPath | None = None   # air path for the pressure drop (fan area, drift eliminator, ...); needed by
                                       # control_point

    @property
    def G_W(self) -> float:
        return self.m_dot_W / self.A_fr

    @property
    def m_dot_L_min(self) -> float:
        """Smallest air flow: lower end of the tested air loading of the fill correlation (decision A)."""
        return self.fill.G_L_range[0] * self.A_fr

    def Me_fill(self, m_dot_L: float) -> float:
        """Merkel number the fill provides at the air flow m_dot_L (warns outside the tested range)."""
        return self.fill.Me(self.G_W, m_dot_L / self.A_fr, self.L_fi)


class NotBracketed(ValueError):
    """The root is not inside the search interval. side = 'low': the low end is already on the far side (smallest air
    flow already cools enough / water would be cooled to T_W_MIN); side = 'high': the high end is not enough."""

    def __init__(self, message: str, side: str):
        super().__init__(message)
        self.side = side


def _Me_req(T_W_i, T_W_o, m_dot_W, m_dot_L, T_L, Y, p, **poppe_kw) -> float:
    """Required Merkel number from poppe.design; INFEASIBLE where the Poppe equations have no solution.
    Besides PoppeError (driving force <= 0) a plain ValueError can come from deep inside the integration close to the
    pinch: the air enthalpy of a trial outlet humidity leaves the range of moist_air.T_L_from_h_L (-40..60 °C). It
    is treated as infeasible as well. Invalid inputs are checked here first, so they still raise."""
    if not T_W_i > T_W_o or m_dot_W <= 0.0 or m_dot_L <= 0.0:
        raise ValueError(f"invalid operating point: T_W_i = {T_W_i}, T_W_o = {T_W_o}, m_dot_W = {m_dot_W}, "
                         f"m_dot_L = {m_dot_L}")
    try:
        return pp.design(T_W_i, T_W_o, m_dot_W, m_dot_L, T_L, Y, p, **poppe_kw).Me
    except ValueError:                         # PoppeError is a ValueError
        return INFEASIBLE


# =============================================================================
# 2. Building block 2: air flow for a given water outlet temperature
# =============================================================================

def air_flow_for_target(tower: Tower, T_W_i: float, T_W_o: float, T_L: float, Y: float, p: float,
                        m_dot_L_lo: float | None = None, m_dot_L_hi: float | None = None, xtol: float = 1e-6,
                        **poppe_kw) -> tuple:
    """Dry air flow [kg/s] at which the tower cools the water exactly from T_W_i to T_W_o [°C] at the ambient state
    T_L [°C], Y [kg/kg], p [Pa]. Returns (m_dot_L, PoppeResult). Search interval [m_dot_L_min, m_dot_L_design] unless
    given. Raises NotBracketed: side 'low' = already the smallest air flow reaches T_W_o, side 'high' = not even the
    largest one does. poppe_kw go to poppe.design (n_intervals, saturation, ...)."""
    lo = tower.m_dot_L_min if m_dot_L_lo is None else m_dot_L_lo
    hi = tower.m_dot_L_design if m_dot_L_hi is None else m_dot_L_hi

    def residual(m_dot_L: float) -> float:
        return _Me_req(T_W_i, T_W_o, tower.m_dot_W, m_dot_L, T_L, Y, p, **poppe_kw) - tower.Me_fill(m_dot_L)

    r_lo, r_hi = residual(lo), residual(hi)
    if r_lo <= 0.0:
        raise NotBracketed(f"already the smallest air flow {lo:.4f} kg/s cools to {T_W_o} °C "
                           f"(Me_req - Me_fill = {r_lo:.3e})", side='low')
    if r_hi > 0.0:
        raise NotBracketed(f"not even the largest air flow {hi:.4f} kg/s cools to {T_W_o} °C "
                           f"(Me_req - Me_fill = {r_hi:.3e})", side='high')
    m_dot_L = brentq(residual, lo, hi, xtol=xtol)
    return m_dot_L, pp.design(T_W_i, T_W_o, tower.m_dot_W, m_dot_L, T_L, Y, p, **poppe_kw)


# =============================================================================
# 3. Building block 3: water outlet temperature for a given air flow (rating)
# =============================================================================

def T_W_o_limit(T_L: float, Y: float, p: float, saturation: str = 'coolprop') -> float:
    """Lower limit of the water outlet temperature in counterflow [°C]: the water temperature at which saturated air
    has the enthalpy of the inlet air, h''_L(T*) = h_L,i -- below it the driving force at the bottom of the fill is
    negative. Slightly below the wet-bulb temperature (there h''(T_wb) = h_L,i + (Y_sat - Y) c_pW T_wb). Only the lower
    end of the search in rate()."""
    Y_sat_fn = pp.saturation_function(saturation)
    h_L_i = ma.h_L(T_L, Y)
    f = lambda T: ma.h_L_sat_W(T, Y_sat_fn(T, p)) - h_L_i
    # bracket: at T_L + 1 K saturated air holds more enthalpy than the inlet air (saturated air at the air temperature
    # has at least the enthalpy of the air itself); at 0 °C less in all but cold hours, else go down to -40 °C
    lo = 0.0 if f(0.0) < 0.0 else -40.0
    return brentq(f, lo, T_L + 1.0, xtol=1e-6)


def rate(tower: Tower, m_dot_L: float, T_W_i: float, T_L: float, Y: float, p: float, xtol: float = 1e-4,
         **poppe_kw) -> tuple:
    """Water outlet temperature [°C] of the tower at the dry air flow m_dot_L [kg/s] and the ambient state T_L [°C],
    Y [kg/kg], p [Pa]. Returns (T_W_o, PoppeResult). Search interval [max(T*, T_W_MIN), T_W_i - DT_TOP], T* from
    T_W_o_limit. Raises NotBracketed(side='low') if the fill would cool the water down to T_W_MIN (frost, decision C:
    the caller flags it)."""
    Me_fill = tower.Me_fill(m_dot_L)
    lo = max(T_W_o_limit(T_L, Y, p, poppe_kw.get('saturation', 'coolprop')), T_W_MIN)
    hi = T_W_i - DT_TOP

    def residual(T_W_o: float) -> float:
        return _Me_req(T_W_i, T_W_o, tower.m_dot_W, m_dot_L, T_L, Y, p, **poppe_kw) - Me_fill

    if residual(lo) <= 0.0:
        raise NotBracketed(f"the fill would cool the water to {lo:.2f} °C or below (frost)", side='low')
    if residual(hi) > 0.0:                    # cannot happen for Me_fill > 0 (Me_req -> 0 at T_W_i); guard only
        raise NotBracketed(f"no solution up to T_W_i - {DT_TOP} K", side='high')
    T_W_o = brentq(residual, lo, hi, xtol=xtol)
    return T_W_o, pp.design(T_W_i, T_W_o, tower.m_dot_W, m_dot_L, T_L, Y, p, **poppe_kw)


# =============================================================================
# 4. Building block 4: one operating point (one hour)
# =============================================================================

def pump_head(tower: Tower, dp_nozzle: float = DP_NOZZLE) -> float:
    """Delivery head of the tower [m water column]: static lift H_3 + L_fi + L_sp (Kloppers 2003, Eq. U.3) plus the
    nozzle pressure as head, Delta_p_nozzle / (rho_W g). Pipe friction neglected."""
    if tower.path is None:
        raise ValueError("Tower.path (FlowPath) is needed for the heights H_3 and L_sp")
    return tower.path.H_3 + tower.L_fi + tower.path.L_sp + dp_nozzle / (RHO_W * G)


def pump_power(tower: Tower, dp_nozzle: float = DP_NOZZLE, eta: float = ETA_PUMP) -> float:
    """Electric pump power [W] = m_W g H / eta (Nitsche 2020, Sec. 3.5.1, with V rho = m_W), H = pump_head.
    Equal to m_W [g (H_3 + L_fi + L_sp) + Delta_p_nozzle / rho_W] / eta."""
    return tower.m_dot_W * G * pump_head(tower, dp_nozzle) / eta


def control_point(tower: Tower, T_L: float, Y: float, p: float, T_W_i: float = 37.0, T_W_target: float = 25.0,
                  saturation: str = 'coolprop', n_intervals: int = N_INTERVALS_OPERATION) -> dict:
    """One hour of operation at the ambient state T_L [°C], Y [kg/kg], p [Pa]: the fan runs the smallest air flow
    that reaches T_W_target, within [m_dot_L_min, m_dot_L_design]. Returns the result row:

      regime      'controlled' (air flow found for the target), 'min_air' (already the smallest air flow overcools,
                  decision B) or 'full_air' (full air flow, target not reachable)
      T_a_amb, Y_amb, T_c_i, T_c_o [°C, kg/kg]: ambient air, water in / out (column names of the predecessor)
      m_dot_c     circulating water [kg/s] (= tower.m_dot_W; drift in water_balance.py)
      T_a_o, Y_a_o, supersat: air leaving the fill
      Q_kW        heat rejected to the air, m_dot_L (h_L,o - h_L,i) [kW] (air-side energy balance)
      m_dot_a     dry air flow [kg/s];  load = m_dot_a / m_dot_L_design;  V_dot_a = volume flow at the fan [m^3/s]
      v_fill      mean air velocity in the fill [m/s];  Delta_p_a [Pa];  P_fan [W];  P_pump [W] (pump_power)
      m_dot_ev    evaporated water [kg/s];  Me (= Me_req = Me_fill)
      target_met  T_c_o <= T_W_target + TARGET_TOL;  limited = not target_met
      freeze      ambient below 0 °C or the fill would cool the water to T_W_MIN (decision C: flagged only)
      fill_in_range  G_L (and G_W, L_fi) inside the tested range of the fill correlation
    """
    if tower.path is None:
        raise ValueError("Tower.path (FlowPath) is needed for the pressure drop")
    kw = dict(saturation=saturation, n_intervals=n_intervals)
    water_frost = False
    try:
        m_dot_L, r = air_flow_for_target(tower, T_W_i, T_W_target, T_L, Y, p,
                                         xtol=XTOL_AIR_REL * tower.m_dot_L_design, **kw)
        regime, T_W_o = 'controlled', T_W_target
    except NotBracketed as e:
        regime = 'min_air' if e.side == 'low' else 'full_air'
        m_dot_L = tower.m_dot_L_min if e.side == 'low' else tower.m_dot_L_design
        try:
            T_W_o, r = rate(tower, m_dot_L, T_W_i, T_L, Y, p, **kw)
        except NotBracketed:                       # the fill would cool the water to T_W_MIN: frost (decision C)
            water_frost = True
            T_W_o = T_W_MIN
            r = pp.design(T_W_i, T_W_o, tower.m_dot_W, m_dot_L, T_L, Y, p, **kw)

    return _result_row(tower, regime, T_L, Y, p, T_W_i, T_W_o, T_W_target, m_dot_L, r.T_L_o, r.Y_o, r.h_L_o,
                       r.m_dot_ev, r.supersaturated, r.Me, water_frost, saturation, source='direct')


def _result_row(tower: Tower, regime: str, T_L: float, Y: float, p: float, T_W_i: float, T_W_o: float,
                T_W_target: float, m_dot_L: float, T_L_o: float, Y_o: float, h_L_o: float, m_dot_ev: float,
                supersat: bool, Me: float, water_frost: bool, saturation: str, source: str) -> dict:
    """The result row of one hour from the solved point (pressure drop, fan power, heat, flags); shared by the direct
    solution (control_point) and the table mode (control_point_table). source = 'direct' or 'table'."""
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        tower.fill.check_range(tower.G_W, m_dot_L / tower.A_fr, tower.L_fi)
    fill_in_range = not w
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')            # range of the loss coefficients = range of the fill tests
        dp = pdp.tower_pressure_drop(tower.path, tower.m_dot_W, m_dot_L, tower.L_fi, T_L, Y, T_L_o, Y_o, p,
                                     saturation=saturation)
    Q = m_dot_L * (h_L_o - ma.h_L(T_L, Y))
    target_met = T_W_o <= T_W_target + TARGET_TOL
    return dict(regime=regime, T_a_amb=T_L, Y_amb=Y, p=p, m_dot_c=tower.m_dot_W, T_c_i=T_W_i, T_c_o=T_W_o,
                T_a_o=T_L_o, Y_a_o=Y_o, supersat=supersat,
                Q_kW=Q / 1e3, m_dot_a=m_dot_L, load=m_dot_L / tower.m_dot_L_design, V_dot_a=dp.V_F,
                v_fill=dp.v_fill, Delta_p_a=dp.dp, P_fan=pdp.fan_power(dp), P_pump=pump_power(tower),
                m_dot_ev=m_dot_ev, Me=Me,
                target_met=target_met, limited=not target_met,
                freeze=(T_L < 0.0) or water_frost, fill_in_range=fill_in_range, source=source)


def control_point_table(tower: Tower, table, T_L: float, phi: float, p: float, T_W_i: float = 37.0,
                        T_W_target: float = 25.0, saturation: str = 'coolprop',
                        n_intervals: int = N_INTERVALS_OPERATION) -> dict:
    """control_point with the required Merkel number from the table (me_table.MeTable) instead of poppe.design:
    brentq on the air-to-water ratio x = m_dot_L / m_dot_W for Me_req(x) = Me_fill(x m_dot_W). Hours the table cannot
    answer are solved directly (control_point, source 'direct'): other water temperatures or saturation model than the
    table's, state
    outside the axes, air flows outside the x axis, min air / full air (the water outlet is not the target there),
    and a root next to an infeasible cell (NaN)."""
    Y = ma.Y_inlet(T_L, phi, p)

    def direct() -> dict:
        return control_point(tower, T_L, Y, p, T_W_i=T_W_i, T_W_target=T_W_target, saturation=saturation,
                             n_intervals=n_intervals)

    from cooling_tower import me_table
    m_W = tower.m_dot_W
    x_lo, x_hi = tower.m_dot_L_min / m_W, tower.m_dot_L_design / m_W
    if (table.T_W_i, table.T_W_o, table.saturation) != (T_W_i, T_W_target, saturation) \
            or not table.inside(T_L, phi, p) \
            or x_lo < me_table.X_AXIS[0] or x_hi > me_table.X_AXIS[-1]:
        return direct()

    def residual(x: float) -> float:
        Me = table.Me_req(T_L, phi, p, x)
        if math.isnan(Me):
            return INFEASIBLE
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return Me - tower.Me_fill(x * m_W)

    if residual(x_lo) <= 0.0 or residual(x_hi) > 0.0:     # min air / full air: water outlet is not the target
        return direct()
    x = brentq(residual, x_lo, x_hi, xtol=XTOL_AIR_REL * x_hi)
    st = table.state(T_L, phi, p, x)
    if math.isnan(st['Me']):                                # root at the edge of the infeasible region
        return direct()
    m_dot_L = x * m_W
    return _result_row(tower, 'controlled', T_L, Y, p, T_W_i, T_W_target, T_W_target, m_dot_L, st['T_L_o'],
                       st['Y_o'], st['h_L_o'], st['m_ev'] * m_W, st['supersat'] > 0.5, st['Me'], False,
                       saturation, source='table')


# =============================================================================
# 5. Building block 5: the climate year
# =============================================================================

def year(tower: Tower, df: pd.DataFrame | None = None, stride: int = 1, T_W_i: float = 37.0,
         T_W_target: float = 25.0, saturation: str = 'coolprop', n_intervals: int = N_INTERVALS_OPERATION,
         progress_every: int = 0, method: str = 'direct', table=None) -> pd.DataFrame:
    """control_point for every stride-th hour of the climate year (default: the predecessor's Munich year,
    weather.load_year, relative humidity capped at weather.RH_MAX). Inlet humidity from T, phi, p with CoolProp
    (moist_air.Y_inlet, as the predecessor). One row per hour, index = UTC hour. An hour that fails is kept with
    the message in the column 'error' (the year runs to the end; annual_summary counts these hours).
    method = 'direct' (poppe.design in every hour) or 'table' (me_table: required Merkel number interpolated, the
    hours the table cannot answer solved directly; column 'source'). table: a me_table.MeTable, else get_table()."""
    from src.inputs import weather
    if method not in ('direct', 'table'):
        raise ValueError(f"method must be 'direct' or 'table', not {method!r}")
    if method == 'table' and table is None:
        from cooling_tower import me_table
        table = me_table.get_table(T_W_i, T_W_target, saturation)
    df = weather.load_year() if df is None else df
    states = weather.hourly_states(df, stride)
    rows, t0 = [], time.perf_counter()
    for k, (ts, st) in enumerate(states, start=1):
        T_L, phi, p = st['T_a_i'], st['phi'], st['p_a']
        try:
            if method == 'table':
                row = control_point_table(tower, table, T_L, phi, p, T_W_i=T_W_i, T_W_target=T_W_target,
                                          saturation=saturation, n_intervals=n_intervals)
            else:
                row = control_point(tower, T_L, ma.Y_inlet(T_L, phi, p), p, T_W_i=T_W_i, T_W_target=T_W_target,
                                    saturation=saturation, n_intervals=n_intervals)
            row['error'] = ''
        except Exception as e:                     # keep the year running, report the hour
            row = dict(T_a_amb=T_L, p=p, error=f"{type(e).__name__}: {e}")
        row.update(utc=ts, phi_amb=phi)
        rows.append(row)
        if progress_every and k % progress_every == 0:
            print(f"  {k}/{len(states)} hours, {time.perf_counter() - t0:.0f} s")
    return pd.DataFrame(rows).set_index('utc')


def annual_summary(rows: pd.DataFrame, hours_per_row: float = 1.0) -> pd.Series:
    """Annual values per module from the rows of year(); hours_per_row = stride. Water = evaporation only, as volume
    with 1000 kg/m^3 (as the predecessor's operation.annual_summary); drift, blowdown and make-up water in
    water_balance.annual_summary. E_pump from P_pump (constant, pump_power); NaN for older rows without it."""
    h = hours_per_row
    ok = rows['error'] == ''
    r = rows[ok]
    return pd.Series(dict(
        hours=len(rows) * h,
        E_fan_kWh=r['P_fan'].sum() * h / 1e3,
        E_pump_kWh=r['P_pump'].sum(min_count=1) * h / 1e3,
        Q_MWh=r['Q_kW'].sum() * h / 1e3,
        water_evap_m3=r['m_dot_ev'].sum() * 3600.0 * h / 1e3,
        h_target_met=r['target_met'].sum() * h,
        h_limited=r['limited'].sum() * h,
        h_full_air=(r['regime'] == 'full_air').sum() * h,
        h_min_air=(r['regime'] == 'min_air').sum() * h,
        h_freeze=r['freeze'].sum() * h,
        h_fill_out_of_range=(~r['fill_in_range'].astype(bool)).sum() * h,
        h_error=(~ok).sum() * h,
        load_mean=r['load'].mean(),
        T_c_o_max=r['T_c_o'].max(),
        P_fan_max_W=r['P_fan'].max()))


if __name__ == '__main__':
    from cooling_tower import hand_design
    args = sys.argv[1:]
    method = 'table' if 'table' in args else 'direct'
    args = [a for a in args if a != 'table']
    stride = int(args[0]) if args else 1
    tower = hand_design.design_tower()
    print(f"tower: A_fr = {tower.A_fr:.4f} m^2, L_fi = {tower.L_fi} m, m_dot_L_design = {tower.m_dot_L_design:.4f} kg/s,"
          f" m_dot_L_min = {tower.m_dot_L_min:.4f} kg/s (per {tower.m_dot_W} kg/s water)")
    t0 = time.perf_counter()
    rows = year(tower, stride=stride, progress_every=0 if method == 'table' else max(1, 500 // stride),
                method=method)
    print(f"year done in {time.perf_counter() - t0:.0f} s (stride {stride}, method {method})")
    print(annual_summary(rows, hours_per_row=stride).round(3).to_string())
    from cooling_tower import water_balance as wb
    print(wb.annual_summary(rows, hours_per_row=stride).round(3).to_string())
    out = Path('output') / f"cooling_tower_year_stride{stride}{'_table' if method == 'table' else ''}.csv"
    out.parent.mkdir(exist_ok=True)
    rows.to_csv(out)
    print(f"written: {out}")
    from cooling_tower import costs
    print(costs.annual_cost(tower, rows, hours_per_row=stride).to_string())
    from cooling_tower import year_report
    year_report.report(out, tower=tower)          # monthly table, figure (<name>.png), Excel with sheet 'Kosten'
