"""
hand_design.py -- design point Munich (VDI N4 6.1) and the first hand design of the tower, with CoolProp.

Reproduces the sections "Design point Munich" and "First hand design" of docs/cooling-tower.md (computed there with
Kröger's properties) with the property model of the design (CoolProp):

1. Design point: wet bulb of every hour of the climate year (weather.add_wet_bulb, CoolProp), daily maximum, sorted
   descending; the day after the N_DAYS_EXCEEDED highest days is the design day (VDI N4, Sec. 6.1: wet bulb "die an
   zehn Tagen pro Jahr nicht überschritten wird"). Design state = the measured hour of that day with the highest wet
   bulb (dry bulb, relative humidity and station pressure as measured).
2. Hand design for the task of the predecessor (M_DOT_W per module, T_W_I -> T_W_O): the air velocity in the fill is
   fixed (V_FILL, VDI N4 Sec. 3.1.5: 2.5-3.5 m/s), so m_W/m_L is the only free variable. For each m_W/m_L:
   poppe.design -> Me_req; mean air state in the fill (as in pressure_drop.tower_pressure_drop) -> A_fr from V_FILL
   -> G_W, G_L -> required fill height from the fill correlation (fill.film_fill_poppe).
   Then m_W/m_L is solved for the fill heights in FILL_HEIGHTS (whole 0.3 m layers) and the pressure drop and fan
   power are computed there.

The air path (fan, plenum, air inlet height) comes from geometry.TowerGeometry(A_fr, L_fi).
design_tower(L_fi) returns the solved tower as evaluate.Tower (input of the year evaluation, evaluate.py).

Run:  python -m cooling_tower.hand_design
"""

import warnings

import pandas as pd
from scipy.optimize import brentq

from src.inputs import weather
from cooling_tower import evaluate as ev
from cooling_tower import fill
from cooling_tower import geometry as geo
from cooling_tower import moist_air as ma
from cooling_tower import poppe as pp
from cooling_tower import pressure_drop as pdp

T_W_I, T_W_O = 37.0, 25.0          # water inlet / outlet [°C] (src/parameters.py: T_COOLANT_IN, T_COOLANT_TARGET_OUT)
M_DOT_W = 1.0                      # water flow per module [kg/s] (COMPARE_M_COOLANT)
V_FILL = 3.0                       # mean air velocity in the fill [m/s] (VDI N4 3.1.5, middle of 2.5-3.5 m/s)
N_DAYS_EXCEEDED = 10               # VDI N4 6.1
LG_SWEEP = (0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0, 1.1, 1.2, 1.4)
FILL_HEIGHTS = (0.9, 1.2)          # whole layers of 0.3 m to solve for [m]
LG_BRACKET = (0.5, 1.5)            # m_W/m_L bracket for the solve (pinch from about 1.75)


# =============================================================================
# 1. Design point
# =============================================================================

def design_point(year: pd.DataFrame | None = None, n_days: int = N_DAYS_EXCEEDED) -> dict:
    """Design state after VDI N4 6.1 from the climate year (index = UTC hours, columns T_air_C, phi_percent, p_Pa)."""
    year = weather.add_wet_bulb(weather.load_year() if year is None else year)
    daily_max = year['T_wb_C'].resample('D').max().sort_values(ascending=False)
    day = daily_max.index[n_days]                                   # exceeded on n_days days
    hours = year[year.index.normalize() == day]
    t = hours['T_wb_C'].idxmax()
    row = year.loc[t]
    T_L, phi, p = float(row['T_air_C']), float(row['phi_percent']) / 100.0, float(row['p_Pa'])
    return {'time': t, 'T_L': T_L, 'phi': phi, 'p': p, 'Y': ma.Y_inlet(T_L, phi, p), 'T_wb': float(row['T_wb_C']),
            'top_days': daily_max.iloc[:n_days + 1]}


# =============================================================================
# 2. Hand design
# =============================================================================

def operating_point(LG: float, dp: dict, corr: fill.FillCorrelation, L_fi: float | None = None) -> dict:
    """One m_W/m_L at the design state dp. Without L_fi: required fill height only; with L_fi: also pressure drop and
    fan power for that built fill height."""
    m_dot_L = M_DOT_W / LG
    r = pp.design(T_W_I, T_W_O, M_DOT_W, m_dot_L, dp['T_L'], dp['Y'], dp['p'], saturation='coolprop')
    Y_sat_fn = pp.saturation_function('coolprop')
    s_i = pdp.air_state(m_dot_L, dp['T_L'], dp['Y'], dp['p'], Y_sat_fn)
    s_o = pdp.air_state(m_dot_L, r.T_L_o, r.Y_o, dp['p'], Y_sat_fn)
    m_m = (s_i.m_av + s_o.m_av) / 2                      # mean state in the fill, as in pressure_drop.tower_pressure_drop
    rho_m = 2.0 / (1.0 / s_i.rho + 1.0 / s_o.rho)
    A_fr = m_m / (rho_m * V_FILL)
    G_W, G_L = M_DOT_W / A_fr, m_dot_L / A_fr
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        L_req = corr.fill_height(r.Me, G_W, G_L)
    out = {'LG': LG, 'm_dot_L': m_dot_L, 'Me_req': r.Me, 'G_W': G_W, 'G_L': G_L, 'A_fr': A_fr, 'L_fi_req': L_req,
           'in_range': not w, 'T_L_o': r.T_L_o, 'Y_o': r.Y_o, 'supersat': r.supersaturated,
           'm_ev_kg_h': r.m_dot_ev * 3600.0}
    if L_fi is not None:
        with warnings.catch_warnings(record=True) as w:   # range of the BUILT height (the solved L_fi_req is only
            warnings.simplefilter('always')               # equal to it within the solver tolerance)
            corr.check_range(G_W, G_L, L_fi)
        out['in_range'] = not w
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')                # range already reported by in_range
            res = pdp.tower_pressure_drop(geo.TowerGeometry(A_fr, L_fi).flow_path(), M_DOT_W, m_dot_L, L_fi,
                                          dp['T_L'], dp['Y'], r.T_L_o, r.Y_o, dp['p'], saturation='coolprop')
        out.update({'L_fi': L_fi, 'dp': res.dp, 'P_F': pdp.fan_power(res), 'V_F': res.V_F, 'v_fill': res.v_fill,
                    'dp_parts': res.dp_parts})
    return out


def sweep(dp: dict, corr: fill.FillCorrelation, LGs=LG_SWEEP) -> pd.DataFrame:
    """Required fill height over m_W/m_L (rows that fail, e.g. at the pinch, are left out with a note)."""
    rows = []
    for LG in LGs:
        try:
            rows.append(operating_point(LG, dp, corr))
        except pp.PoppeError as e:
            print(f"  m_W/m_L = {LG}: {e}")
    return pd.DataFrame(rows)


def solve_for_height(L_fi: float, dp: dict, corr: fill.FillCorrelation) -> dict:
    """m_W/m_L at which the fill height L_fi provides exactly the required Merkel number."""
    LG = brentq(lambda x: operating_point(x, dp, corr)['L_fi_req'] - L_fi, *LG_BRACKET, xtol=1e-6)
    return operating_point(LG, dp, corr, L_fi)


def design_tower(L_fi: float = 1.2, dp: dict | None = None, corr: fill.FillCorrelation | None = None) -> ev.Tower:
    """The tower of the hand design for the built fill height L_fi (whole layers): solve_for_height at the design
    point, then the Tower for evaluate.py (air path from geometry.TowerGeometry)."""
    dp = design_point() if dp is None else dp
    corr = fill.film_fill_poppe() if corr is None else corr
    o = solve_for_height(L_fi, dp, corr)
    return ev.Tower(A_fr=o['A_fr'], L_fi=L_fi, m_dot_W=M_DOT_W, m_dot_L_design=o['m_dot_L'], fill=corr,
                    path=geo.TowerGeometry(o['A_fr'], L_fi).flow_path())


if __name__ == '__main__':
    pd.set_option('display.width', 200)
    dp = design_point()
    print("Design point (VDI N4 6.1, exceeded on %d days):" % N_DAYS_EXCEEDED)
    print(dp['top_days'].round(2).to_string())
    print(f"  hour {dp['time']} UTC: T_L = {dp['T_L']:.1f} °C, phi = {100 * dp['phi']:.1f} %, p = {dp['p']:.0f} Pa, "
          f"Y = {dp['Y']:.5f} kg/kg, T_wb = {dp['T_wb']:.2f} °C\n")

    corr = fill.film_fill_poppe()
    print(f"Sweep at v_fill = {V_FILL} m/s, per {M_DOT_W} kg/s water, {T_W_I} -> {T_W_O} °C:")
    print(sweep(dp, corr).round(4).to_string(index=False))

    for L_fi in FILL_HEIGHTS:
        o = solve_for_height(L_fi, dp, corr)
        print(f"\nL_fi = {L_fi} m: m_W/m_L = {o['LG']:.4f}, m_L = {o['m_dot_L']:.4f} kg/s, Me_req = {o['Me_req']:.4f}, "
              f"G_W = {o['G_W']:.3f}, G_L = {o['G_L']:.3f}, A_fr = {o['A_fr']:.4f} m^2, in range: {o['in_range']}")
        print(f"  air out {o['T_L_o']:.2f} °C, Y_o = {o['Y_o']:.5f}, supersaturated: {o['supersat']}, "
              f"evaporation {o['m_ev_kg_h']:.1f} kg/h")
        print(f"  dp = {o['dp']:.1f} Pa, V_F = {o['V_F']:.3f} m^3/s, v_fill = {o['v_fill']:.3f} m/s, "
              f"P_F = {o['P_F']:.1f} W")
        print("  " + ", ".join(f"{k} {v:.1f}" for k, v in o['dp_parts'].items()))
        print("  geometry: " + geo.TowerGeometry(o['A_fr'], L_fi).summary())
