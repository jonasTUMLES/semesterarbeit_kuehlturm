"""
costs.py -- annual cost of the tower after the annuity method of VDI 2067 Blatt 1 (decision 2026-12-08).

Costs of the tower that is passed (evaluate.Tower: A_fr, L_fi, m_dot_W, m_dot_L_design), in EUR per year.

1. Annuity method, VDI 2067 Blatt 1 (four cost groups, no revenues):

       A_N = A_N,K + A_N,V + A_N,B + A_N,S                                        [EUR/a]

   annuity factor        a   = (q - 1) / (1 - q^-T)                 (q = 1: a = 1/T)
   present-value factor  b   = [1 - (r/q)^T] / (q - r)              (r = q: b = T/q)

   capital-related    A_N,K = (A_0 + A_1 + ... + A_n - R_W) a                        per component
                      A_n   = A_0 r_K^(n T_N) / q^(n T_N)                            n-th replacement
                      R_W   = A_0 r_K^(n T_N) [(n + 1) T_N - T] / T_N / q^T          residual value
                      number of replacements n = ceil(T / T_N) - 1: not defined by the norm, OWN DEFINITION
                      (the last replacement must still have life left at the end, n T_N < T <= (n + 1) T_N)
   demand-related     A_N,V = A_V1 a b_V,  A_V1 = E_el c_el + V_makeup c_W + V_wastewater c_AW (first year)
   operation-related  A_N,B = A_B1 a b_B + A_IN a b_I,  A_IN = sum A_0 (f_Inst + f_W+Insp),
                      A_B1 = sum h_Bed * hourly rate (0: no operating hours in Table A3)
   other              A_N,S = A_S1 a b_S,  A_S1 = f_S sum A_0 (insurance, taxes)

   Components, VDI 2067 Blatt 1, Annex A, Table A3:
       tower  2.3.2.3 Rückkühlwerke        T_N = 20 a, f_Inst = 2 %, f_W+Insp = 1.5 %, 0 h/a  (whole tower incl.
                                           fan as one component, decision 1a of 2026-12-08)
       pump   2.2.2 Kaltwasser, Pumpen     T_N = 10 a, f_Inst = 2 %, f_W+Insp = 0 %,   0 h/a
   T = 20 a (decision 2026-12-08: service life of the cooling tower, as the predecessor).
   q and r after the worked example of VDI 2067 Blatt 1 (burner of a heating): q = 1.07, r_K = r_V = r_I = 1.03,
   r_B = r_S = 1.02 (example values, not a recommendation of the norm; the example uses T = 30 a: b = 17.028 for
   r = 1.03 and 15.241 for r = 1.02, the test of b).
   f_S = 1.5 % of the investment: Towler & Sinnott 2022, Sec. 8.2.2, p. 280 (insurance and property tax 1-2 %),
   decision 2026-12-08 (the norm gives no rate).

2. Investment A_0 of the tower (VDI 2067 gives no prices):

   'kintner_meyer' (default): Kintner-Meyer & Emery 1995 (ASHRAE J. 37(4) 46-55), cited after Rubio-Castro et al.
       2011, Eq. (39):   C = 31185 + 1606.15 A_fr L_fi + 1097.5 m_dot_L  [US$, film fill]
       Assumptions (own, Rubio gives neither): price basis 1995 (CEPCI 381.1), installation included.
   'plant' (plausibility check only): Towler & Sinnott 2022, Table 7.2, p. 255, "Cooling tower and pumps":
       C = 170000 + 1500 S^0.9, S = water flow [L/s], valid 100-10000 L/s, U.S. Gulf Coast Jan. 2010 (CEPCI 532.9),
       pumps included, installation included ("field assembly", decision g of 2026-12-04).
   To Germany today (Towler p. 265, location factor with the exchange-rate update; today's rate cancels):
       C_EUR = C_US$ * CEPCI / CEPCI_basis * 1.11 / 1.1312
       CEPCI = 882.6 (August 2026, final), f_loc = 1.11 (Germany, Towler Table 7.7), 1.1312 US$/EUR (2003, Bundesbank).
       For Kintner-Meyer the U.S. price is treated as Gulf Coast basis (own assumption).
   Pump: price still open (Jonas) -> input CostParams.A0_pump_eur, 0 until then.

Not included: water treatment chemicals, Legionella monitoring (42. BImSchV).

Run:  python -m cooling_tower.costs [output/cooling_tower_year_stride1.csv]
      (tower of hand_design.design_tower; prints the cost breakdown and writes the year report with the sheet 'Kosten')
"""

import math
import warnings
from dataclasses import dataclass, field

import pandas as pd

from cooling_tower import water_balance as water

# =============================================================================
# 1. Data
# =============================================================================

# --- VDI 2067 Blatt 1
T_YEARS = 20                # period under consideration [a]
Q = 1.07                    # interest factor (worked example VDI 2067 Bl. 1)
R_K = 1.03                  # price-change factor capital-related costs (replacements)
R_V = 1.03                  # demand-related costs (electricity, water, wastewater)
R_B = 1.02                  # operation-related costs (operating hours)
R_I = 1.03                  # maintenance (Instandhaltung) / operating
R_S = 1.02                  # other costs
F_OTHER = 0.015             # other costs (insurance, taxes) [-/a] of A_0, Towler Sec. 8.2.2, p. 280
HOURLY_RATE_EUR = 0.0       # operating staff [EUR/h]; no operating hours in Table A3 for these components

# Table A3: component -> (T_N [a], f_Inst [-/a], f_W+Insp [-/a], operating hours [h/a])
VDI_A3 = {
    'tower': (20, 0.02, 0.015, 0.0),     # 2.3.2.3 Rückkühlwerke
    'pump':  (10, 0.02, 0.0, 0.0),       # 2.2.2 Kaltwasser, Pumpen
}

# --- Investment
KM_FIX = 31185.0            # [US$] Kintner-Meyer & Emery 1995 after Rubio-Castro 2011, Eq. (39)
KM_FILL = 1606.15           # [US$/m^3] film fill volume A_fr L_fi
KM_AIR = 1097.5             # [US$ s/kg] dry air flow
CEPCI_KM = 381.1            # assumed price basis 1995 (annual mean; from a secondary source, to be checked)
TOWLER_PLANT = (170000.0, 1500.0, 0.9, 100.0, 10000.0)   # a, b, n, S_lower, S_upper [L/s], Table 7.2, p. 255
CEPCI_TOWLER = 532.9        # Towler basis, Jan. 2010 (p. 253)
CEPCI = 882.6               # August 2026, final (Chemical Engineering Plant Cost Index)
F_LOC_DE_2003 = 1.11        # Germany, Towler Table 7.7 (2003 data), p. 265
USD_PER_EUR_2003 = 1.1312   # annual mean 2003, Deutsche Bundesbank
USD_PER_EUR = 1.0 / 0.8866  # DAC rate 2025 (1 US$ = 0.8866 EUR), for direct US$ conversions only

# --- Prices (first year)
EL_EUR_PER_KWH = 0.2726     # = src/parameters.ELECTRICITY_EUR_PER_KWH (SWM M-Strom, net, from 15 Sep 2026)
RHO_W = 1000.0              # [kg/m^3] water flow -> L/s
CAPEX_METHODS = ('kintner_meyer', 'plant')


@dataclass(frozen=True)
class CostParams:
    """All inputs of the cost model (defaults = the decisions of 2026-12-08)."""
    capex_method: str = 'kintner_meyer'
    A0_pump_eur: float = 0.0              # investment of the pump [EUR], price open
    cepci: float = CEPCI
    T: int = T_YEARS
    q: float = Q
    r_K: float = R_K
    r_V: float = R_V
    r_B: float = R_B
    r_I: float = R_I
    r_S: float = R_S
    f_other: float = F_OTHER
    hourly_rate_eur: float = HOURLY_RATE_EUR
    components: dict = field(default_factory=lambda: dict(VDI_A3))
    el_eur_per_kwh: float = EL_EUR_PER_KWH
    water_eur_per_m3: float = water.WATER_EUR_PER_M3
    wastewater_eur_per_m3: float = water.WASTEWATER_EUR_PER_M3
    KF: float = water.KF_DEFAULT
    drift_fraction: float = water.DRIFT_FRACTION

    def __post_init__(self):
        if self.capex_method not in CAPEX_METHODS:
            raise ValueError(f"capex_method must be one of {CAPEX_METHODS}, not {self.capex_method!r}")


# =============================================================================
# 2. VDI 2067 factors
# =============================================================================

def annuity_factor(q: float, T: int) -> float:
    """a = (q - 1) / (1 - q^-T); limit 1/T for q = 1."""
    return 1.0 / T if q == 1.0 else (q - 1.0) / (1.0 - q**-T)


def pv_factor(r: float, q: float, T: int) -> float:
    """Price-dynamic present-value factor b = [1 - (r/q)^T] / (q - r); limit T/q for r = q."""
    return T / q if r == q else (1.0 - (r / q)**T) / (q - r)


def n_replacements(T: int, T_N: float) -> int:
    """Replacements within T: n = ceil(T / T_N) - 1 (own definition, the norm defines none)."""
    return max(0, math.ceil(T / T_N - 1e-9) - 1)


def capital_annuity(A0: float, T_N: float, p: CostParams) -> pd.Series:
    """A_N,K of one component: investment, present values of the replacements A_1 ... A_n, residual value R_W."""
    n = n_replacements(p.T, T_N)
    repl = sum(A0 * p.r_K**(k * T_N) / p.q**(k * T_N) for k in range(1, n + 1))
    R_W = A0 * p.r_K**(n * T_N) * ((n + 1) * T_N - p.T) / T_N / p.q**p.T
    a = annuity_factor(p.q, p.T)
    return pd.Series(dict(A0=A0, n=n, A_repl=repl, R_W=R_W, AN_K=(A0 + repl - R_W) * a))


# =============================================================================
# 3. Investment
# =============================================================================

def to_eur(C_usd: float, cepci_basis: float, cepci: float = CEPCI) -> float:
    """US$ (cost basis with index cepci_basis) -> EUR in Germany today (Towler p. 265; today's rate cancels)."""
    return C_usd * cepci / cepci_basis * F_LOC_DE_2003 / USD_PER_EUR_2003


def capex_tower(tower, p: CostParams = CostParams()) -> pd.Series:
    """Investment A_0 of the tower [EUR] with its items; Kintner-Meyer (default) or Towler 'plant'."""
    if p.capex_method == 'kintner_meyer':
        fill_usd = KM_FILL * tower.A_fr * tower.L_fi
        air_usd = KM_AIR * tower.m_dot_L_design
        usd = KM_FIX + fill_usd + air_usd
        return pd.Series(dict(method=p.capex_method, C_fix_usd=KM_FIX, C_fill_usd=fill_usd, C_air_usd=air_usd,
                              C_tower_usd=usd, A0_tower_eur=to_eur(usd, CEPCI_KM, p.cepci), in_range=True))
    a, b, n, lo, hi = TOWLER_PLANT
    S = tower.m_dot_W / RHO_W * 1e3
    in_range = lo <= S <= hi
    if not in_range:
        warnings.warn(f"Towler Table 7.2 'cooling tower and pumps': S = {S:.4g} L/s outside {lo:g}-{hi:g} L/s",
                      stacklevel=2)
    usd = a + b * S**n
    return pd.Series(dict(method=p.capex_method, S_L_s=S, C_tower_usd=usd,
                          A0_tower_eur=to_eur(usd, CEPCI_TOWLER, p.cepci), in_range=in_range))


# =============================================================================
# 4. Annual cost
# =============================================================================

def annual_cost(tower, rows: pd.DataFrame, hours_per_row: float = 1.0, p: CostParams = CostParams()) -> pd.Series:
    """Annuity of the costs [EUR/a] after VDI 2067 Blatt 1 with all items (first-year values, factors, the four
    groups and the total AN_eur). rows: year rows of evaluate.year (energies, water)."""
    from cooling_tower import evaluate as ev
    c = capex_tower(tower, p)
    A0 = {'tower': c['A0_tower_eur'], 'pump': p.A0_pump_eur}
    s = {**c.to_dict()}
    a = annuity_factor(p.q, p.T)
    s.update(T=p.T, q=p.q, a=a, b_V=pv_factor(p.r_V, p.q, p.T), b_B=pv_factor(p.r_B, p.q, p.T),
             b_I=pv_factor(p.r_I, p.q, p.T), b_S=pv_factor(p.r_S, p.q, p.T))

    # capital-related, per component
    AN_K, A_IN, h_bed = 0.0, 0.0, 0.0
    for comp, (T_N, f_inst, f_winsp, hours) in p.components.items():
        k = capital_annuity(A0.get(comp, 0.0), T_N, p)
        for key in ('A0', 'n', 'A_repl', 'R_W', 'AN_K'):
            s[f'{key}_{comp}'] = k[key]
        AN_K += k['AN_K']
        A_IN += k['A0'] * (f_inst + f_winsp)
        h_bed += hours
    s['A0_eur'] = sum(A0.values())

    # demand-related (first year)
    e = ev.annual_summary(rows, hours_per_row)
    w = water.annual_summary(rows, hours_per_row, KF=p.KF, drift_fraction=p.drift_fraction,
                             water_eur_per_m3=p.water_eur_per_m3, wastewater_eur_per_m3=p.wastewater_eur_per_m3)
    E_pump = 0.0 if math.isnan(e['E_pump_kWh']) else e['E_pump_kWh']
    s.update(E_fan_kWh=e['E_fan_kWh'], E_pump_kWh=E_pump, E_el_kWh=e['E_fan_kWh'] + E_pump,
             water_makeup_m3=w['water_makeup_m3'], wastewater_m3=w['wastewater_m3'])
    s['cost_el_1_eur'] = s['E_el_kWh'] * p.el_eur_per_kwh
    s['cost_water_1_eur'] = w['cost_water_eur']
    s['cost_wastewater_1_eur'] = w['cost_wastewater_eur']
    s['A_V1_eur'] = s['cost_el_1_eur'] + s['cost_water_1_eur'] + s['cost_wastewater_1_eur']

    # operation-related and other (first year)
    s['A_B1_eur'] = h_bed * p.hourly_rate_eur
    s['A_IN_eur'] = A_IN
    s['A_S1_eur'] = p.f_other * s['A0_eur']

    # annuities
    s['AN_K_eur'] = AN_K
    s['AN_V_eur'] = s['A_V1_eur'] * a * s['b_V']
    s['AN_B_eur'] = s['A_B1_eur'] * a * s['b_B'] + A_IN * a * s['b_I']
    s['AN_S_eur'] = s['A_S1_eur'] * a * s['b_S']
    s['AN_eur'] = s['AN_K_eur'] + s['AN_V_eur'] + s['AN_B_eur'] + s['AN_S_eur']
    return pd.Series(s)


LABELS = {   # German labels for printing
    'A0_eur': 'Investition A_0 [€]', 'a': 'Annuitätsfaktor a [1/a]',
    'AN_K_eur': 'kapitalgebunden A_N,K [€/a]', 'AN_V_eur': 'bedarfsgebunden A_N,V [€/a]',
    'AN_B_eur': 'betriebsgebunden A_N,B [€/a]', 'AN_S_eur': 'sonstige A_N,S [€/a]',
    'AN_eur': 'Annuität der Gesamtkosten A_N [€/a]',
}


if __name__ == '__main__':
    import sys
    from pathlib import Path
    from cooling_tower import hand_design, year_report
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else year_report.DEFAULT_FILE
    rows = year_report.load_rows(path)
    tower = hand_design.design_tower()
    s = annual_cost(tower, rows, year_report.hours_per_row(rows))
    print(f"VDI 2067 annuity ({s['method']}), T = {T_YEARS} a, q = {Q}, CEPCI {CEPCI}:")
    with pd.option_context('display.width', 200):
        print(s.to_string())
    print()
    for k, label in LABELS.items():
        print(f"  {label:38s} {s[k]:12.4f}" if k == 'a' else f"  {label:38s} {s[k]:12.2f}")
    year_report.report(path, tower=tower)
