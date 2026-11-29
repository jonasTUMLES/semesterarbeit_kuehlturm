"""
water_balance.py -- the water balance of the open tower: evaporation, drift, blowdown, make-up water, wastewater.

Balance of the basin in steady state (Perry's, 8th ed., Eq. 12-18, p. 12-17; Hensley, Cooling Tower Fundamentals,
Eq. 2):

    make-up  M_mu = M_ev + M_d + M_b

  M_ev  evaporation [kg/s], from the Poppe calculation (column m_dot_ev of evaluate.control_point)
  M_d   drift (droplets carried out with the air) = d * M_W, d = 0.0002 of the circulating water
        (Perry's Eq. 12-20: drift < 0.02 % of the circulating water with modern drift eliminators)
  M_b   blowdown, keeps the salt concentration of the basin at TDS_max:
            M_b = M_ev / (KF - 1) - M_d
        (VDI-Wärmeatlas N4, p. 1956, after Gl. 50; Perry's Eq. 12-22; Hensley Eq. 5)
        Drift carries salt out like the blowdown, so it counts towards the required bleed.
  KF    cycles of concentration (Eindickungsfaktor) = TDS_max / TDS_make-up (VDI N4 Gl. 50)

Inputs:
  TDS_max      850 ppm  (VDI N4 p. 1956: 800-900 ppm as the upper limit of the circulating water)
  TDS_make-up  = 0.7 mg/L per µS/cm * 554 µS/cm (SWM Wasseranalyse, Munich drinking water)
               Factor 0.7: Kölle, Wasseranalysen - richtig beurteilt, 4th ed. 2017, Sec. 3.10.2: the residue on
               evaporation (Abdampfrückstand) is fairly proportional to the electrical conductivity, 1000 µS/cm
               correlate with 700 mg/l (after Sontheimer et al. 1980); apart from special cases.
  => KF = TDS_max / TDS_make-up (KF_DEFAULT)

Quasi-steady per hour: the blowdown of an hour follows the evaporation of the same hour. In reality the basin
concentration lags behind, but the annual sums are the same. If an hour evaporates so little that the drift alone
removes enough salt (M_ev / (KF - 1) < M_d), the blowdown is set to 0 (column bd_clipped) -- the concentration then
stays below TDS_max.

Wastewater = blowdown (it goes to the sewer); evaporation and drift leave with the air. Costs: make-up at the water
price of the predecessor (src/parameters.WATER_EUR_PER_M3, Munich, net); wastewater fee (Schmutzwassergebühr) of
Munich, 2.02 EUR/m^3, no VAT (Münchner Stadtentwässerung, Entwässerungsabgabensatzung EAS), on the blowdown only.
By default Munich charges the fee on the whole fresh water drawn (Frischwassermaßstab); water not discharged to the
sewer (here evaporation and drift) is deducted on application if it is measured with a calibrated intermediate meter
(Zwischenzähler, § 7 EAS). Assumed here: such a meter is installed and the deduction granted (variant b, user's
decision 2026-11-27). Without it the fee would apply to the whole make-up water. Volumes with
1000 kg/m^3 as in evaluate.annual_summary.

Open for the comparison: the hybrid cooler's pad is charged for its evaporated water only (src/parameters.py) --
whether pads also need a bleed-off is to be checked in the literature (ASHRAE Handbook, Ch. 41).
"""

import math

import pandas as pd

TDS_MAX_PPM = 850.0             # [ppm = mg/L] upper limit of the circulating water (VDI N4 p. 1956: 800-900 ppm)
EC_MAKEUP_US_CM = 554.0         # [µS/cm] electrical conductivity of the Munich drinking water (SWM Wasseranalyse)
EC_TO_TDS = 0.7                 # [mg/L per µS/cm] residue on evaporation / conductivity (Kölle 2017, Sec. 3.10.2)
DRIFT_FRACTION = 2.0e-4         # [-] drift / circulating water (Perry's Eq. 12-20)
WATER_EUR_PER_M3 = 1.84         # [EUR/m^3] = src/parameters.WATER_EUR_PER_M3 (Munich drinking water, net, 2026-07)
WASTEWATER_EUR_PER_M3 = 2.02    # [EUR/m^3] Munich Schmutzwassergebühr, no VAT, on the blowdown (deduction § 7 EAS)
M_DOT_W_DEFAULT = 1.0           # [kg/s] circulating water per module, for year files without column m_dot_c
RHO_W = 1000.0                  # [kg/m^3] volumes as in evaluate.annual_summary


def tds_from_ec(ec_us_cm: float, factor: float = EC_TO_TDS) -> float:
    """TDS [ppm = mg/L] from the electrical conductivity [µS/cm]: TDS = factor * EC (empirical, water-specific)."""
    return factor * ec_us_cm


def cycles_of_concentration(tds_max: float = TDS_MAX_PPM, tds_makeup: float | None = None) -> float:
    """KF = TDS_max / TDS_make-up (VDI N4 Gl. 50). Default make-up TDS: tds_from_ec(EC_MAKEUP_US_CM)."""
    tds_makeup = tds_from_ec(EC_MAKEUP_US_CM) if tds_makeup is None else tds_makeup
    KF = tds_max / tds_makeup
    if not KF > 1.0:
        raise ValueError(f"cycles of concentration KF = {KF:.3f} <= 1: make-up water already at or above TDS_max")
    return KF


KF_DEFAULT = cycles_of_concentration()      # TDS_MAX_PPM / (EC_TO_TDS * EC_MAKEUP_US_CM)


def drift(m_dot_W, drift_fraction: float = DRIFT_FRACTION):
    """Drift [kg/s] = d * M_W (Perry's Eq. 12-20)."""
    return drift_fraction * m_dot_W


def blowdown(m_dot_ev, m_dot_d, KF: float = KF_DEFAULT):
    """Blowdown [kg/s] = M_ev / (KF - 1) - M_d, not below 0 (VDI N4 p. 1956; Perry's Eq. 12-22). Works on floats
    and pandas Series."""
    if not KF > 1.0:
        raise ValueError(f"cycles of concentration KF = {KF} <= 1")
    b = m_dot_ev / (KF - 1.0) - m_dot_d
    return b.clip(lower=0.0) if isinstance(b, pd.Series) else max(b, 0.0)


def add_columns(rows: pd.DataFrame, KF: float = KF_DEFAULT, drift_fraction: float = DRIFT_FRACTION,
                m_dot_W: float | None = None) -> pd.DataFrame:
    """Copy of the year rows (evaluate.year) with the water columns [kg/s]:
         m_dot_drift, m_dot_bd (blowdown), m_dot_mu (make-up = ev + drift + bd), m_dot_ww (wastewater = bd),
         bd_clipped (blowdown set to 0 in this hour).
    Circulating water: m_dot_W if given, else column m_dot_c if the file has it, else M_DOT_W_DEFAULT. Rows without
    evaporation (failed hours) get NaN."""
    r = rows.copy()
    if m_dot_W is None:
        m_dot_W = r['m_dot_c'] if 'm_dot_c' in r else M_DOT_W_DEFAULT
    ev = r['m_dot_ev'].astype(float)
    d = drift(m_dot_W, drift_fraction) + 0.0 * ev            # + 0 * ev: NaN where ev is NaN
    r['m_dot_drift'] = d
    r['m_dot_bd'] = blowdown(ev, d, KF)
    r['m_dot_mu'] = ev + r['m_dot_drift'] + r['m_dot_bd']
    r['m_dot_ww'] = r['m_dot_bd']
    r['bd_clipped'] = ev / (KF - 1.0) - d < 0.0
    return r


def annual_summary(rows: pd.DataFrame, hours_per_row: float = 1.0, KF: float = KF_DEFAULT,
                   drift_fraction: float = DRIFT_FRACTION, water_eur_per_m3: float = WATER_EUR_PER_M3,
                   wastewater_eur_per_m3: float = WASTEWATER_EUR_PER_M3) -> pd.Series:
    """Annual water balance [m^3] and water costs [EUR] per module. The water columns are always recomputed with KF
    and drift_fraction (water columns already in rows are replaced), so the reported KF and drift are the ones the
    volumes are computed with -- also for a sensitivity study on rows from year_report.load_rows. Failed hours
    (error != '') are left out, as in evaluate.annual_summary."""
    rows = add_columns(rows, KF=KF, drift_fraction=drift_fraction)
    ok = rows['error'].fillna('') == '' if 'error' in rows else pd.Series(True, index=rows.index)
    r = rows[ok]
    to_m3 = 3600.0 * hours_per_row / RHO_W
    s = pd.Series(dict(
        KF=KF,
        drift_pct=100.0 * drift_fraction,
        water_evap_m3=r['m_dot_ev'].sum() * to_m3,
        water_drift_m3=r['m_dot_drift'].sum() * to_m3,
        water_blowdown_m3=r['m_dot_bd'].sum() * to_m3,
        water_makeup_m3=r['m_dot_mu'].sum() * to_m3,
        wastewater_m3=r['m_dot_ww'].sum() * to_m3,
        h_bd_clipped=float(r['bd_clipped'].sum() * hours_per_row)))
    s['makeup_per_evap'] = s['water_makeup_m3'] / s['water_evap_m3'] if s['water_evap_m3'] > 0 else math.nan
    s['cost_water_eur'] = s['water_makeup_m3'] * water_eur_per_m3
    s['cost_wastewater_eur'] = s['wastewater_m3'] * wastewater_eur_per_m3
    return s


if __name__ == '__main__':
    import sys
    from pathlib import Path
    from cooling_tower import year_report
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else year_report.DEFAULT_FILE
    rows = year_report.load_rows(path)
    print(f"KF = {TDS_MAX_PPM:g} / {tds_from_ec(EC_MAKEUP_US_CM):g} = {KF_DEFAULT:.3f}, drift {DRIFT_FRACTION:.2%}")
    print(annual_summary(rows, year_report.hours_per_row(rows)).round(3).to_string())
