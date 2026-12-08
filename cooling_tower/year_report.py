"""
year_report.py -- monthly table and figures of a year run of the tower (output of evaluate.year).

From the hourly rows (output/cooling_tower_year_stride<n>.csv) it makes:
  1. a table per calendar month and for the whole year (printed, and written as <name>_monthly.csv):
     hours, mean ambient temperature, mean load, mean / max fan power, fan energy, evaporation, drift, blowdown,
     make-up water, wastewater (water_balance.py), heat rejected, hours limited / min air / freeze, highest water
     outlet temperature, and the monthly shares of the annual fan energy and evaporation;
  2. one figure with four panels (<name>.png): monthly fan energy, monthly make-up water (evaporation + drift +
     blowdown), daily means of fan power and evaporation over the year, and the duration curve of the fan load;
  3. an Excel workbook (<name>.xlsx, needs openpyxl) with the sheets 'Monate' (the monthly table; the year row, the
     shares and the water costs as Excel formulas, water price and wastewater fee as input cells below the table),
     'Stunden' (all hourly rows, filterable) and 'Info' (what the values mean); with a tower (report(..., tower=...),
     as costs.py and evaluate.py call it) also 'Kosten': the cost model of costs.py as Excel formulas, inputs blue,
     energies and water volumes linked to the year row of 'Monate'.

The water columns are computed from m_dot_ev when the file is loaded (water_balance.add_columns, with its default KF
and drift), so older year files need no new run.

The climate year runs from 2025-10-09 to 2026-10-08; months are combined by calendar month (October = 9-31 Oct 2025
plus 1-8 Oct 2026), so the table shows one full year January-December. Rows of a run with stride n count n hours
each (taken from the time step of the index).

Run on an existing year file (no new calculation):
    python -m cooling_tower.year_report [output/cooling_tower_year_stride1.csv] [--show]
evaluate.py calls report() at the end of every year run.
"""

import math
import sys
from pathlib import Path

import matplotlib
import pandas as pd

from cooling_tower import water_balance as water

MONTHS = ['Jan', 'Feb', 'Mär', 'Apr', 'Mai', 'Jun', 'Jul', 'Aug', 'Sep', 'Okt', 'Nov', 'Dez']
DEFAULT_FILE = Path('output') / 'cooling_tower_year_stride1.csv'
COLOR_FAN = '#0065BD'        # TUM blue (src/plots/plot_style.py)
COLOR_WATER = '#64A0C8'      # TUM accent blue
COLOR_LOAD = '#E37222'       # TUM orange
COLOR_DRIFT = '#A2AD00'      # TUM green
COLOR_BLOWDOWN = '#003359'   # TUM dark blue


# =============================================================================
# 1. Data
# =============================================================================

def load_rows(path: Path | str) -> pd.DataFrame:
    """The hourly rows written by evaluate.py (index = UTC hour)."""
    rows = pd.read_csv(path, index_col='utc', parse_dates=['utc'])
    rows['error'] = rows['error'].fillna('') if 'error' in rows else ''
    if 'm_dot_mu' not in rows:
        rows = water.add_columns(rows)               # drift, blowdown, make-up, wastewater [kg/s]
    return rows


def hours_per_row(rows: pd.DataFrame) -> float:
    """Hours one row stands for (= stride), from the most common time step of the index."""
    if len(rows) < 2:
        return 1.0
    return float(pd.Series(rows.index).diff().dropna().mode().iloc[0] / pd.Timedelta(hours=1))


# =============================================================================
# 2. Monthly table
# =============================================================================

def monthly_table(rows: pd.DataFrame, h: float | None = None) -> pd.DataFrame:
    """One row per calendar month (Jan-Dec) and one for the whole year ('Jahr'). Sums (energy, water, heat, hours)
    are scaled with h hours per row; means are hour-weighted; failed hours are left out of sums and means."""
    h = hours_per_row(rows) if h is None else h
    if 'm_dot_mu' not in rows:
        rows = water.add_columns(rows)
    r = rows[rows['error'] == ''].copy()
    r['month'] = r.index.month

    def block(g: pd.DataFrame) -> dict:
        return {'hours': len(g) * h,
                'T_amb_mean_C': g['T_a_amb'].mean(),
                'load_mean': g['load'].mean(),
                'P_fan_mean_W': g['P_fan'].mean(),
                'P_fan_max_W': g['P_fan'].max(),
                'E_fan_kWh': g['P_fan'].sum() * h / 1e3,
                'E_pump_kWh': (g['P_pump'].sum(min_count=1) * h / 1e3) if 'P_pump' in g else math.nan,
                'water_evap_m3': g['m_dot_ev'].sum() * 3600.0 * h / 1e3,
                'water_drift_m3': g['m_dot_drift'].sum() * 3600.0 * h / 1e3,
                'water_blowdown_m3': g['m_dot_bd'].sum() * 3600.0 * h / 1e3,
                'water_makeup_m3': g['m_dot_mu'].sum() * 3600.0 * h / 1e3,
                'wastewater_m3': g['m_dot_ww'].sum() * 3600.0 * h / 1e3,
                'Q_MWh': g['Q_kW'].sum() * h / 1e3,
                'h_limited': g['limited'].sum() * h,
                'h_min_air': (g['regime'] == 'min_air').sum() * h,
                'h_freeze': g['freeze'].sum() * h,
                'T_c_o_max_C': g['T_c_o'].max()}

    table = pd.DataFrame({MONTHS[m - 1]: block(g) for m, g in r.groupby('month')}).T
    table = table.reindex([m for m in MONTHS if m in table.index])
    table.loc['Jahr'] = block(r)
    for col, share in (('E_fan_kWh', 'E_fan_share_pct'), ('water_evap_m3', 'water_share_pct')):
        table[share] = 100.0 * table[col] / table.loc['Jahr', col]
    return table


# =============================================================================
# 3. Figure
# =============================================================================

def plot_year(rows: pd.DataFrame, table: pd.DataFrame, title: str = ''):
    """Figure with four panels: (a) fan energy per month, (b) evaporation per month, (c) daily means of fan power
    and evaporation over the year, (d) duration curve of the fan load (air flow / design air flow)."""
    import matplotlib.pyplot as plt
    months = table.drop(index='Jahr')
    r = rows[rows['error'] == '']
    fig, axs = plt.subplots(2, 2, figsize=(12, 7.5))

    ax = axs[0, 0]
    ax.bar(months.index, months['E_fan_kWh'], color=COLOR_FAN)
    ax.set_ylabel('Lüfterenergie [kWh]')
    ax.set_title(f"(a) Lüfterenergie pro Monat, Jahr {table.loc['Jahr', 'E_fan_kWh']:.0f} kWh")
    ax2 = ax.twinx()
    ax2.plot(months.index, months['load_mean'], color=COLOR_LOAD, marker='o')
    ax2.set_ylabel('mittlere Auslastung Ṁ_L / Ṁ_L,Ausl. [–]', color=COLOR_LOAD)
    ax2.set_ylim(0, 1)

    ax = axs[0, 1]
    bottom = 0.0
    for col, label, color in (('water_evap_m3', 'Verdunstung', COLOR_WATER),
                              ('water_drift_m3', 'Tropfenauswurf', COLOR_DRIFT),
                              ('water_blowdown_m3', 'Abschlämmung', COLOR_BLOWDOWN)):
        ax.bar(months.index, months[col], bottom=bottom, color=color, label=label)
        bottom = bottom + months[col]
    ax.set_ylabel('Zusatzwasser [m³]')
    ax.set_title(f"(b) Zusatzwasser pro Monat, Jahr {table.loc['Jahr', 'water_makeup_m3']:.0f} m³ "
                 f"(KF = {water.KF_DEFAULT:.2f})")
    ax.set_ylim(0, 1.25 * bottom.max())           # room for the legend above the bars
    ax.legend(loc='upper center', ncol=3, fontsize=8)

    ax = axs[1, 0]
    daily = r[['P_fan', 'm_dot_ev']].resample('D').mean()
    ax.plot(daily.index, daily['P_fan'], color=COLOR_FAN, lw=1)
    ax.set_ylabel('Lüfterleistung, Tagesmittel [W]', color=COLOR_FAN)
    ax2 = ax.twinx()
    ax2.plot(daily.index, daily['m_dot_ev'] * 3600.0, color=COLOR_WATER, lw=1)
    ax2.set_ylabel('Verdunstung, Tagesmittel [kg/h]', color=COLOR_WATER)
    ax.set_title('(c) Tagesmittel über das Klimajahr')
    ax.tick_params(axis='x', labelrotation=30)     # only here: fig.autofmt_xdate would hide the month labels of (a), (b)

    ax = axs[1, 1]
    load = r['load'].sort_values(ascending=False).to_numpy()
    hours = (pd.RangeIndex(1, len(load) + 1) * hours_per_row(rows)).to_numpy()
    ax.plot(hours, load, color=COLOR_LOAD)
    ax.set_xlabel('Stunden im Jahr [h]')
    ax.set_ylabel('Auslastung Ṁ_L / Ṁ_L,Ausl. [–]')
    ax.set_ylim(0, 1.05)
    ax.set_title('(d) Dauerlinie der Lüfterauslastung')

    for a in axs.flat:
        a.grid(True, alpha=0.3)
    if title:
        fig.suptitle(title)
    fig.tight_layout()
    return fig


# =============================================================================
# 4. Excel workbook
# =============================================================================

# monthly table: column -> (German header with unit, number format, how the year row is formed)
#   'sum': SUM of the months; 'wmean': hour-weighted mean SUMPRODUCT(hours, x)/SUM(hours); 'max': MAX of the months
MONTH_COLUMNS = {
    'hours':         ('Stunden [h]', '0', 'sum'),
    'T_amb_mean_C':  ('Außenluft ϑ_L, Mittel [°C]', '0.0', 'wmean'),
    'load_mean':     ('Auslastung Ṁ_L/Ṁ_L,Ausl., Mittel [–]', '0.00', 'wmean'),
    'P_fan_mean_W':  ('Lüfterleistung, Mittel [W]', '0.0', 'wmean'),
    'P_fan_max_W':   ('Lüfterleistung, max. [W]', '0.0', 'max'),
    'E_fan_kWh':     ('Lüfterenergie [kWh]', '0.0', 'sum'),
    'E_pump_kWh':    ('Pumpenenergie [kWh]', '0.0', 'sum'),
    'water_evap_m3': ('Verdunstung [m³]', '0.0', 'sum'),
    'water_drift_m3': ('Tropfenauswurf [m³]', '0.00', 'sum'),
    'water_blowdown_m3': ('Abschlämmung [m³]', '0.0', 'sum'),
    'water_makeup_m3': ('Zusatzwasser [m³]', '0.0', 'sum'),
    'wastewater_m3': ('Abwasser [m³]', '0.0', 'sum'),
    'Q_MWh':         ('abgeführte Wärme [MWh]', '0.0', 'sum'),
    'h_limited':     ('Ziel verfehlt [h]', '0', 'sum'),
    'h_min_air':     ('Lüfter auf Minimum [h]', '0', 'sum'),
    'h_freeze':      ('Stunden mit Frost-Umgebung (ϑ_L < 0 °C) [h]', '0', 'sum'),
    'T_c_o_max_C':   ('Wasseraustritt ϑ_W,aus, max. [°C]', '0.00', 'max'),
}
COST_HEADER = 'Wasserkosten [€]'
SHARES = {'E_fan_share_pct': ('Anteil Lüfterenergie am Jahr', 'E_fan_kWh'),
          'water_share_pct': ('Anteil Verdunstung am Jahr', 'water_evap_m3')}

# hourly rows: column -> (German header with unit, number format); columns not listed are written as they are
HOUR_COLUMNS = {
    'regime': ('Betriebsart', None), 'T_a_amb': ('Außenluft ϑ_L [°C]', '0.0'), 'phi_amb': ('rel. Feuchte φ [–]', '0.000'),
    'Y_amb': ('Feuchte X_1 [kg/kg]', '0.00000'), 'p': ('Luftdruck p [Pa]', '0'),
    'T_c_i': ('Wassereintritt ϑ_W,ein [°C]', '0.00'), 'T_c_o': ('Wasseraustritt ϑ_W,aus [°C]', '0.000'),
    'T_a_o': ('Luftaustritt ϑ_L,aus [°C]', '0.00'), 'Y_a_o': ('Feuchte X_2 [kg/kg]', '0.00000'),
    'supersat': ('übersättigt', None), 'Q_kW': ('abgeführte Wärme [kW]', '0.00'),
    'm_dot_a': ('Luftstrom Ṁ_L (trocken) [kg/s]', '0.0000'), 'load': ('Auslastung Ṁ_L/Ṁ_L,Ausl. [–]', '0.000'),
    'V_dot_a': ('Volumenstrom am Lüfter [m³/s]', '0.000'), 'v_fill': ('Luftgeschw. in der Füllung [m/s]', '0.00'),
    'Delta_p_a': ('Druckverlust Δp [Pa]', '0.0'), 'P_fan': ('Lüfterleistung [W]', '0.0'),
    'P_pump': ('Pumpenleistung [W]', '0.0'), 'm_dot_ev': ('Verdunstung [kg/s]', '0.000000'),
    'Me': ('Merkelzahl Me [–]', '0.0000'), 'm_dot_c': ('Umlaufwasser Ṁ_W [kg/s]', '0.000'),
    'm_dot_drift': ('Tropfenauswurf [kg/s]', '0.000000'), 'm_dot_bd': ('Abschlämmung [kg/s]', '0.000000'),
    'm_dot_mu': ('Zusatzwasser [kg/s]', '0.000000'), 'm_dot_ww': ('Abwasser [kg/s]', '0.000000'),
    'bd_clipped': ('Abschlämmung auf 0 gesetzt', None), 'target_met': ('Ziel erreicht', None), 'limited': ('Ziel verfehlt', None),
    'freeze': ('Frost-Umgebung', None), 'fill_in_range': ('im Messbereich', None), 'error': ('Fehler', None),
}

INFO = [
    ('Inhalt', 'Jahresbetrieb des Kühlturms (Poppe, Kloppers-Folienfüllung) über das Münchner Klimajahr '
               '9.10.2025-8.10.2026, Werte pro Modul = 1 kg/s Kühlwasser, 37 -> 25 °C.'),
    ('Quelle', 'Stundenwerte aus cooling_tower/evaluate.py (control_point), Datei {source}; '
               'eine Zeile steht für {h:g} h.'),
    ('Monate', 'Kalendermonate; Oktober = 9.-31.10.2025 + 1.-8.10.2026. Zeile "Jahr" und Anteile sind '
               'Excel-Formeln (Summe, stundengewichteter Mittelwert bzw. Maximum der Monate).'),
    ('Betriebsart', 'controlled = Lüfter geregelt auf 25 °C; min_air = Lüfter auf Minimum (untere Messgrenze '
                    'der Füllkorrelation), Wasser kälter als 25 °C; full_air = Volllast, Ziel ggf. verfehlt.'),
    ('Ziel erreicht', 'Wasseraustritt <= 25 °C + 0,01 K (Toleranz wie im Vergleich von Lorin).'),
    ('Frost-Umgebung', 'Stunden mit Außenluft unter 0 °C (Entscheidung C). Das Wasser selbst bleibt durch die '
                       'Regelung auf 25 °C über 24,6 °C.'),
    ('Wasser', 'Zusatzwasser = Verdunstung (Poppe) + Tropfenauswurf + Abschlämmung (Perry Gl. 12-18). '
               'Tropfenauswurf = {drift:.2%} des Umlaufwassers (Perry Gl. 12-20). Abschlämmung = Verdunstung/(KF-1) '
               '- Tropfenauswurf (VDI N4 S. 1956), stündlich, nicht unter 0. KF = TDS_max/TDS_Zusatz = '
               '{tds_max:g} ppm / {tds_mu:g} ppm = {KF:.3f}; TDS_Zusatz = {ec:g} µS/cm (SWM Wasseranalyse) x '
               '{f:g} (Kölle 2017, Kap. 3.10.2). Abwasser = Abschlämmung. 1000 kg/m³.'),
    ('Kosten', 'Wasserkosten = Zusatzwasser x Wasserpreis + Abwasser x Abwassergebühr; Preise als Eingabezellen '
               'unter der Monatstabelle (blau), Wasserpreis wie Lorin (SWM, netto, ab 1.7.2026), Schmutzwassergebühr '
               'München 2,02 €/m³ (MSE, ohne MwSt.) nur auf die Abschlämmung: Annahme Zwischenzähler, Abzug der '
               'verdunsteten Menge nach § 7 EAS. Ohne Abzug gilt die Gebühr für das gesamte Zusatzwasser.'),
    ('Pumpe', 'P_Pumpe = Ṁ_W · [g · (H_3 + L_fi + L_sp) + Δp_Düse/ρ_W] / η_Pumpe, konstant in jeder Stunde. '
              'Statischer Hub nach Kloppers 2003 Gl. U.3, H_3 = d_F + 0,1 m (geometry.py), L_sp = 0,15 m; Düsendruck '
              '35 kPa (Thacker 1997, S. 13); η_Pumpe = 0,9 wie Lorin; Formel nach Nitsche 2020, S. 192. '
              'Rohrreibung vernachlässigt. Ältere Jahresdateien ohne Pumpenleistung: Spalte leer.'),
    ('Lüfter', 'P = V̇ Δp / 0,7; Lüfterfläche A_F = 0,5 A_fr (geometry.py, Monroe 1979).'),
    ('Investition', 'Turm: Kintner-Meyer & Emery 1995 nach Rubio-Castro 2011, Gl. 39: C = 31185 + 1606,15 A_fr L_fi '
                    '+ 1097,5 Ṁ_L [US$, Preisbasis 1995 angenommen, Montage enthalten angenommen]. Umrechnung: '
                    'C_€ = C_US$ · CEPCI/381,1 · 1,11/1,1312 (Standortfaktor Towler Tab. 7.7 mit Kursanpassung nach S. 265; '
                    'heutiger Wechselkurs kürzt sich heraus). Pumpe: Preis offen.'),
    ('Jahreskosten', 'Annuitätenmethode VDI 2067 Blatt 1: A_N = A_N,K + A_N,V + A_N,B + A_N,S; Nutzungsdauern und '
                     'Instandhaltungsfaktoren aus Anhang A, Tab. A3; q und r aus dem Rechenbeispiel der Norm. Blatt Kosten.'),
]


def write_excel(rows: pd.DataFrame, table: pd.DataFrame, path: Path, source: str = '', tower=None,
                cost_params=None) -> Path:
    """Workbook with the sheets 'Monate', 'Stunden' and 'Info', with a tower also 'Kosten' (module docstring)."""
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    font, bold = Font(name='Arial', size=10), Font(name='Arial', size=10, bold=True)
    head_fill, year_fill = PatternFill('solid', fgColor='DDEBF7'), PatternFill('solid', fgColor='F2F2F2')
    wrap = Alignment(wrap_text=True, vertical='top')
    wb = Workbook()

    # --- Monate
    ws = wb.active
    ws.title = 'Monate'
    months = table.drop(index='Jahr')
    cols = list(MONTH_COLUMNS) + list(SHARES) + ['cost_water_eur']
    ws.cell(1, 1, 'Monat')
    for j, c in enumerate(cols, start=2):
        ws.cell(1, j, MONTH_COLUMNS[c][0] if c in MONTH_COLUMNS else SHARES[c][0] if c in SHARES else COST_HEADER)
    first, last = 2, 1 + len(months)
    year_row = last + 1
    letter = {c: get_column_letter(j) for j, c in enumerate(cols, start=2)}
    for i, (name, rec) in enumerate(months.iterrows(), start=first):
        ws.cell(i, 1, name)
        for c in MONTH_COLUMNS:
            if not math.isnan(float(rec[c])):          # e.g. E_pump of older year files without P_pump
                ws[f'{letter[c]}{i}'] = float(rec[c])
    ws.cell(year_row, 1, 'Jahr')
    hrs = f'{letter["hours"]}{first}:{letter["hours"]}{last}'
    for c, (_, _, how) in MONTH_COLUMNS.items():
        rng = f'{letter[c]}{first}:{letter[c]}{last}'
        ws[f'{letter[c]}{year_row}'] = {'sum': f'=SUM({rng})', 'max': f'=MAX({rng})',
                                        'wmean': f'=SUMPRODUCT({hrs},{rng})/SUM({hrs})'}[how]
    for c, (_, base) in SHARES.items():
        for i in range(first, year_row + 1):
            ws[f'{letter[c]}{i}'] = f'={letter[base]}{i}/{letter[base]}${year_row}'
    # price inputs below the table, cost column as formula of them
    price_row, fee_row = year_row + 2, year_row + 3
    for r_, label, value in ((price_row, 'Wasserpreis [€/m³]', water.WATER_EUR_PER_M3),
                             (fee_row, 'Abwassergebühr [€/m³]', water.WASTEWATER_EUR_PER_M3)):
        ws.cell(r_, 1, label).font = bold
        cell = ws.cell(r_, 2, value)
        cell.font, cell.number_format = Font(name='Arial', size=10, color='0000FF'), '0.00'
    ws.cell(price_row, 3, 'Eingabe: SWM netto ab 1.7.2026, wie Lorin (src/parameters.py)').font = font
    ws.cell(fee_row, 3, 'Eingabe: Schmutzwassergebühr München (MSE), nur Abschlämmung (Zwischenzähler, § 7 EAS)').font = font
    cc = letter['cost_water_eur']
    for i in range(first, year_row + 1):
        ws[f'{cc}{i}'] = (f'={letter["water_makeup_m3"]}{i}*$B${price_row}'
                          f'+{letter["wastewater_m3"]}{i}*$B${fee_row}')
    for i in range(1, year_row + 1):
        for j in range(1, len(cols) + 2):
            cell = ws.cell(i, j)
            cell.font = bold if i in (1, year_row) or j == 1 else font
            if i == 1:
                cell.fill, cell.alignment = head_fill, Alignment(wrap_text=True, vertical='center')
            elif i == year_row:
                cell.fill = year_fill
            if i > 1 and j > 1:
                c = cols[j - 2]
                cell.number_format = (MONTH_COLUMNS[c][1] if c in MONTH_COLUMNS
                                      else '0.0%' if c in SHARES else '#,##0.00 €')
    ws.row_dimensions[1].height = 45
    ws.column_dimensions['A'].width = 8
    for c in cols:
        ws.column_dimensions[letter[c]].width = 14
    ws.freeze_panes = 'B2'

    # --- Kosten
    if tower is not None:
        refs = {c: f"Monate!${letter[c]}${year_row}" for c in ('E_fan_kWh', 'E_pump_kWh', 'water_makeup_m3',
                                                                'wastewater_m3')}
        refs.update(price=f"Monate!$B${price_row}", fee=f"Monate!$B${fee_row}")
        write_cost_sheet(wb, tower, rows, refs, cost_params)

    # --- Stunden
    wh = wb.create_sheet('Stunden')
    hcols = [c for c in HOUR_COLUMNS if c in rows.columns] + [c for c in rows.columns if c not in HOUR_COLUMNS]
    wh.cell(1, 1, 'Zeit (UTC)')
    for j, c in enumerate(hcols, start=2):
        wh.cell(1, j, HOUR_COLUMNS.get(c, (c, None))[0])
    for i, (ts, rec) in enumerate(rows[hcols].iterrows(), start=2):
        wh.cell(i, 1, ts.to_pydatetime()).number_format = 'yyyy-mm-dd hh:mm'
        for j, c in enumerate(hcols, start=2):
            v = rec[c]
            if isinstance(v, float) and math.isnan(v):
                continue
            cell = wh.cell(i, j, v.item() if hasattr(v, 'item') else v)
            fmt = HOUR_COLUMNS.get(c, (None, None))[1]
            if fmt:
                cell.number_format = fmt
    for j in range(1, len(hcols) + 2):
        h = wh.cell(1, j)
        h.font, h.fill, h.alignment = bold, head_fill, Alignment(wrap_text=True, vertical='center')
        wh.column_dimensions[get_column_letter(j)].width = 16 if j == 1 else 13
    wh.row_dimensions[1].height = 45
    wh.freeze_panes = 'B2'
    wh.auto_filter.ref = f'A1:{get_column_letter(len(hcols) + 1)}{len(rows) + 1}'

    # --- Info
    wi = wb.create_sheet('Info')
    for i, (k, v) in enumerate(INFO, start=1):
        wi.cell(i, 1, k).font = bold
        c = wi.cell(i, 2, v.format(source=source, h=hours_per_row(rows), drift=water.DRIFT_FRACTION,
                                   tds_max=water.TDS_MAX_PPM, tds_mu=water.tds_from_ec(water.EC_MAKEUP_US_CM),
                                   KF=water.KF_DEFAULT, ec=water.EC_MAKEUP_US_CM, f=water.EC_TO_TDS))
        c.font, c.alignment = font, wrap
    wi.column_dimensions['A'].width = 16
    wi.column_dimensions['B'].width = 110

    wb.save(path)
    return path


def write_cost_sheet(wb, tower, rows: pd.DataFrame, refs: dict, p=None):
    """Sheet 'Kosten': costs.annual_cost (VDI 2067 Blatt 1, annuity method) as Excel formulas. Inputs blue (factors,
    prices, Table A3 values, investment constants, sizes of the tower); energies and water volumes linked to the year
    row of 'Monate' (refs: cell addresses)."""
    from openpyxl.styles import Font, PatternFill
    from cooling_tower import costs
    p = costs.CostParams() if p is None else p
    font, bold = Font(name='Arial', size=10), Font(name='Arial', size=10, bold=True)
    blue = Font(name='Arial', size=10, color='0000FF')
    head_fill = PatternFill('solid', fgColor='DDEBF7')
    ws = wb.create_sheet('Kosten')
    for j, h in enumerate(('Größe', 'Wert', 'Einheit', 'Quelle / Hinweis'), start=1):
        c = ws.cell(1, j, h)
        c.font, c.fill = bold, head_fill
    at = {}                                          # key -> cell address of its value
    row = [1]

    def put(key, label, value, unit='', note='', fmt='#,##0.00', inp=False, section=False):
        row[0] += 1
        r = row[0]
        if section:
            row[0] += 0
            ws.cell(r, 1, label).font = bold
            return
        ws.cell(r, 1, label).font = font
        c = ws.cell(r, 2, value)
        c.font, c.number_format = (blue if inp else font), fmt
        ws.cell(r, 3, unit).font = font
        ws.cell(r, 4, note).font = font
        if key:
            at[key] = f'$B${r}'

    vdi = 'VDI 2067 Bl. 1'
    put(None, 'Annuitätenmethode (VDI 2067 Blatt 1)', None, section=True)
    put('T', 'Betrachtungszeitraum T', p.T, 'a', 'Nutzungsdauer Rückkühlwerk, wie Lorin', '0', True)
    put('q', 'Zinsfaktor q', p.q, '–', f'{vdi}, Rechenbeispiel', '0.000', True)
    for key, label, val in (('rK', 'Preisänderungsfaktor kapitalgebunden r_K', p.r_K),
                            ('rV', 'Preisänderungsfaktor bedarfsgebunden r_V', p.r_V),
                            ('rB', 'Preisänderungsfaktor betriebsgebunden r_B', p.r_B),
                            ('rI', 'Preisänderungsfaktor Instandhaltung r_I', p.r_I),
                            ('rS', 'Preisänderungsfaktor sonstige r_S', p.r_S)):
        put(key, label, val, '–', f'{vdi}, Rechenbeispiel', '0.000', True)
    put('fS', 'Sonstige Kosten (Versicherung, Steuern)', p.f_other, '1/a', 'Anteil von A_0, Towler Sec. 8.2.2, S. 280',
        '0.0%', True)
    put('rate', 'Stundensatz Bedienen', p.hourly_rate_eur, '€/h', 'Tab. A3: 0 h/a', '#,##0.00', True)
    put('cel', 'Strompreis (1. Jahr)', p.el_eur_per_kwh, '€/kWh', 'wie Lorin (src/parameters.py), netto', '0.0000',
        True)
    put('a', 'Annuitätsfaktor a', f"=IF({at['q']}=1,1/{at['T']},({at['q']}-1)/(1-{at['q']}^(-{at['T']})))", '1/a',
        vdi, '0.00000')
    for g in ('V', 'B', 'I', 'S'):
        r_ = at[f'r{g}']
        put(f'b{g}', f'Barwertfaktor b_{g}', f"=IF({r_}={at['q']},{at['T']}/{at['q']},(1-({r_}/{at['q']})^{at['T']})/"
            f"({at['q']}-{r_}))", 'a', vdi, '0.000')

    put(None, 'Umrechnung auf Deutschland heute (Towler S. 265)', None, section=True)
    km = p.capex_method == 'kintner_meyer'
    put('cepci', 'CEPCI heute', p.cepci, '–', 'Chemical Engineering Plant Cost Index, August 2026 (endgültig)', '0.0',
        True)
    put('cepci0', 'CEPCI Preisbasis', costs.CEPCI_KM if km else costs.CEPCI_TOWLER, '–',
        'Kintner-Meyer: 1995 angenommen' if km else 'Towler: US Gulf Coast, Jan. 2010', '0.0', True)
    put('floc', 'Standortfaktor Deutschland (2003)', costs.F_LOC_DE_2003, '–', 'Towler Tab. 7.7', '0.00', True)
    put('w03', 'Wechselkurs 2003', costs.USD_PER_EUR_2003, 'US$/€', 'Bundesbank; heutiger Kurs kürzt sich heraus',
        '0.0000', True)
    put('conv', 'Umrechnungsfaktor', f"={at['cepci']}/{at['cepci0']}*{at['floc']}/{at['w03']}", '€ / US$', '',
        '0.0000')

    if km:
        put(None, 'Investition Turm (Kintner-Meyer & Emery 1995, nach Rubio-Castro 2011, Gl. 39)', None, section=True)
        put('kfix', 'Fixkosten', costs.KM_FIX, 'US$', 'Montage enthalten angenommen', '#,##0.00', True)
        put('kfill', 'Kosten Füllkörpervolumen', costs.KM_FILL, 'US$/m³', 'Film-Fill', '#,##0.00', True)
        put('kair', 'Kosten Luftmassenstrom', costs.KM_AIR, 'US$·s/kg', '', '#,##0.00', True)
        put('Afr', 'Füllkörperfläche A_fr', tower.A_fr, 'm²', 'aus der Auslegung', '0.0000', True)
        put('Lfi', 'Füllkörperhöhe L_fi', tower.L_fi, 'm', 'aus der Auslegung', '0.00', True)
        put('mL', 'Luftmassenstrom Ṁ_L (trocken)', tower.m_dot_L_design, 'kg/s', 'aus der Auslegung', '0.0000', True)
        put('Cusd', 'Investition Turm', f"={at['kfix']}+{at['kfill']}*{at['Afr']}*{at['Lfi']}+{at['kair']}*{at['mL']}",
            'US$ (1995)', '', '#,##0')
    else:
        a_, b_, n_, lo, hi = costs.TOWLER_PLANT
        put(None, 'Investition Turm (Towler Tab. 7.2, S. 255, Cooling tower and pumps)', None, section=True)
        put('S', 'Wasserstrom', tower.m_dot_W / costs.RHO_W * 1e3, 'L/s', f'gültig {lo:g}-{hi:g} L/s', '#,##0.000',
            True)
        put('ta', '  a', a_, 'US$', '', '#,##0', True)
        put('tb', '  b', b_, 'US$/(L/s)^n', '', '#,##0', True)
        put('tn', '  n', n_, '–', '', '0.00', True)
        put('Cusd', 'Investition Turm', f"={at['ta']}+{at['tb']}*{at['S']}^{at['tn']}", 'US$ (2010)',
            'Pumpen und Montage enthalten', '#,##0')
    put('A0_tower', 'Investition Turm A_0', f"={at['Cusd']}*{at['conv']}", '€', '', '#,##0 €')
    put('A0_pump', 'Investition Pumpe A_0', p.A0_pump_eur, '€', 'Preis offen', '#,##0 €', True)

    labels = {'tower': ('Turm (Rückkühlwerk)', 'Tab. A3, 2.3.2.3 Rückkühlwerke'),
              'pump': ('Pumpe', 'Tab. A3, 2.2.2 Kaltwasser, Pumpen')}
    akn, ain, ah = [], [], []
    for comp, (T_N, f_inst, f_winsp, hours) in p.components.items():
        name, src = labels.get(comp, (comp, ''))
        A0 = at.get(f'A0_{comp}', '0')
        put(None, f'Kapitalgebundene Kosten: {name}', None, section=True)
        put(f'TN_{comp}', 'Nutzungsdauer T_N', T_N, 'a', src, '0', True)
        put(f'fi_{comp}', 'Instandsetzung f_Inst', f_inst, '1/a', src, '0.0%', True)
        put(f'fw_{comp}', 'Wartung und Inspektion f_W+Insp', f_winsp, '1/a', src, '0.0%', True)
        put(f'h_{comp}', 'Bedienen', hours, 'h/a', src, '0.0', True)
        TN = at[f'TN_{comp}']
        put(f'n_{comp}', 'Anzahl Ersatzbeschaffungen n', f"=MAX(0,ROUNDUP({at['T']}/{TN}-0.000000001,0)-1)", '–',
            'eigene Festlegung: n = ⌈T/T_N⌉ − 1', '0')
        n = at[f'n_{comp}']
        put(f'x_{comp}', '  (r_K/q)^T_N', f"=({at['rK']}/{at['q']})^{TN}", '–', 'Hilfsgröße', '0.00000')
        x = at[f'x_{comp}']
        put(f'rep_{comp}', 'Barwerte Ersatzbeschaffungen A_1 … A_n', f"=IF({n}=0,0,{A0}*IF({x}=1,{n},{x}*(1-{x}^{n})/"
            f"(1-{x})))", '€', 'A_n = A_0 r_K^(n T_N) / q^(n T_N)', '#,##0.00 €')
        put(f'rw_{comp}', 'Restwert R_W', f"={A0}*{at['rK']}^({n}*{TN})*(({n}+1)*{TN}-{at['T']})/{TN}/"
            f"{at['q']}^{at['T']}", '€', vdi, '#,##0.00 €')
        put(f'ank_{comp}', 'Annuität A_N,K', f"=({A0}+{at[f'rep_{comp}']}-{at[f'rw_{comp}']})*{at['a']}", '€/a', vdi,
            '#,##0.00 €')
        akn.append(at[f'ank_{comp}'])
        ain.append(f"{A0}*({at[f'fi_{comp}']}+{at[f'fw_{comp}']})")
        ah.append(at[f'h_{comp}'])

    put(None, 'Erstes Jahr', None, section=True)
    put('eel', 'Strom Lüfter + Pumpe', f"={refs['E_fan_kWh']}+{refs['E_pump_kWh']}", 'kWh/a', 'Blatt Monate, Jahr',
        '#,##0.0')
    put('kel', 'Stromkosten', f"={at['eel']}*{at['cel']}", '€/a', '', '#,##0.00 €')
    put('kw', 'Zusatzwasser', f"={refs['water_makeup_m3']}*{refs['price']}", '€/a', 'Blatt Monate, Preis dort',
        '#,##0.00 €')
    put('kaw', 'Abwasser', f"={refs['wastewater_m3']}*{refs['fee']}", '€/a', 'Blatt Monate, Gebühr dort', '#,##0.00 €')
    put('AV1', 'Bedarfsgebundene Kosten A_V1', f"={at['kel']}+{at['kw']}+{at['kaw']}", '€/a', '', '#,##0.00 €')
    put('AIN', 'Instandhaltung A_IN = Σ A_0 (f_Inst + f_W+Insp)', '=' + '+'.join(ain), '€/a', '', '#,##0.00 €')
    put('AB1', 'Bedienen A_B1', f"=({'+'.join(ah)})*{at['rate']}", '€/a', '', '#,##0.00 €')
    put('AS1', 'Sonstige A_S1', f"={at['fS']}*({at['A0_tower']}+{at['A0_pump']})", '€/a', '', '#,##0.00 €')

    put(None, 'Annuitäten (VDI 2067 Blatt 1)', None, section=True)
    put('ANK', 'kapitalgebunden A_N,K', '=' + '+'.join(akn), '€/a', '', '#,##0.00 €')
    put('ANV', 'bedarfsgebunden A_N,V', f"={at['AV1']}*{at['a']}*{at['bV']}", '€/a', '', '#,##0.00 €')
    put('ANB', 'betriebsgebunden A_N,B', f"={at['AB1']}*{at['a']}*{at['bB']}+{at['AIN']}*{at['a']}*{at['bI']}", '€/a',
        '', '#,##0.00 €')
    put('ANS', 'sonstige A_N,S', f"={at['AS1']}*{at['a']}*{at['bS']}", '€/a', '', '#,##0.00 €')
    put('AN', 'Annuität der Gesamtkosten A_N', f"={at['ANK']}+{at['ANV']}+{at['ANB']}+{at['ANS']}", '€/a', vdi,
        '#,##0.00 €')
    ws.cell(row[0], 1).font = bold
    ws.cell(row[0], 2).font = bold
    ws.cell(row[0] + 2, 1, 'Blaue Zellen sind Eingaben; alle anderen Werte sind Formeln.').font = font
    ws.column_dimensions['A'].width = 46
    ws.column_dimensions['B'].width = 16
    ws.column_dimensions['C'].width = 14
    ws.column_dimensions['D'].width = 60
    ws.freeze_panes = 'A2'


# =============================================================================
# 5. Report
# =============================================================================

def report(path: Path | str, show: bool = False, tower=None, cost_params=None) -> pd.DataFrame:
    """Monthly table (printed and written as <name>_monthly.csv) and figure (<name>.png) of the year file path; with
    a tower (evaluate.Tower) the Excel workbook also gets the sheet 'Kosten' (costs.py)."""
    path = Path(path)
    if not show:
        matplotlib.use('Agg')                       # write the PNG without opening a window
    rows = load_rows(path)
    table = monthly_table(rows)
    with pd.option_context('display.width', 200, 'display.max_columns', 30):
        print(table.round(2).to_string())
    table_path = path.with_name(path.stem + '_monthly.csv')
    table.round(4).to_csv(table_path, index_label='month')
    fig = plot_year(rows, table, title=f"Kühlturm, Jahresbetrieb pro Modul (1 kg/s Wasser), {path.name}")
    fig_path = path.with_suffix('.png')
    fig.savefig(fig_path, dpi=200, bbox_inches='tight')
    print(f"written: {table_path}, {fig_path}")
    try:
        xlsx = write_excel(rows, table, path.with_suffix('.xlsx'), source=path.name, tower=tower,
                           cost_params=cost_params)
        print(f"written: {xlsx}")
    except ImportError:
        print("Excel file skipped: openpyxl missing (pip install openpyxl)")
    if show:
        import matplotlib.pyplot as plt
        plt.show()
    return table


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a != '--show']
    report(args[0] if args else DEFAULT_FILE, show='--show' in sys.argv)
