# Cooling tower (`cooling_tower/`)

Semester thesis extension: an open wet cooling tower for the same cooling task as the dry cooler (water 37 °C -> 25 °C),
compared with the dry and the hybrid cooler over the Munich climate year. Status: `moist_air.py`, `poppe.py` (design
mode, unsaturated and supersaturated air), `fill_evaluation.py`, `fill.py` and `pressure_drop.py` implemented and tested
(`tests/test_cooling_tower.py`); design point Munich and a first hand design done and confirmed with CoolProp
(`hand_design.py`); `evaluate.py`: air flow for the water target and rating at a given air flow (building blocks 2
and 3); one operating point with pressure drop and fan power, the year loop and the water balance
(`water_balance.py`), the pump power and the geometry (`geometry.py`) done; the automated design still open.

## Decisions

- **Open circuit**: the process water runs over the fill itself (no intermediate heat exchanger, no pinch).
- **Counterflow, forced draft**, film fill.
- **Poppe method** for design and operation. Merkel is not sufficient because it neglects the reduction of the water
  flow by evaporation in the energy balance and gives only the outlet enthalpy of the air; the evaporated water follows
  only from the extra assumption of saturated outlet air and is not accurate (Kloppers & Kröger 2005, J. Eng. Gas
  Turbines Power 127, pp. 1, 5; IJHMT 48, pp. 765 f.; VDI-Wärmeatlas N4, p. 1947). Merkel is not implemented; Poppe's limiting
  case (Le_f = 1, no evaporation loss) is used only to validate the implementation (Perry's Example 12-10).
- **Consistency rule**: fill data evaluated with Poppe (Kloppers dissertation, App. T). No mixing of a Merkel fill
  correlation with the Poppe design and no Merkel-Merkel sizing of the fill: one method (Poppe) for fill data, design
  and water consumption (decision 2026-11-20, see "Data situation").
- **Fill**: Kloppers' cross-corrugated film fill only (chosen for its high Merkel number per metre of fill;
  the only film fill with a complete public raw data set, see "Data situation").
- **Air velocity in the fill**: 3 m/s, middle of the range 2.5-3.5 m/s that VDI N4 gives for forced-draft towers
  (VDI-Wärmeatlas N4, Sec. 3.1.5, p. 1942: "Luftgeschwindigkeiten von 2,5 bis 3,5 m/s im Turm", limited to < 3.5 m/s
  against water carry-over). Referred to the mean velocity in the fill cross-section (`v_fill`, own reading -- VDI
  says only "im Turm").
- **Design ambient**: VDI N4 rule (wet bulb not exceeded on more than ten days per year), real hour of the climate
  year (section "Design point Munich"). Stricter than the predecessor's dry-cooler point (20 °C / 60 %, exceeded in
  20 % of the hours) on purpose: the dry cooler has the hybrid (precooling) fallback, the cooling tower has none.
- **Site**: Munich (DWD station 03379, `climate_data/`, shared with the dry-cooler comparison).

## Reuse of the predecessor's code

| what | where |
|---|---|
| climate year, wet-bulb temperature, station pressure | `src/inputs/weather.py` |
| fan power | `src/auxiliaries/economics.calc_fan_power` |
| cooling limit (wet bulb) | `src/thermo/precooling.calc_cooling_limit` |
| fluid and humid-air properties | `src/thermo/fluid_properties.py` |
| fan control pattern (smallest sufficient air flow, brentq) | `comparison/operation.control_point` |
| year loops, annual summary, costs | `comparison/operation.py` (needs rows with the columns of `comparison/evaluate.run_point`) |

## poppe.py -- implementation notes

Governing equations with the water temperature as independent variable, integrated with classic RK4 from the bottom
(air inlet) to the top; outer brentq iteration on the outlet humidity Y_o (needed in the water mass balance, VDI Gl. 24).

- **Unsaturated air** (Y <= Y_sat(T_L)): VDI-Wärmeatlas N4, Gl. (20), (21), (24), (25); Merkel number
  dMe/dT_W = c_pW / N with the local water flow inside the integral (Kröger Eq. 4.2.29), the definition used by
  Kloppers' fill data.
- **Supersaturated air** (mist, Y > Y_sat(T_L)): not in the VDI; Kröger 2004, Eqs. 4.2.18, 4.2.33-4.2.36 (pp. 242,
  246 f.) = Kloppers, dissertation, Eqs. B.33, B.38, B.42, B.43, B.47 (pp. B.7 f.). Y is the total water content
  (vapour + mist); the evaporation is driven by Y_sat(T_W) - Y_sat(T_L); the integrated enthalpy is h_L_ss (mist as
  liquid). For Y = Y_sat(T_L) the equations coincide with the unsaturated ones, so the switch is continuous
  (test `test_switch_is_continuous`).
- **Switching in every Runge-Kutta stage**: `air_state(h, Y, p, ...)` decides from the current state whether the air
  is supersaturated (T_L from the unsaturated formula, test Y > Y_sat(T_L) -- equivalent to Kloppers' T_wb > T_a) and
  returns T_L and Y_sat(T_L); in the supersaturated case T_L follows from h_L_ss (`moist_air.T_L_from_h_L_ss`).
- **Property model**: `saturation='coolprop'` (operation) or `'kroeger'` (validation), used for the saturation at the
  water AND at the air temperature.

### Validation against Kloppers' worked example (dissertation, App. G)

2 intervals, interval 1 unsaturated, interval 2 supersaturated. Kloppers decides the regime at the START of each
interval and keeps the saturation humidity w_sa of the start for all four Runge-Kutta stages (p. G.9: w_sa(2,1) =
w_sa(1); p. G.11: "by proceeding along the same lines"). Repeating exactly this procedure with `poppe.derivatives`
(test helper `kloppers_integrate`) reproduces every stage (j, k, l) and the end state:

| | Kloppers | code, his procedure |
|---|---|---|
| T_a level 1, w_sa | 290.8448 K, 0.012689 | 290.8448 K, 0.012689 |
| j, k, l stage (2,1) | 0.007599, 24957, 0.3731 | 0.007599, 24957, 0.3731 |
| w_o, i_ss, Me_P | 0.02226, 75378 J/kg, 0.7341 | 0.022265, 75378 J/kg, 0.73412 |
| T_ao | 297.85 K | 297.84 K |

Misprints in App. G: p. G.10 Lewis factor printed with 0.662 instead of 0.622 (value 0.9229 is with 0.622);
p. G.11 m_w/m_a printed 0.9548 once instead of 0.9584; l(2,3) printed 0.03364 instead of 0.3364; in step (1,2)
Kloppers reuses i_v(1,1) = 2553650 instead of 2559265 (0.1 J/kg in i_ma(1)).

**Finding**: the frozen w_sa makes Kloppers' procedure only first order in the interval size. With switching and
Y_sat(T_L) in every stage (`poppe.integrate`) the solution is converged already with 2 intervals; Kloppers' procedure
approaches it only slowly (test `test_stage_switching_vs_kloppers_procedure`):

| intervals | Kloppers' procedure Y_o / Me | poppe.integrate Y_o / Me |
|---|---|---|
| 2 | 0.02226 / 0.7341 | 0.02133 / 0.7365 |
| 20 | 0.02150 / 0.7360 | 0.02133 / 0.7365 |
| 160 | 0.02135 / 0.7364 | 0.02133 / 0.7365 |

So the App. G outlet humidity 0.02226 carries a discretisation error of about 4 % (Me about 0.3 %).

## Fill data (`fill_evaluation.py`, `cooling_tower/data/kloppers2003_film_fill.csv`)

Kloppers, dissertation, App. T: cross-corrugated film fill, fill heights 0.6 / 0.9 / 1.2 m, 18 tests each, frontal
area 2.25 m^2. Measurements (Tables T.1/T.5/T.9) and his evaluation (Tables T.2/T.6/T.10) transcribed from the scanned
PDF and checked number by number against the page images; m_w/G_w = m_a/G_a = 2.25 m^2 in all 54 rows. G_a is formed
with the dry air flow. Range: G_w 2.7-6.8 kg/(m^2 s), G_a 1.2-4.2 kg/(m^2 s), T_wi 37.3-47.6 °C.

Each test is re-evaluated with `poppe.design` and CoolProp, i.e. with exactly the code and properties of the design
(consistency rule). Inlet humidity from dry and wet bulb (`moist_air.Y_inlet_wb`, CoolProp input 'B').
Result (`python -m cooling_tower.fill_evaluation`, test `test_fill_tests_kloppers_coolprop`):

| | CoolProp | Kröger properties (cross-check) |
|---|---|---|
| Me/L_fi vs. Kloppers' Me_P, mean | -0.13 % | +0.09 % |
| Me/L_fi vs. Kloppers' Me_P, max | 0.33 % | 0.9 % |
| air outlet temperature vs. Kloppers' T_aoP, max | 0.04 K | 0.03 K |
| air outlet temperature vs. measurement, mean / max | -0.31 K / 1.7 K | same |
| supersaturated at the outlet | 54 of 54 | 54 of 54 |

The remaining -0.13 % is the property model (systematic). The deviation from the measured outlet temperature is the
same for Kloppers' own Poppe values, i.e. a property of the model / measurement, not of the implementation.
The column `Me_P_calc` is the consistent data base for the fill correlation (`fill.py`).

## Fill correlation (`fill.py`)

Me/L_fi = c1 G_W^c2 G_L^c3 L_fi^c4 (form of Kloppers T.1 / Kloppers & Kröger 2005, HTE 26(4), without temperature
term), least squares on ln(Me/L_fi) over the 54 re-evaluated tests (column `Me_P_calc`, CoolProp):

| fitted to | c1 | c2 (G_W) | c3 (G_L) | c4 (L_fi) | R^2 / rms / max |
|---|---|---|---|---|---|
| own Poppe evaluation (used) | 1.188165 | -0.418096 | 0.712917 | -0.278129 | 0.9870 / 3.95 % / 12.59 % |
| Kloppers' Me_P (check) | 1.190879 | -0.419640 | 0.714317 | -0.278358 | |
| Kloppers' Me_M (comparison only) | 1.095551 | -0.479172 | 0.773185 | -0.309588 | |

Standard errors (own fit): ln c1 0.0273, c2 0.0163, c3 0.0132, c4 0.0196. Validity = test range: G_W 2.687-6.831,
G_L 1.181-4.186 kg/(m^2 s), L_fi 0.6-1.2 m, water inlet 37.3-47.6 °C; `check_range` warns outside. Fill height in
closed form: L_fi = (Me_req/(c1 G_W^c2 G_L^c3))^(1/(1+c4)).

No water-temperature term: exponent +0.32 +- 0.33, T_wi correlated with L_fi (r = -0.73) and G_W (r = -0.55), no
improvement of the fit; all temperature exponents in the literature (Kloppers R.6-R.10, T.2; VDI N4 Abb. 9a) are
Merkel-based.

## Data situation: other fill data (literature search 2026-11-20)

A Poppe evaluation needs raw tests with the inlet air humidity (wet bulb or relative humidity) and the pressure, per
fill height and with separate water and air loadings. Found:

| source | fill | evaluation | usable for Poppe? |
|---|---|---|---|
| Kloppers 2003, App. T | cross-corrugated film, 0.6/0.9/1.2 m, 54 tests | Merkel, Poppe, e-NTU | yes (used) |
| Kloppers 2003, App. R / App. S | trickle (1.08-1.98 m) / splash (2.5-3.2 m) | Merkel, Poppe, e-NTU | yes, but not film; not used |
| Vitkovic 2017 (MCM'17, HTFF 136) | film, 4 and 6 layers, 12 points | Merkel | no: inlet air humidity and pressure missing, fill product not named |
| Dvořák & Nožička 2014 (EPJ Web Conf. 67) | film, 6 layers | Merkel | no: diagrams only |
| Reuter & Kröger 2009 (R&D J. SAIMechE 25) | cross-fluted film, wettability | Merkel | no: Merkel-number ratios only |
| Ruiz et al. 2022 (Appl. Therm. Eng. 206, 118065) | trickle-type, inverted prototype | Merkel, whole tower Me = 0.4913 (L/G)^-0.3435 | no: 6 averaged runs, no pressure, no cross-section, not film |
| Lucas et al. 2009 / 2013 (refs. in Ruiz et al.) | commercial film-fill tower | Merkel, whole-tower characteristic | no: tower characteristic, not a fill characteristic |
| manufacturer data (CTI) | various | Merkel KaV/L | no raw data |

Ready-made Poppe correlations for film fills: only Kloppers' own (Tables T.3/T.7/T.11, same 54 tests). The design is
therefore limited to the range of Kloppers' film fill. Size of the error a Merkel fill correlation would cause in a
Poppe design, for this fill: Me_P/Me_M = 1.07-1.28 for the same test (Tables T.2/T.6/T.10).

## Design point Munich

Rule: VDI N4, Sec. 6.1: wet-bulb temperature "die an zehn Tagen pro Jahr nicht überschritten wird". Climate year of
the predecessor (DWD 03379, 2025-10-09 .. 2026-10-08, 8760 h, RH capped at 99 %). Evaluation: wet bulb of every hour,
daily maximum, sorted descending; the 11th day is the design day (exceeded on 10 days). Design state = the measured
hour of that day with the highest wet bulb (no averaging over several hours):

| quantity | value |
|---|---|
| hour | 2026-08-28 10:00 UTC |
| dry bulb T_L,in | 29.2 °C (measured) |
| relative humidity | 46.9 % (measured) |
| pressure p | 94950 Pa (measured station pressure) |
| humidity Y_in | 0.01277 kg/kg (computed) |
| wet bulb | 20.60 °C (computed, CoolProp; Kröger: 20.59 °C) |

Other readings of the rule, for comparison: ASHRAE 0.4 % (35 h) 20.51 °C; 10 days x 24 h = 240 h exceeded 19.10 °C;
daily mean exceeded on 10 days 18.86 °C. Highest wet-bulb hour of the year (predecessor's `wettest_warm`):
2026-08-01 18h, 22.8 °C / 91.3 %. Limitation: one year of data, the VDI rule is meant as a long-term statistic.

First computed by inverting Kröger's humidity-from-wet-bulb relation (Kröger 2004, Eq. A.3.5) with Kröger's
saturation pressure; confirmed with CoolProp (`weather.add_wet_bulb`, `python -m cooling_tower.hand_design`,
2026-11-22): same design day and hour, the same ten days above it, wet bulb 20.60 °C.

## First hand design (2026-11-20)

Task as the predecessor: 1 kg/s water per module, 37 -> 25 °C (Q about 50 kW), approach to the wet bulb 4.4 K.
Everything scales with the water flow (area, air flow, fan power, evaporation per kg/s); fill height, Me and
Delta_p depend only on the loadings. Computed with poppe.design, the own fill correlation and pressure_drop.py,
first with Kröger's properties; `python -m cooling_tower.hand_design` recomputes the design point and this section
with CoolProp. The CoolProp run (2026-11-22) agrees in the fourth digit (1.2 m: m_W/m_L 0.8573, Me_req 2.0298,
A_fr 0.3687 m^2, air out 31.20 °C / 0.02949, Delta_p 166.1 Pa, P_F 258.2 W, evaporation 70.2 kg/h); the values
below are the Kröger ones.

Procedure: v_fill = 3 m/s fixes the air loading (G_L about 3.16-3.18 kg/(m^2 s), changes only with the density). The
only free variable is then m_W/m_L; it sets G_W, A_fr, Me_req and the fill height:

| m_W/m_L | Me_req | G_W | A_fr [m^2 per kg/s] | L_fi required [m] | in test range? |
|---|---|---|---|---|---|
| 0.60 | 1.71 | 1.91 | 0.524 | 0.77 | no (G_W) |
| 0.70 | 1.82 | 2.22 | 0.450 | 0.91 | no (G_W) |
| 0.80 | 1.95 | 2.53 | 0.395 | 1.09 | no (G_W) |
| **0.857** | **2.03** | **2.71** | **0.369** | **1.20** | **yes** |
| 0.90 | 2.10 | 2.85 | 0.352 | 1.30 | no (L_fi) |
| 1.00 | 2.29 | 3.15 | 0.317 | 1.55 | no (L_fi) |
| 1.20 | 2.84 | 3.77 | 0.266 | 2.33 | no (L_fi), supersaturated |

From about m_W/m_L = 1.75 the air reaches the water temperature (PoppeError, task not feasible). With the fill in
0.3 m layers only 1.2 m (4 layers) lies in the test range; 0.9 m would need G_W = 2.20 (below the tested 2.69).

Result per 1 kg/s water:

| quantity | value |
|---|---|
| m_W/m_L | 0.857 (dry air 1.167 kg/s) |
| frontal area A_fr | 0.369 m^2 (about 0.61 x 0.61 m) |
| fill height | 1.2 m (4 layers) |
| Me_req | 2.03 |
| air outlet | 31.2 °C, Y_out = 0.0295, not supersaturated |
| Delta_p | 166 Pa: fill 118.8, drift eliminator 24.4, fan -> plenum 10.6, exit 5.0, water distribution 2.5, supports 2.4, fan inlet 1.5, spray zone 1.0 |
| volume flow at the fan | 1.09 m^3/s |
| fan power (eta_F = 0.7) | 258 W (about 0.5 % of Q) |
| evaporation | 70 kg/h (about 2 % of the water flow), without drift and blowdown |

Comparison 0.9 m fill (extrapolated in G_W): 264 W, 23 % more area -- no advantage.

Assumptions: fan area A_F = 0.4 A_fr (no `geometry.py` yet), plenum and outlet = A_fr, drift eliminator type c,
L_sp = 0.15 m, pump power not included (added 2026-11-29, see "Pump power"). Since 2026-12-01 the air path comes from
`geometry.py` (section "Geometry"): 1.2 m: Delta_p 159.3 Pa, P_F 247.7 W (Kröger properties).

Remarks: the solution lies at two edges of the test range at once (L_fi = 1.2 m, G_W about 2.7) and has no reserve;
the water inlet 37.0 °C is just below the tested 37.3-47.6 °C (the correlation has no temperature term).

## Operation (`evaluate.py`) -- building blocks 2 and 3

In every operating point the Merkel number the Poppe equations require must equal the one the fill provides:
Me_req(T_W_o, m_dot_L, ambient) = Me_fill = c1 G_W^c2 G_L^c3 L_fi^(1 + c4) with G_L = m_dot_L / A_fr. Me_req comes
from `poppe.design` (no separate rating integration). `Tower` holds what is built (A_fr, L_fi, m_dot_W, design air
flow = full fan speed, fill correlation).

- `air_flow_for_target` (block 2): T_W_o = target, brentq on m_dot_L in [m_dot_L_min, m_dot_L_design]. More air
  lowers Me_req and raises Me_fill -> one root. Outside the interval: `NotBracketed` with side 'low' (the smallest
  air flow already reaches the target) or 'high' (full air flow is not enough).
- `rate` (block 3): air flow given, brentq on T_W_o in [max(T*, 0.01 °C), T_W_i - 0.001 K]. T* (`T_W_o_limit`):
  h''_L(T*) = h_L,in, below it the driving force at the bottom is negative; T* lies slightly below the wet bulb
  (20.51 vs. 20.59 °C at the design hour, Kröger), because at the wet bulb the saturated air also holds the enthalpy
  of the evaporated water. If the fill would cool the water to 0.01 °C: `NotBracketed('low')` (frost).
- Where `poppe.design` has no solution, Me_req is set to 1e6 ("infinitely much fill"): the residual stays monotonic,
  brentq still finds the root in the feasible part. Besides `PoppeError`, a plain `ValueError` from
  `moist_air.T_L_from_h_L` can occur close to the pinch (trial outlet humidity -> air enthalpy outside -40..60 °C);
  it is treated as infeasible as well, invalid inputs are checked before.

Decisions (2026-11-22): A) smallest air flow = lower end of the tested air loading, G_L = 1.181 kg/(m^2 s) (no
extrapolation); B) overcooling is accepted (no bypass); C) frost is only flagged for now; D) the warming of the air
by the fan is neglected (checked 2026-12-02, see below).

Check of decision D (2026-12-02, design hour 2026-08-28 10 UTC, tower of `design_tower`, CoolProp): upper estimate
with the whole electric fan power heating the air, Delta T_L = P_F / (m_L c_p) = 247.7 W / (1.1664 kg/s * (1006 +
1860 Y) J/(kg K)) = 0.206 K. `control_point` with T_L + 0.206 K at the same Y: the tower already runs at full air
(load 1.0), so the water outlet rises from 25.000 to 25.032 °C (+0.032 K = 0.3 % of the 12 K range, 0.7 % of the
4.4 K approach); P_F +0.27 W. At part load Delta T_L scales about with load^2 (mean load 0.55: about 0.06 K), and the
fan can compensate by slightly more air. With fan heat a few more hours would miss the target by some hundredths of a
kelvin. The neglect is therefore justified.

Behaviour of a tower close to the hand design (m_W/m_L 0.85, A_fr 0.3718 m^2, fill 1.19 m; Kröger properties):

| ambient | T_W_o at m_dot_L_min | air flow for 25 °C |
|---|---|---|
| -20 °C | 23.7 °C (overcooling) | -- |
| -10 °C | 24.7 °C (overcooling) | -- |
| -5 °C | 25.3 °C | 38 % of the design air flow |
| 0 °C | 25.9 °C | 41 % |
| 10 °C | 27.1 °C | 49 % |
| 24 °C | 29.5 °C | 79 % |
| hottest hour 2026-08-01 (wet bulb 21.7 °C), full air flow | 25.7 °C (target missed) | -- |

At m_dot_L_min the water-to-air ratio is about 2.3: the air heats up close to the water temperature at the top
whatever its inlet temperature, so overcooling occurs only below about -7 °C and only by about 1 K; with decision A
the fan practically never runs below about 38 % of the design air flow.

Tests: design point reproduced in both directions (air flow rel. < 1e-4, T_W_o = 25.000 °C), rating inverse of the
air-flow search, more air -> colder water and never below T*, hottest hour 'high', -15 °C 'low' with overcooling,
T* below the wet bulb. The Kröger range warnings (air temperatures of -7 to 0 °C) seen in some of these tests are
presumably trial states of infeasible iterations close to the pinch (not traced; results unaffected).

### Building block 4: `control_point` (one hour)

1. `air_flow_for_target` for 25 °C. Result: regime 'controlled'. `NotBracketed('low')`: regime 'min_air', rating
   at m_dot_L_min (overcooling accepted, decision B). `NotBracketed('high')`: regime 'full_air', rating at full air
   flow, target missed (limited). If the rating reports frost (water would reach 0.01 °C), the point is computed at
   0.01 °C and flagged.
2. For the resulting point: pressure drop (`pressure_drop.tower_pressure_drop`, `Tower.path`), fan power, heat
   rejected Q = m_L (h_L,o - h_L,i) (air side; equals the water side incl. evaporation, VDI N4 Gl. 17, test),
   evaporation, air outlet, fill range check.
3. Result row with the column names of `comparison/evaluate.run_point` where they fit: T_a_amb, T_c_i, T_c_o, T_a_o,
   Q_kW, m_dot_a, V_dot_a, Delta_p_a, P_fan, P_pump (pump_power, since 2026-11-29), m_dot_ev, target_met (T_c_o <= 25 +
   TARGET_TOL, TARGET_TOL = 0.01 K as comparison/config), limited, freeze ("Stunden mit Frost-Umgebung": ambient < 0 °C, or the water would reach 0.01 °C); plus
   regime, Y_amb, Y_a_o, supersat, load (= m_L / m_L,design), v_fill, Me, fill_in_range.

Run time: 10 RK4 intervals in operation (Me within 1e-5 rel. of 20/40 intervals at the design, a cold and a
supersaturated point, test < 1e-4); air-flow search tolerance 1e-4 of the design air flow.

Example (tower of the tests close to the hand design, A_F = 0.4 A_fr, Kröger properties, per kg/s water):

| ambient | regime | T_c_o | air flow | v_fill | Delta_p | P_fan | evaporation |
|---|---|---|---|---|---|---|---|
| design hour 29.2 °C | controlled | 25.00 °C | 100 % | 3.00 m/s | 165 Pa | 258 W | 70.2 kg/h |
| 24 °C, Y 0.011 | controlled | 25.00 °C | 79 % | 2.33 m/s | 101 Pa | 121 W | 64.3 kg/h |
| 10 °C, Y 0.005 | controlled | 25.00 °C | 49 % | 1.41 m/s | 40 Pa | 28 W | 58.1 kg/h |
| hottest hour 22.8 °C, wet bulb 21.7 °C | full_air (limited) | 25.70 °C | 100 % | 2.96 m/s | 163 Pa | 250 W | 56.9 kg/h |
| -15 °C, Y 0.0009 | min_air (Frost-Umgebung) | 24.19 °C | 37 % | 1.03 m/s | 24 Pa | 12 W | 58.4 kg/h |

### Building block 5: `year` and `annual_summary`

- `year(tower, df=None, stride=1)`: `control_point` for every stride-th hour of the climate year (predecessor's
  `weather.load_year` / `hourly_states`, RH capped at 99 %), inlet humidity from T, phi, p with CoolProp
  (`moist_air.Y_inlet`). One row per hour (index UTC). An hour that fails is kept with the message in `error`, the
  year runs to the end.
- `annual_summary(rows, hours_per_row=stride)` per module: E_fan_kWh, E_pump_kWh, Q_MWh,
  water_evap_m3 (evaporation only, 1000 kg/m^3 as the predecessor), hours: target met, limited, full air, min air,
  Frost-Umgebung (freeze), fill out of range, error; mean load, highest T_c_o, highest fan power.
- Tower for the year: `hand_design.design_tower(L_fi=1.2)` (solve_for_height at the design point; air path from
  `geometry.TowerGeometry` since 2026-12-01, before A_F = 0.4 A_fr).
- Run: `python -m cooling_tower.evaluate [stride]`; result in `output/cooling_tower_year_stride<n>.csv` (git-ignored).
  Expected run time with CoolProp: about 0.35 s per hour (timing check 2026-11-22, 20 intervals; now 10), i.e. well
  under an hour for the full year.

### Year report (`year_report.py`)

From the hourly rows of a year run: table per calendar month and for the year (hours, mean ambient temperature,
mean load, mean / max fan power, fan energy, evaporation, drift, blowdown, make-up, wastewater, heat, hours limited /
min air / Frost-Umgebung, highest water outlet temperature, monthly shares of fan energy and evaporation), printed and written
as `<name>_monthly.csv`, and one figure `<name>.png` (fan energy and mean load per month, make-up water per month
split into evaporation / drift / blowdown, daily means over the year, duration curve of the load), and an Excel
workbook `<name>.xlsx` (sheets 'Monate' with the year row, the shares and the water costs as Excel formulas and the
water price / wastewater fee as input cells below the table, 'Stunden' with all hourly rows and a filter, 'Info';
needs openpyxl, added to requirements.txt).
October combines 9-31 Oct 2025 and 1-8 Oct 2026. Called at the end of every year run;
on an existing file: `python -m cooling_tower.year_report [output/cooling_tower_year_stride1.csv] [--show]`.

### Full year (2026-12-01, CoolProp, tower of `design_tower` with `geometry.py`: A_fr 0.3687 m^2, 1.2 m, A_F = 0.5 A_fr)

Per module (1 kg/s water):

| quantity | 2026-11-24 (A_F = 0.4 A_fr) | 2026-12-01 (`geometry.py`) |
|---|---|---|
| fan energy | 427.1 kWh (mean 48.8 W, max 261 W) | 410.4 kWh (mean 46.8 W, max 250 W), -3.9 % |
| pump energy | -- (not yet computed) | 525.4 kWh (constant 60.0 W) |
| auxiliary energy fan + pump | -- | 935.8 kWh |
| evaporation / make-up / blowdown | 522.6 / 961.1 / 432.2 m^3 | unchanged |
| heat | 455.6 MWh | unchanged |

The fan power is 3.3-4.1 % lower in every hour (fan inlet and fan -> plenum are smaller, all losses scale with the
square of the velocity); air flow, evaporation and water outlet temperature are identical hour by hour, as are the
regimes (8698 h controlled, 33 h min air, 29 h full air), the 28 limited hours (T_c_o up to 25.72 °C), the 875 h
"Stunden mit Frost-Umgebung" (ambient below 0 °C; the water stays at or above 24.66 °C), 0 errors and all hours
in range. June-August: 51 % of the fan energy. The pump is the larger consumer
(56 % of the auxiliary energy): it always runs with the full water flow, and 65 % of its head is the nozzle pressure
(Thacker 1997), while the fan runs at a mean load of 0.55.

### Full year (2026-11-24, CoolProp, tower of `design_tower`: A_fr 0.3687 m^2, 1.2 m, A_F = 0.4 A_fr)

Run time 62 min. Per module (1 kg/s water): fan energy 427 kWh (mean 49 W, max 261 W), evaporation 523 m^3
(1.66 % of the circulated water), heat 455.6 MWh; 8698 h controlled, 33 h min air (-6.8 to -10.7 °C, T_c_o down
to 24.66 °C), 29 h full air; 28 h limited (T_c_o up to 25.72 °C) on exactly the 10 days above the design day of the
VDI rule (19/24/27/29 June, 1-5 and 27 August) -- design rule and operation agree; 875 h "Stunden mit Frost-Umgebung" (= hours below
0 °C ambient); no errors, all hours inside the tested range; load median 0.52, 90 % of the hours below 0.75; outlet air
supersaturated in 88 % of the hours. June-August: 52 % of the fan energy; evaporation per month 39-47 m^3.

## Pump power (`evaluate.pump_power`)

Static lift of Kloppers (2003, App. U, Eq. U.3, p. U.3), P = m_W g (H_3 + L_fi + L_sp), extended by the nozzle
pressure and divided by the pump efficiency (decision 2026-11-29):

    P_pump = m_W [g (H_3 + L_fi + L_sp) + Delta_p_nozzle / rho_W] / eta_pump  =  m_W g H / eta_pump

| quantity | value | source |
|---|---|---|
| formula N = V H rho g / eta | with V rho = m_W | Nitsche, Nitsche-Planungs-Atlas, Springer Vieweg 2020, Sec. 3.5.1, p. 192 |
| static lift H_3 + L_fi + L_sp | | Kloppers 2003, Eq. U.3; composition of the tower pumping head: Hensley 2009, glossary p. 16, Sec. V.E p. 72 |
| Delta_p_nozzle | 35 kPa (3.57 m) | Thacker 1997, Sec. 2.5, pp. 12-13 (medium pressure nozzles of mechanical draught towers 20-100 kPa, pp. 1-2); Viljoen 2006 p. 20: measured 1.5-7 m |
| eta_pump | 0.9 | as the predecessor (Towler 2022, Sec. 20.7); Nitsche: eta of pump and motor, example 50 % |
| L_sp | 0.15 m | Kloppers' fill tests (FlowPath.L_sp); Thacker: nozzles 17-40 cm above the fill |
| H_3 | d_F + 0.1 m = 0.58 m | `geometry.py` (section "Geometry") |
| g, rho_W | 9.81 m/s^2, 1000 kg/m^3 | Nitsche; predecessor |

Pipe friction neglected for now. The water flow is constant, so P_pump is the same in every hour. H_3 is a new field
of `FlowPath` (only for the pump head, not in the air-side pressure drop).

Design tower (1 kg/s, L_fi 1.2 m, H_3 from `geometry.py`): H = 0.58 + 1.2 + 0.15 + 3.57 = 5.50 m, P_pump = 60.0 W,
525 kWh/a -- more than the fan (410 kWh/a in the year run of 2026-12-01). The nozzle pressure is 65 % of the head.

## Geometry (`geometry.py`)

Forced-draft counterflow tower with an axial fan at the side, below the fill, blowing horizontally into the space
between basin and fill (VDI N4, Abb. 2, p. 1939). `TowerGeometry(A_fr, L_fi)` gives the dimensions and the
`FlowPath` for the pressure drop and the pump; `hand_design` uses it for the sweep and for `design_tower`.

| quantity | value | source |
|---|---|---|
| plan | square, B = sqrt(A_fr) | own assumption |
| fan area A_F | 0.5 A_fr | Monroe, "Improving Cooling Tower Fan System Efficiencies", Combustion 50(11), May 1979, p. 5 (fan coverage >= 40 % induced, 50 % forced draft -- stated for dry towers; for wet towers optimum cell size and evaluated horsepower); Kröger 2004 Vol. 2 p. 29; API 661 / ISO 13706: >= 40 %. Lower bound for the air distribution (own transfer); optimisation 0.5 ... pi/4 later in `design.py` |
| fan diameter | d_F = sqrt(4 A_F / pi) | casing area, hub not deducted (A_c in Kröger) |
| fan inlet | rounded, zeta_E = 0.05 | VDI L1.3, Fig. 4, p. 1365 (unchanged) |
| air inlet height | H_3 = d_F + 0.1 m | own assumption for the freeboard; Hensley 2009 p. 39 and ASHRAE 2020 pp. 40.13 f. only qualitative |
| plenum | A_plenum = B H_3 (normal to the fan jet) | fan -> plenum Borda-Carnot without recovery (VDI L1.3 Eq. 7); Kröger Vol. 2 pp. 26-28: K_rec only for fans blowing directly onto the bundle |
| spray zone | L_sp = 0.15 m | Kloppers' fill tests (unchanged) |
| outlet | open over A_fr | unchanged |

Checks: d_F <= B (A_F/A_fr <= pi/4 = 0.785) and A_F < A_plenum.

Design tower (A_fr 0.3687 m^2, 1.2 m): B = 0.607 m, A_F = 0.184 m^2, d_F = 0.484 m, H_3 = 0.584 m, A_plenum =
0.355 m^2. Design point (Kröger properties): Delta_p 166.1 -> 159.3 Pa, P_F 258.2 -> 247.7 W (fan -> plenum 10.6 ->
4.4 Pa, fan inlet 1.5 -> 0.9 Pa); pump 59.0 -> 60.0 W. Year run: fan energy 427 -> 410 kWh (section "Full year").

## Water balance (`water_balance.py`)

Balance of the basin, steady state, per hour from the evaporation of the year rows:

| quantity | formula | source |
|---|---|---|
| make-up M_mu | M_ev + M_d + M_b | Perry's Eq. 12-18 (p. 12-17); Hensley Eq. 2 |
| evaporation M_ev | Poppe (`m_dot_ev`) | VDI N4 Gl. 24 |
| drift M_d | 0.0002 M_W (M_W = 1 kg/s circulating water) | Perry's Eq. 12-20 (< 0.02 % with modern eliminators) |
| blowdown M_b | M_ev / (KF - 1) - M_d, not below 0 | VDI N4 p. 1956 after Gl. 50; Perry's Eq. 12-22; Hensley Eq. 5 |
| wastewater | = M_b (evaporation and drift leave with the air) | |
| cycles KF | TDS_max / TDS_make-up = 850 / 387.8 = 2.19 | VDI N4 Gl. 50 |

TDS_max = 850 ppm (VDI N4 p. 1956: 800-900 ppm). TDS_make-up = 0.7 mg/l per µS/cm x 554 µS/cm (SWM Wasseranalyse)
= 387.8 mg/l. Factor 0.7 from Kölle, *Wasseranalysen - richtig beurteilt*, 4th ed. 2017, Sec. 3.10.2: apart from
special cases the residue on evaporation (Abdampfrückstand) is fairly proportional to the conductivity, 1000 µS/cm
correlate with 700 mg/l (after Sontheimer et al. 1980). The residue on evaporation is the weighed dissolved matter,
i.e. what TDS means. Consistent with US EPA "5.9 Conductivity" (citing Standard Methods 2510, APHA 1992): 0.55-0.9,
empirically determined. Bergemann 2005 (Wassergütestelle Elbe, Sec. 3.1) gives 0.43-0.53 for fresh water, but for
the salt content without bicarbonate (own reading), so not applicable here. Earlier value 0.5 (OsmoFresh blog)
replaced 2026-11-27. With unclipped blowdown
M_mu = M_ev KF/(KF - 1), independent of the drift (the drift only replaces part of the blowdown).

Per hour quasi-steady (the blowdown follows the evaporation of the same hour; the real basin concentration lags, the
annual sums are the same). Costs: make-up x water price 1.84 EUR/m^3 (as the predecessor, SWM net from 2026-07-01),
Munich wastewater fee (Schmutzwassergebühr) 2.02 EUR/m^3, no VAT (Münchner Stadtentwässerung, EAS), on the
blowdown only. Munich charges by default on the whole fresh water (Frischwassermaßstab); water not discharged to the
sewer is deducted on application if measured with a calibrated intermediate meter (Zwischenzähler, § 7 EAS).
Assumed (variant b, decision 2026-11-27): meter installed, evaporation and drift deducted. Without the deduction the
fee would apply to the whole make-up water. The columns are added when a year file is loaded
(`year_report.load_rows`, `water_balance.add_columns`), so existing year files need no new run;
`python -m cooling_tower.water_balance [year file]` prints the annual balance. New column `m_dot_c` (circulating
water) in `control_point`; older files use 1 kg/s.

Full year (file of 2026-11-24, KF 2.19), per module: evaporation 522.6 m^3, drift 6.3 m^3, blowdown 432.2 m^3,
make-up 961.1 m^3 (1.84 x evaporation), wastewater 432.2 m^3; water cost 1768 EUR/a, wastewater fee 873 EUR/a,
together 2641 EUR/a.
Smallest hourly evaporation 56 kg/h, so the blowdown is never clipped. Make-up per month 71-87 m^3.

## Table mode (`me_table.py`)

A full year with `poppe.design` in every hour takes about 62 min, too long for design.py (many designs, plant sizes,
interest sensitivity). Idea of the predecessor's `src/solvers/ntu_table.py`: compute the characteristic once, store it
on disk, interpolate in the year loop, solve directly where the table cannot answer.

For the fixed water temperatures of the task (37 -> 25 °C) the Merkel number the Poppe equations REQUIRE depends only
on the inlet air (T_L, phi, p) and the air-to-water ratio x = m_dot_L / m_dot_W -- not on the fill, the cross-section
or the plant size (all per kg/s of water). The tower enters only through the Merkel number the fill PROVIDES (closed
formula). One table therefore serves every design and size.

- Table: ln Me_req, T_L,o, Y_o, h_L,o, m_dot_ev (per kg/s water), supersaturation on the grid T_L -12...38 °C
  (1 K), phi 0.10...0.95 (0.05) and 0.99, p 92000 / 94600 / 97200 Pa, x 0.15...1.70 (72 points, geometric;
  decision 2026-12-09); 209,304 points, 105,698 of them infeasible (too little air, NaN: the air would have to take up
  about 50/x kJ/kg, more than the distance to h'' at 37 °C). Interpolation linear in T_L, phi, p and ln x, Me as
  ln Me (Me falls with x roughly like a power law, straight in ln-ln). Stored in
  `cache/cooling_tower/me_table_v1_37_25.npz` (git-ignored); built once per machine, about 80 min
  (`python -m cooling_tower.me_table`, or automatically at the first table run).
- `evaluate.control_point_table`: brentq on x for Me_req(x) = Me_fill(x m_dot_W), then pressure drop and fan power as
  in `control_point` (shared `_result_row`). Solved directly instead (column `source` = 'direct'): min air and full
  air (the water outlet is not 25 °C there), states outside the axes, a root next to an infeasible cell, another
  saturation model or water temperatures than the table's.
- `evaluate.year(tower, method='table')`.

Check against the direct year (design tower, 2026-12-01 year file), three grids tested on Jonas' machine
(2026-12-08/09):

| | direct | 1 K / 36 x | 0.5 K / 36 x | **1 K / 72 x (used)** |
|---|---|---|---|---|
| Points / build time | | 104,652 / 35 min | 207,252 / 86 min | 209,304 / 80 min |
| Run time of the year | 62 min | 39 s | 61 s | 61 s |
| Fan energy | 410.39 kWh | +0.38 % | +0.29 % | 411.42 kWh, +0.25 % |
| Evaporation | 522.615 m^3 | +0.001 % | -0.0002 % | 522.628 m^3, +0.002 % |
| Heat | 455.63 MWh | +0.05 % | +0.05 % | 455.73 MWh, +0.02 % |
| Hours min air (limited / full air / Frost-Umgebung) | 33 (28 / 29 / 875) | 30 | 31 | 33 (28 / 29 / 875) |
| Hours in another regime than direct | | 3 | 2 | 0 |

Per hour (table hours) for 0.5 K / 36 x and **1 K / 72 x**: fan power mean +0.26 % / **+0.16 %**, 99 % of the hours
within 0.71 % / 0.79 %, max 1.38 % / 1.51 %; air flow mean +0.09 % / +0.06 %; evaporation within 0.07 % / 0.05 %.
1 K / 72 x: 8694 hours from the table, 66 solved directly. The small positive bias comes from the linear
interpolation of the convex ln Me; 1 K / 72 x has the smaller mean error and the same regime in every hour, the
outliers (hot hours, T_L axis) are slightly larger. The annuity differs by about 1 EUR/a (15,398 against
15,397 EUR/a). The table is used for design.py and the sensitivities; final results of the chosen design can be
checked with a direct year.

## Cost model (`costs.py`)

**Annuity method of VDI 2067 Blatt 1** (decision 2026-12-08; formulas and values transcribed by Jonas from the norm,
the norm itself may not be copied). Four cost groups, no revenues:

    A_N = A_N,K + A_N,V + A_N,B + A_N,S                                    [EUR/a]

    a = (q - 1) / (1 - q^-T)                       annuity factor (q = 1: 1/T)
    b = [1 - (r/q)^T] / (q - r)                    price-dynamic present-value factor (r = q: T/q)

    A_N,K = (A_0 + A_1 + ... + A_n - R_W) a        per component
    A_n   = A_0 r_K^(n T_N) / q^(n T_N)            present value of the n-th replacement
    R_W   = A_0 r_K^(n T_N) [(n+1) T_N - T] / T_N / q^T     residual value
    A_N,V = A_V1 a b_V,   A_V1 = E_el c_el + V_makeup c_W + V_wastewater c_AW   (first year)
    A_N,B = A_B1 a b_B + A_IN a b_I,   A_IN = sum A_0 (f_Inst + f_W+Insp)
    A_N,S = A_S1 a b_S,   A_S1 = f_S sum A_0

The norm does not define the number of replacements; own definition n = ceil(T / T_N) - 1 (the last replacement still
has life left at the end: n T_N < T <= (n+1) T_N). Examples: T = 20, T_N = 15: n = 1, residual 2/3; T_N = 20: n = 0;
T_N = 8: n = 2, residual 1/2.

| Input | Value | Source |
|---|---|---|
| T | 20 a | service life of the cooling tower (Table A3), as the predecessor |
| q | 1.07 | worked example of VDI 2067 Bl. 1 (burner of a heating) |
| r_K, r_V, r_I | 1.03 | same example |
| r_B, r_S | 1.02 | same example |
| Tower (whole, incl. fan) | T_N 20 a, f_Inst 2 %, f_W+Insp 1.5 %, 0 h/a | Annex A, Table A3, 2.3.2.3 Rückkühlwerke |
| Pump | T_N 10 a, f_Inst 2 %, f_W+Insp 0 %, 0 h/a | Table A3, 2.2.2 Kaltwasser, Pumpen |
| f_S (insurance, taxes) | 1.5 %/a of A_0 | Towler & Sinnott 2022, Sec. 8.2.2, p. 280 (1-2 %) |
| Electricity | 0.2726 EUR/kWh | predecessor (`src/parameters.py`) |
| Water, wastewater | 1.84 / 2.02 EUR/m^3 | `water_balance.py` |

The example of the norm uses T = 30 a: b = 17.028 (r = 1.03) and 15.241 (r = 1.02), reproduced by `pv_factor`
(test). With T = 20 a: a = 0.09439, b = 13.332 (r = 1.03), 12.320 (r = 1.02). q and r are example values, not a
recommendation of the norm; a sensitivity on q is planned. With all factors 1 the annuities reduce to the static
annual costs (test). Table A3 gives 0 operating hours for these components, so A_B1 = 0.

**Investment A_0** (VDI 2067 gives no prices):
- Tower: Kintner-Meyer & Emery 1995 (ASHRAE J. 37(4) 46-55), cited after Rubio-Castro et
  al. 2011, Eq. (39): C = 31185 + 1606.15 A_fr L_fi + 1097.5 m_dot_L [US$, film fill]. Own assumptions (Rubio gives
  neither): price basis 1995 (CEPCI 381.1, from a secondary source, to be checked), installation included, U.S.
  price treated as Gulf Coast basis. The cost depends on fill volume and air flow, so L_fi and the air velocity have
  a price (design.py). Plausibility (hand check, not in the code): at 100 kg/s about 230,000 US$ (1995) against
  265,000 US$ (2010) of Towler Table 7.2, p. 255, "cooling tower and pumps" (170000 + 1500 S^0.9, S in L/s,
  100-10000 L/s). Towler's relation is not used: it depends only on the water flow (not on geometry or approach) and
  is not valid below 100 L/s (500 kW is about 10 L/s).
- Conversion (Towler p. 265): C_EUR = C_US$ CEPCI / CEPCI_basis * 1.11 / 1.1312; CEPCI 882.6 (August 2026, final),
  f_loc 1.11 (Germany, Table 7.7, 2003), 1.1312 US$/EUR (2003, Bundesbank); today's exchange rate cancels.
- Pump: price open (Jonas), input `CostParams.A0_pump_eur`, 0 until then.

The Towler variants of 2026-12-04 were removed: `components` (Towler's blower is a process blower, 193,000 EUR
installed for one module) and, 2026-12-08, `plant` (see above).

First result (year file 2026-12-01, tower of 1 kg/s, pump 0 EUR): A_0 = 75,393 EUR; A_N,K 7,117, A_N,V 3,645 (first
year 2,897), A_N,B 3,321, A_N,S 1,315, total A_N = 15,397 EUR/a. The fixed part of Kintner-Meyer (31,185 US$)
dominates at this size; the size sensitivity follows.

`python -m cooling_tower.costs [year file]` prints the breakdown and writes the year report with the Excel sheet
'Kosten' (the same model as formulas, inputs blue); `evaluate.py` does the same after a year run.

## Pressure drop (`pressure_drop.py`)

Forced draft: fan at the bottom, blowing into a plenum below the fill; the fan has to provide the total pressure drop
(VDI N4, 6.4). Framework VDI N4 6.3/6.4: K = Delta_p/(rho v^2/2) (Gl. 36), all coefficients referred to the mean
state in the fill and added (Gl. 40), Delta_p = K_tot rho_fill v_fill^2/2 (Gl. 41).

Reference state: m_av = m_L (1 + Y) below (i) / above (o) the fill, G_av,m = (G_av,i + G_av,o)/2,
1/rho_av,m = 0.5 (1/rho_av,i + 1/rho_av,o). Conversion of a coefficient to this state: Kloppers (D.5)
K_fi = K (rho_m/rho)(m_av/m_av,m)^2 (A_fr/A)^2 (exact form of the VDI conversion in 6.3).

| VDI 6.3 | component | coefficient (own reference state) | source |
|---|---|---|---|
| 1 | fan inlet | zeta_E = 0.05 rounded (0.5 sharp-edged, sensitivity), at the fan | VDI L1.3, Sec. 1.3, Fig. 4 |
| 1 | fan -> plenum | (1 - A_F/A_plenum)^2, at the fan (Borda-Carnot) | VDI L1.3 Eq. (7) = Kloppers (D.16) |
| 2 | rain zone | neglected | VDI N4 6.2; range of Kloppers (D.9) not met |
| 3 | fill supports | 0.5 (incl. contraction), below the fill | Kloppers App. J |
| 4 | fill | K_fdm = K_fdm1 L_fi, (T.4); + momentum (D.19); mean fill state | Kloppers App. T, App. D |
| – | expansion after the fill | (D.16) with sigma = 1 -> 0 | Kloppers (D.16) |
| 5 | spray zone | L_sp [0.4 G_W/G_L + 1], above the fill; L_sp = 0.15 m (as in the fill tests) | Kloppers (D.6) |
| 5 | water distribution | 0.5, above the fill | Kloppers D.2.3 |
| 6+7 | drift eliminator | 27.4892 Ry^-0.14247, Ry = m_av/(mu_av A_fr), above the fill | Kloppers (D.7), type c App. I |
| 8 | outlet shell | none (open outlet assumed -- to be confirmed) | – |
| 9 | exit | K = 1 at the outlet (Borda-Carnot, A_out/A_ambient -> 0) | VDI N4 6.3, VDI L1.3 Eq. (7) |

Fill: K_fdm1 = (5.154914 G_W^0.877646 G_L^-1.462034 + 10.806728 G_W^0.226578 G_L^0.293222) L_fi^-0.236292
(Kloppers T.4, r^2 = 0.904; against his 54 values K_fdm,P: rms 5.3 %, max 14.7 %; K_P is on average 0.3 % below
K_M, so the heat-transfer model hardly matters for the pressure drop). Momentum (D.19):
K_fi = K_fdm + (G_av,o^2/rho_o - G_av,i^2/rho_i)/(G_av,m^2/rho_m); without factor 2 because the coefficients refer
to the total pressure (D.2/D.3). Buoyancy neglected (forced draft).

Not used: Kloppers (D.10)-(D.12) (round towers with an open inlet around the circumference, d_i = 80-120 m),
(D.13)/(D.14) (induced-draft rectangular towers), (D.15) (supports of a tower shell), (D.8)/(D.9) (rain zone).

Properties: humid air after Kröger App. A (density A.3.1, viscosity A.1.3/A.2.3/A.3.3, `moist_air.rho_av`,
`mu_av`), as in Kloppers' examples. Supersaturated air: the gas holds Y_sat(T_L); the mist (Y - Y_sat) is neglected
in mass flow and density, as in Kloppers' dissertation, App. I, pp. I.6-I.7 (rho_av from Eq. A.3.1 at the saturated
state, m_av = m_a (1 + w_sa)). Decision 2026-11-24, instead of the former own assumption "mist adds mass but no
volume" (homogeneous model, VDI-Wärmeatlas H3.3 Eq. 3); difference < 1 %, none at the design point (not
supersaturated).
Fan power P_F = V_F Delta_p / eta_F, V_F at the fan (inlet air), eta_F = 0.7 (as in the predecessor's code).

Validation against Kloppers App. J (= Kröger Vol. 2, pp. 207-223): rho_av, mu_av, the conversions K_fsfi, K_wdfi,
K_spfi, K_defi, K_upfi and the momentum correction of the fill are reproduced (test
`test_conversion_to_fill_kroeger_example`). Misprint: the fan upstream coefficient on p. 220 is printed as 0.5, the
value used is the specified 0.52 (p. 208).

Example (37 -> 25 °C, L/G = 1, G_W = G_L = 3 kg/(m^2 s), L_fi = 1.2 m, A_F = A_fr/3, Kröger properties):
Delta_p = 160 Pa -- fill 110 Pa, drift eliminator 22 Pa, fan -> plenum 17 Pa, exit 4.5 Pa, the rest 1-2 Pa each.

## Change log

**2026-12-09**
- `me_table.py`: grid tests (Jonas): 0.5 K / 36 x (+0.29 % fan energy) and 1 K / 72 x (+0.25 %, mean per hour
  +0.16 %, all regimes as direct). Chosen: T_L 1 K, x 72 points; 209,304 points, build about 80 min.

**2026-12-08 (2)**
- New `me_table.py`: table mode of the year evaluation (section "Table mode"): required Merkel number and outlet air on
  a grid, built once (about 35 min), interpolated; `evaluate.control_point_table`, `evaluate.year(method='table')`,
  result rows with the column `source`. Direct year 62 min -> table 39 s, fan energy +0.38 %, evaporation +0.001 %.
- `evaluate.control_point` and the table mode share `_result_row`.
- Tests: table nodes and interpolation, table point against the direct point, fallback to direct, method check.

**2026-12-08**
- `costs.py` rebuilt on the annuity method of VDI 2067 Blatt 1 (section "Cost model"): four cost groups,
  replacements and residual value per component (Table A3: tower as Rückkühlwerk, pump), price-dynamic factors
  (q 1.07, r after the worked example), other costs 1.5 % (Towler). Investment of the tower after Kintner-Meyer &
  Emery (via Rubio-Castro Eq. 39), Towler `plant` kept as a check, `components` removed. Pump price open.
- `year_report.py`: sheet 'Kosten' rebuilt (VDI groups as formulas); Info texts updated.
- Towler `plant` removed from `costs.py` and the sheet (only a hand check in the docs).
- Tests: VDI factors (worked example), replacements and residual value, investment, static limit, Excel sheet.

**2026-12-04**
- New `costs.py`: cost model after Towler & Sinnott 2022 (section "Cost model"): Table 7.2 items in two variants
  (`components` / `plant`), Hand factors, CEPCI 882.6 and location factor, ACCR, electricity, water, maintenance,
  TAC (`annual_cost`). Decisions a-e, g of 2026-12-04; f and the interest rate open.
- `year_report.py`: sheet 'Kosten' (formulas) when a tower is passed (`report(..., tower=...)`); Info texts
  'Investition' and 'Jahreskosten'; Info text 'Lüfter' corrected to A_F = 0.5 A_fr.
- `evaluate.py`: prints the annual cost after a year run and passes the tower to the report.
- Tests: ACCR against Table 9.3, conversion factor, range warning, CAPEX of both variants, TAC sum, Excel sheet.

**2026-12-02 (2)**
- The freeze flag is called "Stunden mit Frost-Umgebung" (hours with ambient below 0 °C; the water itself stays at or
  above 24.66 °C with the 25 °C target), docs and German labels of `year_report` (Excel, monthly table).

**2026-12-02**
- Decision D checked: fan heat +0.206 K air, +0.032 K water outlet at the design hour; neglect justified.
- Outlet of the tower confirmed open.

**2026-12-01 (2)**
- Year run with `geometry.py` and pump power (section "Full year"): fan 410.4 kWh, pump 525.4 kWh.

**2026-12-01**
- New `geometry.py` (`TowerGeometry`): A_F = 0.5 A_fr (Monroe 1979), d_F, H_3 = d_F + 0.1 m, A_plenum = B H_3;
  `hand_design` uses it (A_F_RATIO removed); FlowPath.H_3 only a fallback; 2 tests, 1 adapted (75 in total).
  Section "Geometry".

**2026-11-29 (2)**
- Pump power: `evaluate.pump_head`, `evaluate.pump_power`, constants G, RHO_W, DP_NOZZLE, ETA_PUMP; `control_point`
  fills P_pump; `FlowPath.H_3` = 0.5 m (preliminary); `year_report`: monthly E_pump_kWh, Excel info; 1 test, 2
  tests adapted (73 in total). Section "Pump power".

**2026-11-29**
- `water_balance.annual_summary` always recomputes the water columns with its KF and drift fraction (before, columns
  already in the rows were used and the arguments only reported -- a trap for sensitivity studies); 1 test (72).

**2026-11-27 (2)**
- `water_balance.WASTEWATER_EUR_PER_M3` 0 -> 2.02 EUR/m^3 (Munich, on the blowdown, Zwischenzähler deduction § 7
  EAS); docstring, Excel info and docs updated.

**2026-11-27**
- `water_balance.EC_TO_TDS` 0.5 -> 0.7 (Kölle 2017, Sec. 3.10.2, after Sontheimer et al. 1980): KF 3.07 -> 2.19,
  make-up 775 -> 961 m^3/a per module; docstring, test, Excel info and docs updated.

**2026-11-25 (2)**
- New `water_balance.py`: drift, blowdown, make-up, wastewater, water cost (section "Water balance"); KF = 850/277 (factor 0.5, replaced 2026-11-27),
  drift 0.02 %, wastewater fee 0 for now.
- `evaluate.control_point`: new column `m_dot_c`; `evaluate.__main__` prints the water balance.
- `year_report.py`: water columns in the monthly table, panel (b) as make-up water, Excel cost column with price inputs.
- 3 tests (71 in total).

**2026-11-25**
- New `year_report.py`: monthly table and figure of a year run, called by `evaluate.py`; test (68 in total).
- `year_report.py`: Excel export (`write_excel`); `openpyxl` added to requirements.txt.
- Full-year results documented (section "Full year").

**2026-11-24 (3)**
- `evaluate.py` building block 5: `year`, `annual_summary`, `__main__` (year run with stride, CSV in output/);
  `hand_design.design_tower`; 3 tests (67 in total).

**2026-11-24 (2)**
- `evaluate.py` building block 4: `control_point`, `Tower.path`; constants TARGET_TOL, N_INTERVALS_OPERATION = 10,
  XTOL_AIR_REL; 6 tests (64 in total). Pump power left open (NaN).

**2026-11-24**
- `pressure_drop.air_state`: mist of supersaturated air neglected in mass flow and density (m_av = m_L (1 + Y_sat),
  rho = rho_av(T_L, Y_sat)), as in Kloppers App. I, pp. I.6-I.7; test `test_air_state_mist_neglected` (58 tests).

**2026-11-22**
- Hand design and design point recomputed with CoolProp (`hand_design.py`): agrees in the fourth digit.
- `evaluate.py`: `Tower`, building block 2 (`air_flow_for_target`) and 3 (`rate`, `T_W_o_limit`); decisions A-D on
  operation; 7 tests (57 in total).

**2026-11-20**
- Design point Munich after VDI N4 6.1 (real hour 2026-08-28 10 UTC) and first hand design at 3 m/s (sections above).
- Decisions: film fill only, Poppe only (no Merkel fill data, no Merkel-Merkel sizing), air velocity 3 m/s (VDI N4
  3.1.5); literature search on further fill data documented ("Data situation").
- `pressure_drop.K_fill`: mean mass velocity written as (G_av,i + G_av,o)/2 (same value).
- New `hand_design.py`: design point (VDI 10-day rule) and hand design with CoolProp.

**2026-11-18**
- New `pressure_drop.py`: loss coefficients of all components (table above), conversion (D.5), total pressure drop
  (VDI Gl. 40/41), fan power.
- `moist_air.py`: density and viscosity of humid air after Kröger App. A (`rho_av`, `mu_a`, `mu_v`, `mu_av`).
- Tests against Kloppers App. J and against the 54 measured loss coefficients.

**2026-11-17**
- `poppe.py`: supersaturated branch (Kröger Eqs. 4.2.33-4.2.36); new `saturation_function` and `air_state`;
  `derivatives` and `integrate` take `p` and `Y_sat_L_fn`; switching in every RK stage; air temperature and
  supersaturation flag per level from `air_state`; warning "supersaturated branch not implemented" removed.
- `moist_air.py`: new `T_L_from_h_L_ss` (temperature of supersaturated air, brentq, lower bound = temperature from
  the unsaturated formula) and `Y_inlet_wb` (humidity from the wet bulb, CoolProp).
- New `fill_evaluation.py` and `data/kloppers2003_film_fill.csv` (Kloppers App. T).
- Tests: level-1 test replaced by the full App. G procedure (helper `kloppers_integrate`); new tests for the
  supersaturated state and stage (2,1), convergence against Kloppers' procedure, continuity of the switch, inversion
  T_L(h_L_ss), Munich winter case with CoolProp, the 54 fill tests.

## Open points

- [x] Design ambient: VDI 10-day rule, real hour 2026-08-28 10 UTC -- 2026-11-20, confirmed with CoolProp 2026-11-22
- [x] Repeat the hand design with CoolProp (`hand_design.py`) -- 2026-11-22
- [ ] Clarify with the supervisor: air velocity as a design variable (2.5-3.5 m/s, VDI N4 3.1.5) and whether
  extrapolation of the fill correlation is allowed
- [x] `evaluate.py`: building block 4 (control_point) -- 2026-11-24
- [x] `evaluate.py`: building block 5 (year loop, annual summary) -- 2026-11-24
- [x] Run the full year with CoolProp and check the results -- 2026-11-24
- [x] Pump power (section "Pump power") -- 2026-11-29
- [x] Geometry: fan, air inlet height, plenum (`geometry.py`) -- 2026-12-01
- [x] Repeat the year run with the new geometry -- 2026-12-01
- [ ] Optimise A_F/A_fr (0.5 ... pi/4) in `design.py` (Monroe: evaluated horsepower decides for wet towers)
- [ ] Pipe friction in riser and water distribution (neglected for now)
- [ ] Frost operation (decision C): how is frost handled in practice?
- [x] Fan heating of the air (decision D): neglected, +0.032 K at the design hour -- 2026-12-02
- [x] Equations for supersaturated air (Kröger 2004, Eqs. 4.2.18, 4.2.33-4.2.36; Kloppers App. B) -- 2026-11-17
- [x] Outlet of the tower open (no outlet shell) -- confirmed 2026-12-02
- [x] Fit of the fill correlation to the 54 re-evaluated tests (`fill.py`), without temperature term
- [x] Loss coefficient of the fill: Kloppers T.4 (K_P only 0.3 % below K_M) -- 2026-11-18
- [x] Cost model of the tower (`costs.py`, Towler 2022) -- 2026-12-04; rebuilt on VDI 2067 Bl. 1 -- 2026-12-08
- [x] Supervisor (2026-12-08): larger plants with size sensitivity (500 kW case), realistic interest, air velocity
  as design variable, insurance/taxes and maintenance for all systems
- [ ] Pump price (investment and installation)
- [x] Table mode for fast year runs (`me_table.py`) -- 2026-12-08
- [ ] design.py: grid L_fi 0.6 / 0.9 / 1.2 m, v in 0.25 m/s steps inside the fill range, A_F/A_fr = 0.5; objective A_N
- [ ] Size sensitivity of CAPEX and OPEX, 50 kW ... 5 MW (500 kW reference); cells up to about 4 m fan diameter,
  Kintner-Meyer fixed part per cell
- [ ] Sensitivity on the interest factor q
- [ ] Check CEPCI 1995 = 381.1 in a primary source
- [ ] The same cost items for the predecessor's dry and hybrid cooler (maintenance 3 %, Towler investment)
- [x] Wastewater fee: 2.02 EUR/m^3 on the blowdown (variant b, deduction § 7 EAS) -- 2026-11-27
- [ ] Fair water comparison with the hybrid cooler: same fee rule for the pad water (predecessor: fee 0;
  evaporated pad water deducted like here?), bleed-off of the pad (ASHRAE Ch. 41)
- [x] Drift fraction (Perry's Eq. 12-20) and cycles of concentration (VDI N4 Gl. 50, SWM analysis) -- 2026-11-25;
  conversion factor EC -> residue on evaporation 0.7 (Kölle 2017) -- 2026-11-27

## Sources

Kloppers & Kröger 2005 (IJHMT 48, 765-777; J. Eng. Gas Turbines Power 127, 1-7); Kloppers, dissertation, Stellenbosch
2003; VDI-Wärmeatlas 2019, N4 (Erens, Reuter); Perry's Chemical Engineers' Handbook 2019, Sec. 12; Hensley, Cooling Tower Fundamentals (SPX); SWM
Trinkwasseranalyse München; Kölle, Wasseranalysen - richtig beurteilt, 4th ed., Wiley-VCH 2017 (citing Sontheimer
et al. 1980); Standard Methods 2510 (APHA), cited after US EPA, 5.9 Conductivity; Bergemann 2005 (Wassergütestelle
Elbe); Nitsche, Nitsche-Planungs-Atlas, Springer Vieweg 2020; Thacker, Design of medium pressure nozzles for cooling
towers, M.Eng. thesis Stellenbosch 1997; Viljoen, Evaluation and performance prediction of cooling tower spray zones,
M.Sc. thesis Stellenbosch 2006; Towler & Sinnott, Chemical Engineering Design, 3rd ed. 2022; Chemical Engineering
Plant Cost Index (August 2026); VDI 2067 Blatt 1 (Wirtschaftlichkeit gebäudetechnischer Anlagen), Annex A,
Table A3; Kintner-Meyer & Emery, Cost-optimal design for cooling towers, ASHRAE J. 37(4), 1995 (cited after
Rubio-Castro et al. 2011); Deutsche Bundesbank, Lange Zeitreihen, Wechselkurse (2026); Berg, Lane & Larson,
Water Use and Related Costs with Cooling Towers, ISWS Circular 86, 1963; Monroe, Improving Cooling Tower Fan System Efficiencies,
Combustion 50(11), 1979; ASHRAE Handbook 2020, HVAC Systems and Equipment, Ch. 40; Landeshauptstadt München, Münchner Stadtentwässerung: FAQ Schmutzwassergebühr, Entwässerungsabgabensatzung (EAS)
§ 7, Merkblatt Mobile Standrohre (Stand 11/2025); Rubio-Castro et al.
2011 (Appl. Therm. Eng. 31, 3615-3628); Picardo & Variyar 2012 (Energy Convers. Manag. 57, 167-172); Kröger 2004; Vitkovic 2017 (MCM'17, HTFF 136);
Dvořák & Nožička 2014 (EPJ Web Conf. 67); Reuter & Kröger 2009 (R&D J. SAIMechE 25); Ruiz et al. 2022 (Appl. Therm.
Eng. 206, 118065).
