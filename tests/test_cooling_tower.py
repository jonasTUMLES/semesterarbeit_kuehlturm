"""
test_cooling_tower.py -- validation of the cooling-tower package.

moist_air.py (this file, now):
  - Kröger's property equations against the worked example of Kloppers' dissertation, App. G (Poppe analysis of an
    expanded metal fill; inputs p = 101712.27 Pa, T_ai = 9.7 °C, T_wo = 27.77 °C, T_wi = 39.67 °C):
    specific heats, vapour pressure, Y_sat_W, h_D, h_L_sat_W, Lewis factor at the first two Runge-Kutta steps (pp. G.2-G.5),
    and the inlet enthalpy i_mai = 25291.87496 J/kg for the given w_i = 0.00616336 (p. G.1)
  - internal consistency (inversion T_L(h_L, Y), limit of the Lewis factor, the water-side table)
  - CoolProp against Kröger (Y_sat_W, h_L): shows the size of the difference between the two
    property sets and that both use the same enthalpy reference (0 °C)

poppe.py:
  - Kloppers' dissertation, App. G (same inputs, 2 intervals, w_o = 0.02226 as given there), pp. G.2-G.12:
    interval 1 unsaturated, interval 2 supersaturated. Kloppers decides the regime at the interval START and keeps the
    saturation humidity w_sa of the start for all four Runge-Kutta stages of the interval. The helper
    kloppers_integrate() repeats exactly this procedure with poppe.derivatives -> his increments j, k, l of every
    stage and the end state (w_o = 0.02226, i_ss = 75378 J/kg, T_ao = 297.85 K, Me_P = 0.7341) are reproduced, which
    checks the unsaturated AND the supersaturated equations.
  - poppe.integrate itself decides the regime and Y_sat_L in EVERY stage. Kloppers' procedure is only of first order
    in the interval size (frozen w_sa) and converges to the same solution for many intervals
  - switching is continuous at saturation; inversion T_L(h_L_ss)
  - numerics: convergence of RK4 with the number of intervals, interval size option, mass and energy balance,
    error for too little air

Planned (poppe.py):
  - limiting case: Poppe with Le_f = 1 and no evaporation loss (poppe.py validation switches) reproduces
    Perry's Handbook, Example 12-10 (41 -> 29.4 °C, wet bulb 25 °C, L/G = 1.2): KaV/L = 2.32 (p. 12-16)
  - the predecessor's tests (tests/test_solvers_golden.py etc.) must keep passing unchanged
"""

import math
import warnings

import numpy as np
import pytest

from cooling_tower import moist_air as ma
from cooling_tower import poppe as pp

# --- Kloppers, dissertation (Stellenbosch 2003), App. G ---------------------------------------------------------
P_G = 101712.3              # atmospheric pressure [Pa] (p. G.1: 101712.27; p. G.3 uses 101712.3)
T_AI = 9.7                  # air inlet temperature [°C]
T_WO = 27.77                # water outlet = first Runge-Kutta point (level 0) [°C]
T_W12 = 30.745              # second intermediate step, 303.895 K [°C]
W_I = 0.00616336            # inlet humidity ratio [kg/kg dry air] (p. G.1, after Kröger)
I_MAI = 25291.87496         # inlet enthalpy [J/kg dry air] (p. G.1)


# =============================================================================
# Kröger's equations against Kloppers, App. G
# =============================================================================

def test_latent_heat_at_0C():
    # Kröger p. 448: i_fgwo = Delta_h_V0 = 2.5016e6 J/kg (Eq. A.4.5 at 273.15 K)
    assert ma.DELTA_H_V0 == pytest.approx(2.5016e6, rel=1e-4)


@pytest.mark.parametrize("T_W, c_pL, c_pD, c_pW", [
    (T_WO, 1006.567, 1874.385, 4191.744),      # p. G.2/G.3, evaluated at (300.92 + 273.15)/2 = 287.035 K
    (T_W12, 1006.603, 1875.654, 4189.941),     # p. G.5, evaluated at 288.5225 K
])
def test_specific_heats_kloppers(T_W, c_pL, c_pD, c_pW):
    assert ma.specific_heats(T_W) == pytest.approx((c_pL, c_pD, c_pW), abs=0.01)


@pytest.mark.parametrize("T_W, p_D, Y_sat_W", [
    (T_WO, 3729.0, 0.02379),                   # p. G.3
    (T_W12, 4427.4, 0.028454),                 # p. G.5
])
def test_saturation_kloppers(T_W, p_D, Y_sat_W):
    assert ma.p_D_sat_kroeger(T_W) == pytest.approx(p_D, abs=1.0)
    assert ma.Y_sat_W_kroeger(T_W, P_G) == pytest.approx(Y_sat_W, abs=2e-5)


def test_enthalpies_kloppers():
    # p. G.3: i_v(1,1) = 2553650 J/kg, i_masw(1,1) = 88711 J/kg (Kröger notation) -- Kloppers prints w_sw rounded to 0.02379 but
    # computes i_masw with the unrounded value (0.0237927...); with 0.02379 the enthalpy would be 7 J/kg lower
    assert ma.h_D(T_WO) == pytest.approx(2553650.0, abs=5.0)
    assert ma.h_L_sat_W(T_WO, ma.Y_sat_W_kroeger(T_WO, P_G)) == pytest.approx(88711.0, abs=1.0)


def test_lewis_factor_kloppers():
    # p. G.3: Le_f(1,1) = 0.9205 (Kloppers writes 0.865^0.667, the VDI 0.865^(2/3): 0.92048 vs. 0.92052)
    assert ma.Le_f(0.02379, W_I) == pytest.approx(0.9205, abs=1e-4)


def test_inlet_enthalpy_kloppers():
    # p. G.1: inlet state given (after Kröger) as w_i = 0.00616336 and i_mai = 25291.87496 J/kg at T_ai = 9.7 °C
    assert ma.h_L(T_AI, W_I) == pytest.approx(I_MAI, abs=0.1)


# =============================================================================
# Internal consistency
# =============================================================================

@pytest.mark.parametrize("T_L, Y", [(-5.0, 0.002), (9.7, W_I), (25.0, 0.015), (37.0, 0.04)])
def test_inversion_T_L(T_L, Y):
    assert ma.T_L_from_h_L(ma.h_L(T_L, Y), Y) == pytest.approx(T_L, abs=1e-5)


def test_lewis_factor_limit():
    # (a - 1)/ln(a) -> 1 for Y -> Y_sat_W: no division by zero, value 0.865^(2/3)
    assert ma.Le_f(0.02, 0.02) == pytest.approx(0.865**(2 / 3))
    assert ma.Le_f(0.02, 0.02 - 1e-10) == pytest.approx(0.865**(2 / 3), rel=1e-6)


def test_supersaturated_enthalpy_reduces_to_saturated():
    # Kröger Eq. (4.2.18) with Y = Y_sat_L (no mist) equals h_L (Eq. 4.2.4) at saturation
    assert ma.h_L_ss(20.0, 0.015, 0.015) == pytest.approx(ma.h_L(20.0, 0.015), abs=1e-6)


def test_water_side_table_matches_scalar_functions():
    T_grid = np.linspace(T_WO, 39.67, 5)
    tab = ma.water_side_table(T_grid, P_G, saturation='kroeger')
    for i, T in enumerate(T_grid):
        Y_sat_W = ma.Y_sat_W_kroeger(T, P_G)
        assert tab.Y_sat_W[i] == pytest.approx(Y_sat_W)
        assert tab.h_D[i] == pytest.approx(ma.h_D(T))
        assert tab.h_L_sat_W[i] == pytest.approx(ma.h_L_sat_W(T, Y_sat_W))
        assert (tab.c_pL[i], tab.c_pD[i], tab.c_pW[i]) == pytest.approx(ma.specific_heats(T))
    with pytest.raises(ValueError):
        ma.water_side_table(T_grid, P_G, saturation='other')


def test_range_warning_below_0C():
    with pytest.warns(UserWarning, match="outside the range"):
        ma.p_D_sat_kroeger(-5.0)


# =============================================================================
# CoolProp against Kröger -- size of the difference, common enthalpy reference
# =============================================================================

P_MUC = 95500.0             # Munich station pressure, about 955 hPa


@pytest.mark.parametrize("T_W", [10.0, 25.0, 40.0])
def test_Y_sat_W_coolprop_vs_kroeger(T_W):
    # both include the non-ideal (enhancement) effect; expected agreement within a few per mille
    assert ma.Y_sat_W_coolprop(T_W, P_MUC) == pytest.approx(ma.Y_sat_W_kroeger(T_W, P_MUC), rel=5e-3)


@pytest.mark.parametrize("T, Y", [(10.0, 0.005), (25.0, 0.012), (37.0, 0.03)])
def test_h_L_coolprop_vs_kroeger(T, Y):
    # CoolProp 'Hda' = enthalpy per kg dry air (real humid air, ASHRAE reference). Agreement here confirms that
    # Kröger's formulas and CoolProp share the reference 0 °C (dry air, liquid water); an offset would show up
    # as an absolute difference of the order of kJ/kg.
    import CoolProp.CoolProp as CP
    h_cp = CP.HAPropsSI('Hda', 'T', T + 273.15, 'P', P_MUC, 'W', Y)
    assert ma.h_L(T, Y) == pytest.approx(h_cp, abs=200.0)


def test_Y_sat_L_below_0C_runs():
    # CoolProp also covers air below 0 °C (inlet of cold hours); the value against a table is still to be checked
    Y = ma.Y_sat_L(-10.0, P_MUC)
    assert 0.0 < Y < 0.003


# =============================================================================
# poppe.py -- Kloppers, dissertation, App. G (unsaturated interval 1, supersaturated interval 2)
# =============================================================================

P_G1 = 101712.27            # p. G.1
T_WI = 39.67                # water inlet [°C] (312.82 K)
M_W_I = 3.999               # water inlet flow [kg/s]
M_L = 4.134                 # dry air flow [kg/s]
W_O = 0.02226               # outlet humidity ratio used in Kloppers' mass balance (converged value, p. G.2)
SAT_K = ma.Y_sat_W_kroeger  # Kröger's saturation formula, also at the air temperature (Kloppers uses A.2.1/A.3.5)


@pytest.fixture
def kloppers_table():
    return ma.water_side_table(pp.water_grid(T_WI, T_WO, 2), P_G1, saturation='kroeger')


def kloppers_integrate(tab, monkeypatch):
    """Kloppers' procedure (App. G): the regime (unsaturated / supersaturated) and the saturation humidity w_sa are
    determined at the START of each interval and kept for its four Runge-Kutta stages (p. G.9: w_sa(2,1) = w_sa(1);
    p. G.11: 'by proceeding along the same lines'). Returns the levels (Y, h, Me) and the stage increments."""
    n = (len(tab.T_W) - 1) // 2
    out = [np.array((W_I, I_MAI, 0.0))]
    stages = []
    air_state = pp.air_state
    for k in range(n):
        i0, im, i1 = 2 * k, 2 * k + 1, 2 * k + 2
        dT = tab.T_W[i1] - tab.T_W[i0]
        Y, h = out[-1][0], out[-1][1]
        state = air_state(h, Y, P_G1, SAT_K)
        monkeypatch.setattr(pp, 'air_state', lambda *_, s=state: s)      # freeze regime and w_sa
        args = (tab, M_W_I, M_L, W_O, P_G1, SAT_K)
        s1 = np.array(pp.derivatives(Y, h, i0, *args))
        s2 = np.array(pp.derivatives(Y + 0.5 * dT * s1[0], h + 0.5 * dT * s1[1], im, *args))
        s3 = np.array(pp.derivatives(Y + 0.5 * dT * s2[0], h + 0.5 * dT * s2[1], im, *args))
        s4 = np.array(pp.derivatives(Y + dT * s3[0], h + dT * s3[1], i1, *args))
        monkeypatch.setattr(pp, 'air_state', air_state)
        stages.append([dT * s for s in (s1, s2, s3, s4)])
        out.append(out[-1] + dT / 6.0 * (s1 + 2.0 * s2 + 2.0 * s3 + s4))
    return np.array(out), stages


def test_rk4_first_step_kloppers(kloppers_table):
    # p. G.3/G.4: increments of step (1,1) = Delta T_W (5.95 K) times the derivative: j = 0.006982, k = 24537.63,
    # l = 0.41635
    d = pp.derivatives(W_I, I_MAI, 0, kloppers_table, M_W_I, M_L, W_O, P_G1, SAT_K)
    dT = kloppers_table.T_W[2] - kloppers_table.T_W[0]
    assert dT == pytest.approx(5.95)
    assert dT * d[0] == pytest.approx(0.006982, abs=1e-6)
    assert dT * d[1] == pytest.approx(24537.63, abs=0.2)
    assert dT * d[2] == pytest.approx(0.41635, abs=1e-5)


def test_supersaturated_state_level_1_kloppers():
    # p. G.8: at level 1 (w = 0.0133338, i = 50019.67 J/kg) the air is supersaturated, T_a = 290.8448 K,
    # w_sa = 0.012689; p. G.10: Le_f = 0.9229 (printed with 0.662 instead of 0.622 -- misprint, value is with 0.622)
    T_L, Y_sat_L, supersat = pp.air_state(50019.67, 0.0133338, P_G1, SAT_K)
    assert supersat
    assert T_L == pytest.approx(290.8448 - 273.15, abs=1e-3)
    assert Y_sat_L == pytest.approx(0.012689, abs=1e-6)
    assert ma.Le_f_supersat(SAT_K(33.72, P_G1), Y_sat_L) == pytest.approx(0.9229, abs=1e-4)


def test_supersaturated_step_2_1_kloppers(kloppers_table):
    # pp. G.10/G.11: first stage of interval 2 (T_W = 306.87 K, supersaturated): j = 0.007599, k = 24957, l = 0.3731
    # (in k Kloppers prints m_w/m_a = 0.9548 once, the value used is 0.9584)
    d = pp.derivatives(0.0133338, 50019.67, 2, kloppers_table, M_W_I, M_L, W_O, P_G1, SAT_K)
    assert 5.95 * d[0] == pytest.approx(0.007599, abs=1e-6)
    assert 5.95 * d[1] == pytest.approx(24957.0, abs=1.0)
    assert 5.95 * d[2] == pytest.approx(0.3731, abs=1e-4)


def test_kloppers_procedure_app_g(kloppers_table, monkeypatch):
    levels, stages = kloppers_integrate(kloppers_table, monkeypatch)
    # level 1 (p. G.6): w = 0.0133338, i_ma = 50019.67 (Kloppers reuses i_v(1,1) in step (1,2): 0.1 J/kg), Me = 0.3984
    assert levels[1][0] == pytest.approx(0.0133338, abs=2e-7)
    assert levels[1][1] == pytest.approx(50019.67, abs=0.3)
    assert levels[1][2] == pytest.approx(0.3984, abs=1e-4)
    # interval 2, stages (2,2)-(2,4) (p. G.11; l(2,3) printed 0.03364, used 0.3364)
    j = [s[0] for s in stages[1]]
    k = [s[1] for s in stages[1]]
    l = [s[2] for s in stages[1]]
    assert j[1:] == pytest.approx([0.008957, 0.008973, 0.010124], abs=2e-6)
    assert k[1:] == pytest.approx([25346.0, 25365.0, 25771.0], abs=1.0)
    assert l[1:] == pytest.approx([0.33598, 0.3364, 0.2965], abs=1e-4)
    # level 2 = fill outlet (p. G.11/G.12): w_o = 0.02226, i_ss = 75378 J/kg, Me_P = 0.7341, T_ao = 297.8508 K
    assert levels[2][0] == pytest.approx(0.02226, abs=1e-5)
    assert levels[2][1] == pytest.approx(75378.0, abs=1.0)
    assert levels[2][2] == pytest.approx(0.7341, abs=1e-4)
    T_L, _, supersat = pp.air_state(levels[2][1], levels[2][0], P_G1, SAT_K)
    assert supersat
    assert T_L == pytest.approx(297.8508 - 273.15, abs=5e-3)


def test_stage_switching_vs_kloppers_procedure(monkeypatch):
    # Kloppers' frozen w_sa is first order in the interval size; for many intervals it approaches the solution of
    # poppe.integrate (regime and Y_sat_L in every stage), which is already converged with 2 intervals
    tab_fine = ma.water_side_table(pp.water_grid(T_WI, T_WO, 160), P_G1, saturation='kroeger')
    levels, _ = kloppers_integrate(tab_fine, monkeypatch)
    tab = ma.water_side_table(pp.water_grid(T_WI, T_WO, 5), P_G1, saturation='kroeger')
    Y, h, Me = pp.integrate(tab, W_I, I_MAI, M_W_I, M_L, W_O, P_G1, SAT_K)
    assert levels[-1][0] == pytest.approx(Y[-1], rel=2e-3)
    assert levels[-1][2] == pytest.approx(Me[-1], rel=2e-4)


def test_switch_is_continuous(kloppers_table):
    # at exactly saturated air (no mist) both sets of equations coincide: 1 J/kg above and below the saturated
    # enthalpy give practically the same derivatives
    Y = SAT_K(15.0, P_G1)
    h_sat = ma.h_L(15.0, Y)
    args = (kloppers_table, M_W_I, M_L, W_O, P_G1, SAT_K)
    assert not pp.air_state(h_sat + 1.0, Y, P_G1, SAT_K)[2]
    assert pp.air_state(h_sat - 1.0, Y, P_G1, SAT_K)[2]
    d_unsat = pp.derivatives(Y, h_sat + 1.0, 2, *args)
    d_ss = pp.derivatives(Y, h_sat - 1.0, 2, *args)
    assert d_ss == pytest.approx(d_unsat, rel=1e-3)


@pytest.mark.parametrize("T_L, Y", [(17.69, 0.0133338), (24.70, 0.02226), (12.0, 0.0100)])
def test_inversion_T_L_supersaturated(T_L, Y):
    h = ma.h_L_ss(T_L, Y, SAT_K(T_L, P_G1))
    assert ma.T_L_from_h_L_ss(h, Y, P_G1, SAT_K) == pytest.approx(T_L, abs=1e-5)


def test_design_kloppers():
    # full design with outer iteration: supersaturated from level 1, no warning; Me close to Kloppers' 0.7341
    # (his value carries the error of the frozen w_sa, see above)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = pp.design(T_WI, T_WO, M_W_I, M_L, T_AI, W_I, P_G1, n_intervals=2, saturation='kroeger')
        r20 = pp.design(T_WI, T_WO, M_W_I, M_L, T_AI, W_I, P_G1, n_intervals=20, saturation='kroeger')
    assert r.supersaturated
    assert list(r.supersat_profile) == [False, True, True]
    assert r.Me == pytest.approx(0.7341, rel=0.005)
    assert r.Me == pytest.approx(r20.Me, rel=1e-4)
    assert r.Y_o == pytest.approx(r20.Y_o, rel=1e-3)


# =============================================================================
# poppe.py -- numerics and balances
# =============================================================================

def _design(**kw):
    args = dict(T_W_i=37.0, T_W_o=25.0, m_dot_W_i=10.0, m_dot_L=10.0, T_L_i=30.0, Y_i=0.012, p=P_MUC,
                saturation='kroeger')
    args.update(kw)
    return pp.design(**args)


def test_design_unsaturated_summer_case():
    # 37 -> 25 °C, warm humid air, L/G = 1: unsaturated throughout, no warning
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = _design()
    assert not r.supersaturated
    assert r.Y[0] == pytest.approx(0.012)
    assert r.Y_o == pytest.approx(r.Y[-1], abs=1e-9)               # outer iteration converged
    assert np.all(np.diff(r.Y) > 0) and np.all(np.diff(r.Me_profile) > 0)


def test_rk4_convergence():
    # RK4: the result hardly changes with the number of intervals
    assert _design(n_intervals=5).Me == pytest.approx(_design(n_intervals=80).Me, rel=1e-5)


def test_interval_size_option():
    assert pp.n_intervals_for(T_WI, T_WO, dT_interval=1.0) == 12      # 11.9 K -> 12 intervals of 0.99 K
    assert pp.n_intervals_for(37.0, 25.0, dT_interval=0.5) == 24      # exactly divisible, no extra interval
    assert _design(dT_interval=0.5).n_intervals == 24


def test_mass_and_energy_balance():
    r = _design()
    assert r.m_dot_W_o == pytest.approx(10.0 - r.m_dot_ev)            # Gl. (24) at the bottom
    # energy: the equations balance m_L dh_L = m_W c_pW dT_W + c_pW T_W dm_W (Kröger Eqs. 4.2.25/4.2.26) with c_pW at
    # each point. Since c_pW T is not the exact water enthalpy (c_pW depends on T), the integral differs from
    # m_W_i c_pW T_W_i - m_W_o c_pW T_W_o by integral m_W T_W dc_pW (about 0.4 % here). With this term subtracted the
    # balance must close up to the RK4 and trapezoid error.
    cp = np.array([ma.specific_heats(float(T))[2] for T in r.T_W])
    Q_air = 10.0 * (r.h_L_o - r.h_L[0])
    Q_water = r.m_dot_W[-1] * cp[-1] * r.T_W[-1] - r.m_dot_W[0] * cp[0] * r.T_W[0]
    Q_dcp = np.trapezoid(r.m_dot_W * r.T_W, cp)
    assert Q_air == pytest.approx(Q_water - Q_dcp, rel=1e-6)


def test_too_little_air_raises():
    with pytest.raises(pp.PoppeError, match="too little air"):
        _design(m_dot_L=3.0)


def test_design_winter_coolprop():
    # Munich winter with CoolProp (operation): air below 0 °C, supersaturated almost through the whole fill (mist,
    # plume); the run must work without warnings and give a plausible outlet state
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        r = pp.design(37.0, 25.0, 10.0, 10.0, -5.0, 0.0022, P_MUC)
    assert r.supersaturated
    assert r.Me > 0.0
    assert -5.0 < r.T_L_o < 37.0
    assert 0.0022 < r.Y_o < ma.Y_sat_W_coolprop(37.0, P_MUC)


# =============================================================================
# fill_evaluation.py -- Kloppers' 54 film fill tests (App. T) evaluated with poppe.design and CoolProp
# =============================================================================

def test_fill_tests_kloppers_coolprop():
    # Me per metre against Kloppers' Poppe evaluation (Tables T.2/T.6/T.10). With CoolProp: on average -0.13 %
    # (systematic, property model), at most 0.33 %; air outlet temperature at most 0.04 K from Kloppers' T_ao_P.
    # (With Kröger's property equations instead of CoolProp: +0.09 % on average, at most 0.9 %, checked separately.)
    # All tests are supersaturated at the outlet.
    from cooling_tower import fill_evaluation as fe
    out = fe.evaluate_tests(n_intervals=10)
    assert len(out) == 54
    assert out['supersat_calc'].all()
    assert out['dMe_rel'].abs().mean() < 0.003
    assert out['dMe_rel'].abs().max() < 0.005
    assert out['dT_ao_P'].abs().max() < 0.06


# =============================================================================
# fill.py -- Poppe correlation of the film fill
# =============================================================================

def _kloppers_poppe_fit():
    # fit to Kloppers' own Poppe values (Tables T.2/T.6/T.10) -- needs no CoolProp
    from cooling_tower import fill, fill_evaluation as fe
    return fill.fit_correlation(fe.load_tests(), y='Me_P', name='Kloppers Me_P')


def test_fill_fit_kloppers_values():
    corr, stats = _kloppers_poppe_fit()
    assert stats.n == 54
    assert stats.R2 > 0.98
    assert stats.rms_rel < 0.05
    assert corr.G_W_range == pytest.approx((2.687, 6.831))
    assert corr.L_fi_range == pytest.approx((0.6, 1.2))


def test_fill_height_is_inverse_of_Me():
    corr, _ = _kloppers_poppe_fit()
    for G_W, G_L, L_fi in [(3.0, 2.5, 0.8), (5.5, 3.5, 1.1)]:
        assert corr.fill_height(corr.Me(G_W, G_L, L_fi), G_W, G_L) == pytest.approx(L_fi, rel=1e-12)


def test_fill_range_warning():
    corr, _ = _kloppers_poppe_fit()
    with pytest.warns(UserWarning, match="extrapolation"):
        corr.Me_per_m(8.0, 2.5, 0.9)


def test_fill_correlation_own_evaluation():
    # the correlation used in the design: fitted to the own re-evaluation (CoolProp). Since the own Me differ from
    # Kloppers' Poppe values by only -0.13 % on average, the coefficients must be practically the same
    from cooling_tower import fill
    if not fill.DATA_POPPE.exists():
        pytest.skip("run  python -m cooling_tower.fill_evaluation  to create the data base of the correlation")
    own = fill.film_fill_poppe()
    ref, _ = _kloppers_poppe_fit()
    assert own.c1 == pytest.approx(ref.c1, rel=0.01)
    assert (own.c2, own.c3, own.c4) == pytest.approx((ref.c2, ref.c3, ref.c4), abs=0.01)


# =============================================================================
# pressure_drop.py -- against Kloppers' worked example (App. J = Kröger 2004, Vol. 2, Sec. 8.3, pp. 207-223)
# =============================================================================

# states of the example: 1 below the fill, 5 above the fill, 15 mean (p. 211 and pp. 218-220)
KJ = dict(T1=33.5, w1=0.016569, p1=101325.0, rho1=1.1397, m1=438.4,
          T5=306.7645 - 273.15, w5=0.033922, p5=101170.6, rho5=1.12634, m5=445.8834, mu5=1.84273e-5,
          rho15=1.132982, m15=442.1426, A_fr=144.0, G_w=2.86111, G_a=2.994823)


def test_humid_air_properties_kroeger_example():
    # p. 211 / p. 218: rho_av1 = 1.1397, rho_av5 = 1.12634 kg/m^3 (Kröger A.3.1), mu_av5 = 1.84273e-5 kg/(m s) (A.3.3)
    assert ma.rho_av(KJ['T1'], KJ['w1'], KJ['p1']) == pytest.approx(KJ['rho1'], abs=1e-4)
    assert ma.rho_av(KJ['T5'], KJ['w5'], KJ['p5']) == pytest.approx(KJ['rho5'], abs=1e-4)
    assert ma.mu_a(KJ['T5']) == pytest.approx(1.8779e-5, rel=1e-4)
    assert ma.mu_v(KJ['T5']) == pytest.approx(1.0254e-5, rel=1e-4)
    assert ma.mu_av(KJ['T5'], KJ['w5']) == pytest.approx(KJ['mu5'], rel=1e-4)


def test_conversion_to_fill_kroeger_example():
    # (inputs as printed, rounded -> agreement to about 1e-5)
    # pp. 218-220: K_fsfi = 0.4886764, K_wdfi = 0.5114949, K_upfi = 4.36576 (fan d_F = 8 m), K_spfi = 0.706958
    # (L_sp = 0.5 m), K_defi = 5.0649 (type c), fill with momentum K_fi = 4.487634 from K_fdm = 4.441997
    from cooling_tower import pressure_drop as pd_
    import math
    m, A = (KJ['rho15'], KJ['m15'], KJ['A_fr']), KJ['A_fr']
    assert pd_.refer_to_fill(0.5, KJ['rho1'], KJ['m1'], A, *m) == pytest.approx(0.4886764, abs=1e-5)
    assert pd_.refer_to_fill(0.5, KJ['rho5'], KJ['m5'], A, *m) == pytest.approx(0.5114949, abs=1e-5)
    # fan upstream loss: specified K_up = 0.52 (p. 208); the formula on p. 220 shows 0.5, but 4.36576 is with 0.52
    assert pd_.refer_to_fill(0.52, KJ['rho5'], KJ['m5'], math.pi * 8.0**2 / 4.0, *m) == pytest.approx(4.36576, abs=1e-4)
    K_sp = pd_.K_spray_zone(0.5, KJ['G_w'], KJ['G_a'])
    assert pd_.refer_to_fill(K_sp, KJ['rho5'], KJ['m5'], A, *m) == pytest.approx(0.706958, abs=1e-5)
    K_de = pd_.K_drift_eliminator(KJ['m5'], KJ['mu5'], A)
    assert pd_.refer_to_fill(K_de, KJ['rho5'], KJ['m5'], A, *m) == pytest.approx(5.0649, abs=1e-3)
    assert pd_.K_fill(4.441997, KJ['m1'] / A, KJ['rho1'], KJ['m5'] / A, KJ['rho5']) == pytest.approx(4.487634, abs=1e-5)


def test_fill_loss_coefficient_T4_against_measurements():
    # Kloppers (T.4) against his 54 values K_fdm,P (Tables T.2/T.6/T.10): rms 5.3 %, max 14.7 %
    from cooling_tower import pressure_drop as pd_, fill_evaluation as fe
    d = fe.load_tests()
    K = [pd_.K_fdm1_kloppers(r.G_w, r.G_a, r.L_fi) for r in d.itertuples()]
    rel = np.array(K) / d['K_fdm_P'].to_numpy() - 1.0
    assert np.sqrt(np.mean(rel**2)) < 0.06
    assert np.abs(rel).max() < 0.16
    assert abs(rel.mean()) < 0.01


def test_borda_carnot():
    from cooling_tower import pressure_drop as pd_
    assert pd_.K_expansion(1.0, 3.0) == pytest.approx((2.0 / 3.0)**2)
    assert pd_.K_expansion(2.0, 2.0) == 0.0                     # no expansion (e.g. above the fill)
    with pytest.raises(ValueError):
        pd_.K_expansion(3.0, 1.0)


def _tower_case(**kw):
    # 37 -> 25 °C, L/G = 1, G_W = G_L = 3 kg/(m^2 s), fill 1.2 m, fan area A_fr/3
    from cooling_tower import pressure_drop as pd_
    r = pp.design(37.0, 25.0, 30.0, 30.0, 30.0, 0.012, P_MUC, n_intervals=10, saturation='kroeger')
    path = pd_.FlowPath(A_fr=10.0, A_F=10.0 / 3.0, **kw)
    return pd_, r, pd_.tower_pressure_drop(path, 30.0, 30.0, 1.2, 30.0, 0.012, r.T_L_o, r.Y_o, P_MUC,
                                            saturation='kroeger')


def test_tower_pressure_drop_consistency():
    pd_, r, res = _tower_case()
    assert res.dp == pytest.approx(sum(res.dp_parts.values()))
    assert res.K_total == pytest.approx(sum(res.K.values()))
    # the fan -> plenum loss computed directly at the fan, VDI L1.3 Eq. (7), equals the converted value
    s_i = res.states['i']
    u_F = s_i.m_av / (s_i.rho * 10.0 / 3.0)
    assert res.dp_parts['fan -> plenum'] == pytest.approx((1 - 1 / 3)**2 * s_i.rho * u_F**2 / 2, rel=1e-12)
    # open outlet with the fill cross-section: exit loss close to one dynamic pressure of the fill
    assert res.K['exit'] == pytest.approx(1.0, abs=0.05)
    # plausible magnitudes: fill about 100 Pa at 1.2 m and G = 3 (Kloppers, Table T.9), total some 100-300 Pa
    assert 70.0 < res.dp_parts['fill'] < 140.0
    assert 100.0 < res.dp < 300.0
    assert pd_.fan_power(res) == pytest.approx(res.V_F * res.dp / 0.7)


def test_air_state_mist_neglected():
    # supersaturated air: mist neglected in mass flow and density as in Kloppers App. I (pp. I.6-I.7);
    # unsaturated air: all water is vapour
    from cooling_tower import pressure_drop as pd_
    Y_sat_fn = pp.saturation_function('kroeger')
    T_L, p = 30.0, P_MUC
    Y_sat = Y_sat_fn(T_L, p)
    s = pd_.air_state(10.0, T_L, Y_sat + 0.003, p, Y_sat_fn)
    assert s.m_av == pytest.approx(10.0 * (1.0 + Y_sat), rel=1e-12)
    assert s.rho == pytest.approx(ma.rho_av(T_L, Y_sat, p), rel=1e-12)
    u = pd_.air_state(10.0, T_L, 0.012, p, Y_sat_fn)
    assert u.m_av == pytest.approx(10.0 * 1.012, rel=1e-12)
    assert u.rho == pytest.approx(ma.rho_av(T_L, 0.012, p), rel=1e-12)


def test_tower_pressure_drop_fan_inlet_sensitivity():
    pd_, _, res = _tower_case()
    _, _, res_sharp = _tower_case(zeta_inlet=pd_.ZETA_INLET_SHARP)
    assert res_sharp.K['fan inlet'] == pytest.approx(10.0 * res.K['fan inlet'])
    assert res_sharp.dp > res.dp


# =============================================================================
# evaluate.py -- operation of a designed tower (building blocks 2 and 3)
# =============================================================================

# design hour Munich (2026-08-28 10 UTC, docs/cooling-tower.md) and a tower close to the hand design at 3 m/s
# (sweep row m_W/m_L = 0.85: A_fr = 0.3718 m^2 per kg/s water, fill about 1.18 m, inside the tested range).
# Kröger properties, so the tests need no CoolProp.
AMB_DESIGN = dict(T_L=29.2, Y=0.012767, p=94950.0)
AMB_HOT = dict(T_L=22.8, Y=0.016936, p=95640.0)       # highest wet bulb of the year, 2026-08-01 18 UTC (21.7 °C)
AMB_WINTER = dict(T_L=-15.0, Y=0.0009, p=95500.0)
M_L_DESIGN = 1.0 / 0.85
SAT = dict(saturation='kroeger')


def _design_tower():
    # fill height chosen so that the fill provides exactly the Me the design point requires -> the design point is
    # a root of both problems (air flow for 25 °C, and the rating at the design air flow)
    from cooling_tower import evaluate as ev, fill
    corr = fill.FillCorrelation(1.188165, -0.418096, 0.712917, -0.278129, (2.687, 6.831), (1.181, 4.186),
                                (0.6, 1.2), 'own Poppe fit')
    A_fr = 0.3718
    r = pp.design(37.0, 25.0, 1.0, M_L_DESIGN, AMB_DESIGN['T_L'], AMB_DESIGN['Y'], AMB_DESIGN['p'], **SAT)
    L_fi = corr.fill_height(r.Me, 1.0 / A_fr, M_L_DESIGN / A_fr)
    return ev, ev.Tower(A_fr=A_fr, L_fi=L_fi, m_dot_W=1.0, m_dot_L_design=M_L_DESIGN, fill=corr)


def test_air_flow_for_target_reproduces_design():
    ev, tower = _design_tower()
    m_dot_L, r = ev.air_flow_for_target(tower, 37.0, 25.0, **AMB_DESIGN, m_dot_L_hi=1.2 * M_L_DESIGN, **SAT)
    assert m_dot_L == pytest.approx(M_L_DESIGN, rel=1e-4)
    assert r.Me == pytest.approx(tower.Me_fill(m_dot_L), rel=1e-6)          # required Me = provided Me


def test_rate_reproduces_design():
    ev, tower = _design_tower()
    T_W_o, r = ev.rate(tower, M_L_DESIGN, 37.0, **AMB_DESIGN, **SAT)
    assert T_W_o == pytest.approx(25.0, abs=2e-3)
    assert r.Me == pytest.approx(tower.Me_fill(M_L_DESIGN), rel=1e-3)


def test_rate_is_inverse_of_air_flow_for_target():
    # a cooler hour: the air flow found for 25 °C must give 25 °C back in the rating
    ev, tower = _design_tower()
    amb = dict(T_L=24.0, Y=0.0110, p=95500.0)
    m_dot_L, _ = ev.air_flow_for_target(tower, 37.0, 25.0, **amb, **SAT)
    assert tower.m_dot_L_min < m_dot_L < M_L_DESIGN
    T_W_o, _ = ev.rate(tower, m_dot_L, 37.0, **amb, **SAT)
    assert T_W_o == pytest.approx(25.0, abs=2e-3)


def test_rate_more_air_colder_water():
    ev, tower = _design_tower()
    T = [ev.rate(tower, f * M_L_DESIGN, 37.0, **AMB_DESIGN, **SAT)[0] for f in (0.6, 0.8, 1.0)]
    assert T[0] > T[1] > T[2]
    assert T[2] > ev.T_W_o_limit(**AMB_DESIGN, **SAT)                       # never below the wet-bulb limit


def test_hot_hour_target_missed():
    # wet bulb 21.7 °C > design 20.6 °C: full air flow is not enough, the rating gives the water outlet above 25 °C
    ev, tower = _design_tower()
    with pytest.raises(ev.NotBracketed) as info:
        ev.air_flow_for_target(tower, 37.0, 25.0, **AMB_HOT, **SAT)
    assert info.value.side == 'high'
    T_W_o, _ = ev.rate(tower, M_L_DESIGN, 37.0, **AMB_HOT, **SAT)
    assert 25.0 < T_W_o < 27.0


def test_winter_overcooling():
    # -15 °C: already the smallest air flow (lower end of the tested G_L) cools below 25 °C (decision B: accepted).
    # Only in cold hours: at m_dot_L_min the water-to-air ratio is about 2.3 and the air heats up close to the water
    # temperature at the top -- around -7 °C ambient the smallest air flow just reaches 25 °C (Kröger properties).
    ev, tower = _design_tower()
    assert tower.m_dot_L_min == pytest.approx(1.181 * 0.3718)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')                                     # Kröger range warnings below 0 °C
        with pytest.raises(ev.NotBracketed) as info:
            ev.air_flow_for_target(tower, 37.0, 25.0, **AMB_WINTER, **SAT)
        T_W_o, _ = ev.rate(tower, tower.m_dot_L_min, 37.0, **AMB_WINTER, **SAT)
    assert info.value.side == 'low'
    assert 20.0 < T_W_o < 25.0


def test_T_W_o_limit_close_to_wet_bulb():
    # h''(T*) = h_L,i lies slightly BELOW the wet bulb (20.59 °C at the design hour, Kröger): at the wet bulb the
    # saturated air also holds the enthalpy of the evaporated water, h''(T_wb) = h_L,i + (Y_sat - Y) c_pW T_wb
    ev, _ = _design_tower()
    T_star = ev.T_W_o_limit(**AMB_DESIGN, **SAT)
    assert 20.59 - 0.2 < T_star <= 20.59


# --- building block 4: control_point (one hour) ---

def _design_tower_with_path():
    import dataclasses
    from cooling_tower import pressure_drop as pd_
    ev, tower = _design_tower()
    return ev, dataclasses.replace(tower, path=pd_.FlowPath(A_fr=tower.A_fr, A_F=0.4 * tower.A_fr))


def test_n_intervals_operation_converged():
    # 10 RK4 intervals in operation: Me within 1e-4 (rel.) of 20 intervals, at the design hour and a cold hour
    for args in ((37.0, 25.0, 1.0, M_L_DESIGN, 29.2, 0.012767, 94950.0), (37.0, 24.2, 1.0, 0.44, -15.0, 0.0009, 95500.0)):
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            Me10 = pp.design(*args, n_intervals=10, **SAT).Me
            Me20 = pp.design(*args, n_intervals=20, **SAT).Me
        assert Me10 == pytest.approx(Me20, rel=1e-4)


def test_control_point_needs_flow_path():
    ev, tower = _design_tower()
    with pytest.raises(ValueError):
        ev.control_point(tower, **AMB_DESIGN, **SAT)


def test_control_point_design_hour():
    # the design hour needs the full design air flow and reaches 25 °C; energy balance air side = water side
    ev, tower = _design_tower_with_path()
    row = ev.control_point(tower, **AMB_DESIGN, **SAT)
    assert row['target_met'] and not row['limited'] and not row['freeze']
    assert row['T_c_o'] == pytest.approx(25.0, abs=ev.TARGET_TOL)
    assert row['load'] == pytest.approx(1.0, abs=1e-3)
    assert row['v_fill'] == pytest.approx(3.0, rel=0.02)                  # tower built for about 3 m/s
    assert 100.0 < row['Delta_p_a'] < 250.0 and row['P_fan'] > 0.0
    assert row['P_pump'] == pytest.approx(ev.pump_power(tower))
    # Q = m_L (h_L,o - h_L,i) = water side with evaporation, m_W,i c_pW T_W,i - m_W,o c_pW T_W,o (VDI N4 Gl. 17)
    r = pp.design(37.0, row['T_c_o'], 1.0, row['m_dot_a'], AMB_DESIGN['T_L'], AMB_DESIGN['Y'], AMB_DESIGN['p'],
                  n_intervals=ev.N_INTERVALS_OPERATION, **SAT)
    Q_water = 4180.0 * (1.0 * 37.0 - r.m_dot_W_o * row['T_c_o'])
    assert row['Q_kW'] * 1e3 == pytest.approx(Q_water, rel=5e-3)


def test_control_point_cooler_hour_part_load():
    ev, tower = _design_tower_with_path()
    design = ev.control_point(tower, **AMB_DESIGN, **SAT)
    row = ev.control_point(tower, T_L=24.0, Y=0.0110, p=95500.0, **SAT)
    assert row['regime'] == 'controlled' and row['target_met']
    assert row['T_c_o'] == 25.0
    assert tower.m_dot_L_min < row['m_dot_a'] < tower.m_dot_L_design
    assert row['v_fill'] < design['v_fill'] and row['P_fan'] < design['P_fan']


def test_control_point_hot_hour_limited():
    ev, tower = _design_tower_with_path()
    row = ev.control_point(tower, **AMB_HOT, **SAT)
    assert row['regime'] == 'full_air' and row['limited'] and not row['target_met']
    assert row['load'] == pytest.approx(1.0)
    assert 25.0 < row['T_c_o'] < 27.0


def test_control_point_winter_overcooling_and_frost_flag():
    ev, tower = _design_tower_with_path()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        row = ev.control_point(tower, **AMB_WINTER, **SAT)
    assert row['regime'] == 'min_air' and row['target_met'] and row['freeze']
    assert row['m_dot_a'] == pytest.approx(tower.m_dot_L_min)
    assert 20.0 < row['T_c_o'] < 25.0
    assert row['fill_in_range']


# --- table mode (me_table.py): required Merkel number interpolated ---

AMB_MILD = dict(T_L=24.0, phi=0.6, p=95500.0)


def _small_table(monkeypatch):
    # a small table around AMB_MILD (Kröger properties), axes patched so the build takes about a second
    import numpy as np
    from cooling_tower import me_table as mt
    monkeypatch.setattr(mt, 'T_AXIS', np.array([23.0, 25.0]))
    monkeypatch.setattr(mt, 'PHI_AXIS', np.array([0.55, 0.65]))
    monkeypatch.setattr(mt, 'P_AXIS', np.array([95000.0, 96000.0]))
    monkeypatch.setattr(mt, 'X_AXIS', np.geomspace(0.15, 1.7, 14))
    return mt, mt.build(37.0, 25.0, saturation='kroeger', progress=False)


def test_me_table_nodes_and_interpolation(monkeypatch):
    from cooling_tower import moist_air as ma
    mt, tab = _small_table(monkeypatch)
    x = mt.X_AXIS[8]
    Y = ma.Y_inlet(23.0, 0.55, 95000.0)
    exact = pp.design(37.0, 25.0, 1.0, x, 23.0, Y, 95000.0, saturation='kroeger', n_intervals=mt.N_INTERVALS)
    assert tab.Me_req(23.0, 0.55, 95000.0, x) == pytest.approx(exact.Me, rel=1e-9)         # grid node
    st = tab.state(23.0, 0.55, 95000.0, x)
    assert st['T_L_o'] == pytest.approx(exact.T_L_o) and st['m_ev'] == pytest.approx(exact.m_dot_ev)
    Y = ma.Y_inlet(**{'T_L': 24.0, 'phi': 0.6, 'p': 95500.0})
    x = 0.9
    exact = pp.design(37.0, 25.0, 1.0, x, 24.0, Y, 95500.0, saturation='kroeger', n_intervals=mt.N_INTERVALS)
    assert tab.Me_req(24.0, 0.6, 95500.0, x) == pytest.approx(exact.Me, rel=0.03)          # between the nodes
    assert tab.inside(24.0, 0.6, 95500.0) and not tab.inside(30.0, 0.6, 95500.0)


def test_control_point_table_matches_direct(monkeypatch):
    from cooling_tower import moist_air as ma
    mt, tab = _small_table(monkeypatch)
    ev, tower = _design_tower_with_path()
    row = ev.control_point_table(tower, tab, **AMB_MILD, **SAT)
    Y = ma.Y_inlet(AMB_MILD['T_L'], AMB_MILD['phi'], AMB_MILD['p'])
    ref = ev.control_point(tower, AMB_MILD['T_L'], Y, AMB_MILD['p'], **SAT)
    assert row['source'] == 'table' and ref['source'] == 'direct'
    assert row['regime'] == 'controlled' and row['T_c_o'] == 25.0
    assert row['m_dot_a'] == pytest.approx(ref['m_dot_a'], rel=0.02)
    assert row['P_fan'] == pytest.approx(ref['P_fan'], rel=0.06)
    assert row['m_dot_ev'] == pytest.approx(ref['m_dot_ev'], rel=0.01)
    assert row['Q_kW'] == pytest.approx(ref['Q_kW'], rel=0.01)
    # outside the axes and with another saturation model than the table's: solved directly
    out = ev.control_point_table(tower, tab, T_L=29.2, phi=0.5, p=95000.0, **SAT)
    assert out['source'] == 'direct'
    other = ev.control_point_table(tower, tab, **AMB_MILD, saturation='coolprop')
    assert other['source'] == 'direct'


def test_year_method_checked():
    ev, tower = _design_tower_with_path()
    with pytest.raises(ValueError):
        ev.year(tower, method='lookup')


# --- building block 5: year loop and annual summary ---

def test_year_three_hours_and_summary():
    # three hours (design hour, a mild and a cold hour) through year() and annual_summary(); inlet humidity with
    # CoolProp as in the predecessor's weather loop
    import pandas as pd
    ev, tower = _design_tower_with_path()
    df = pd.DataFrame({'T_air_C': [29.2, 10.0, -5.0], 'phi_percent': [46.9, 70.0, 80.0],
                       'p_Pa': [94950.0, 95500.0, 95500.0]},
                      index=pd.to_datetime(['2026-08-28 10:00', '2026-04-01 12:00', '2026-01-15 06:00']))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        rows = ev.year(tower, df, **SAT)
    assert len(rows) == 3 and (rows['error'] == '').all()
    assert rows['target_met'].all() and rows['freeze'].tolist() == [False, False, True]
    s = ev.annual_summary(rows, hours_per_row=2.0)
    assert s['hours'] == 6.0 and s['h_target_met'] == 6.0 and s['h_freeze'] == 2.0 and s['h_error'] == 0.0
    assert s['E_fan_kWh'] == pytest.approx(rows['P_fan'].sum() * 2.0 / 1e3)
    assert s['water_evap_m3'] == pytest.approx(rows['m_dot_ev'].sum() * 3600 * 2.0 / 1e3)
    assert s['E_pump_kWh'] == pytest.approx(ev.pump_power(tower) * 6.0 / 1e3)   # constant pump, 6 h


def test_pump_power():
    # P = m_W [g (H_3 + L_fi + L_sp) + dp_nozzle / rho_W] / eta; tower 1 kg/s, 1.2 m fill, H_3 0.5 m, L_sp 0.15 m
    import dataclasses
    from cooling_tower import evaluate as ev
    from cooling_tower import pressure_drop as pd_
    tower = ev.Tower(A_fr=0.37, L_fi=1.2, m_dot_W=1.0, m_dot_L_design=1.0, fill=None,
                     path=pd_.FlowPath(A_fr=0.37, A_F=0.148))
    assert ev.pump_head(tower) == pytest.approx(0.5 + 1.2 + 0.15 + 35.0e3 / (1000.0 * 9.81))
    P = ev.pump_power(tower)
    assert P == pytest.approx(1.0 * (9.81 * 1.85 + 35.0) / 0.9)
    assert ev.pump_power(tower, eta=0.45) == pytest.approx(2.0 * P)           # inversely proportional to eta
    assert ev.pump_power(dataclasses.replace(tower, m_dot_W=2.0)) == pytest.approx(2.0 * P)
    assert ev.pump_power(tower, dp_nozzle=0.0) == pytest.approx(9.81 * 1.85 / 0.9)   # Kloppers Eq. U.3 / eta
    with pytest.raises(ValueError):
        ev.pump_power(dataclasses.replace(tower, path=None))


def test_annual_summary_counts_failed_hours():
    import pandas as pd
    from cooling_tower import evaluate as ev
    ok = dict(P_fan=100.0, P_pump=math.nan, Q_kW=50.0, m_dot_ev=0.02, target_met=True, limited=False,
              regime='controlled', freeze=False, fill_in_range=True, load=0.5, T_c_o=25.0, error='')
    rows = pd.DataFrame([ok, ok, dict(error='PoppeError: test')])
    s = ev.annual_summary(rows)
    assert s['hours'] == 3 and s['h_error'] == 1 and s['h_target_met'] == 2
    assert s['E_fan_kWh'] == pytest.approx(0.2)


def test_design_tower_hand_design():
    # the tower of the hand design at the design hour (CoolProp, own fill correlation): 1.2 m, about 0.369 m^2
    from cooling_tower import fill, hand_design
    if not fill.DATA_POPPE.exists():
        pytest.skip("data/kloppers2003_film_fill_poppe.csv missing (python -m cooling_tower.fill_evaluation)")
    dp = dict(T_L=29.2, phi=0.469, p=94950.0, Y=ma.Y_inlet(29.2, 0.469, 94950.0))
    tower = hand_design.design_tower(1.2, dp)
    assert tower.L_fi == 1.2
    assert tower.A_fr == pytest.approx(0.3687, rel=2e-3)
    assert tower.m_dot_L_design == pytest.approx(1.1664, rel=2e-3)
    assert tower.path.A_F == pytest.approx(0.5 * tower.A_fr)                  # geometry.py
    assert tower.path.H_3 == pytest.approx(math.sqrt(4.0 * 0.5 * tower.A_fr / math.pi) + 0.1)


def test_geometry_design_tower():
    # A_fr = 0.369 m^2: B = 0.607 m, A_F = 0.1845 m^2, d_F = 0.485 m, H_3 = 0.585 m, A_plenum = B H_3 = 0.355 m^2
    from cooling_tower import geometry as geo
    g = geo.TowerGeometry(A_fr=0.369, L_fi=1.2)
    assert g.B == pytest.approx(math.sqrt(0.369))
    assert g.A_F == pytest.approx(0.5 * 0.369)
    assert math.pi * g.d_F ** 2 / 4.0 == pytest.approx(g.A_F)
    assert g.H_3 == pytest.approx(g.d_F + 0.1) and g.H_3 == pytest.approx(0.5847, abs=1e-3)
    assert g.A_plenum == pytest.approx(g.B * g.H_3)
    path = g.flow_path()
    assert (path.A_fr, path.A_F, path.plenum, path.H_3, path.L_sp) == pytest.approx(
        (0.369, g.A_F, g.A_plenum, g.H_3, 0.15))
    assert path.outlet == 0.369                                              # open outlet over the fill


def test_geometry_checks():
    # the side fan must fit (A_F/A_fr <= pi/4) and the jet must expand into the plenum
    from cooling_tower import geometry as geo
    geo.TowerGeometry(A_fr=0.369, L_fi=1.2, A_F_ratio=0.78)                  # just fits
    with pytest.raises(ValueError):
        geo.TowerGeometry(A_fr=0.369, L_fi=1.2, A_F_ratio=0.8)               # d_F > B
    with pytest.raises(ValueError):
        geo.TowerGeometry(A_fr=0.369, L_fi=0.0)


def test_year_report_monthly_table():
    # two hours in January and one in July, stride 2: sums scaled with 2 h per row, the year row sums the months
    import pandas as pd
    from cooling_tower import year_report as yr
    base = dict(T_a_amb=0.0, load=0.5, P_fan=100.0, m_dot_ev=0.02, Q_kW=50.0, limited=False, regime='controlled',
                freeze=False, T_c_o=25.0, error='')
    rows = pd.DataFrame([base, base, {**base, 'T_a_amb': 20.0, 'P_fan': 200.0, 'limited': True, 'T_c_o': 25.5}],
                        index=pd.to_datetime(['2026-01-01 00:00', '2026-01-01 02:00', '2026-07-01 00:00']))
    rows.index.name = 'utc'
    t = yr.monthly_table(rows)
    assert yr.hours_per_row(rows) == 2.0
    assert list(t.index) == ['Jan', 'Jul', 'Jahr']
    assert t.loc['Jan', 'E_fan_kWh'] == pytest.approx(0.4) and t.loc['Jul', 'E_fan_kWh'] == pytest.approx(0.4)
    assert t.loc['Jahr', 'E_fan_kWh'] == pytest.approx(0.8) and t.loc['Jahr', 'hours'] == 6.0
    assert t.loc['Jahr', 'water_evap_m3'] == pytest.approx(3 * 0.02 * 3600 * 2 / 1e3)
    assert t.loc['Jul', 'h_limited'] == 2.0 and t.loc['Jahr', 'T_c_o_max_C'] == 25.5
    assert t.loc['Jahr', 'E_fan_share_pct'] == pytest.approx(100.0)
    assert math.isnan(t.loc['Jahr', 'E_pump_kWh'])                         # rows without P_pump (older files)
    # water columns are added by monthly_table (default KF, drift 0.02 % of 1 kg/s)
    assert t.loc['Jahr', 'water_makeup_m3'] == pytest.approx(t.loc['Jahr', 'water_evap_m3']
                                                             + t.loc['Jahr', 'water_drift_m3']
                                                             + t.loc['Jahr', 'water_blowdown_m3'])


# =============================================================================
# water_balance.py: drift, blowdown, make-up (Perry's Eqs. 12-18/12-20/12-22, VDI N4 p. 1956)
# =============================================================================

def test_water_balance_cycles_of_concentration():
    # user's inputs: TDS_max 850 ppm, make-up 554 µS/cm * 0.7 mg/L per µS/cm (Kölle 2017) -> KF = 850 / (0.7 * 554)
    from cooling_tower import water_balance as wb
    assert wb.tds_from_ec(1000.0) == pytest.approx(700.0)    # Kölle: 1000 µS/cm correlate with 700 mg/l
    assert wb.KF_DEFAULT == pytest.approx(850.0 / (0.7 * 554.0))
    assert wb.cycles_of_concentration(850.0, 0.55 * 554.0) == pytest.approx(850.0 / (0.55 * 554.0))
    with pytest.raises(ValueError):
        wb.cycles_of_concentration(850.0, 900.0)              # make-up water already above the limit


def test_water_balance_blowdown_and_makeup():
    # B = E/(KF-1) - D; then M = E + D + B = E KF/(KF-1), independent of the drift (Perry's 12-18 with 12-22)
    from cooling_tower import water_balance as wb
    E, KF = 0.02, 3.0
    D = wb.drift(1.0)
    assert D == pytest.approx(2.0e-4)
    B = wb.blowdown(E, D, KF)
    assert B == pytest.approx(0.01 - 2.0e-4)
    assert E + D + B == pytest.approx(E * KF / (KF - 1.0))
    assert wb.blowdown(1.0e-4, D, KF) == 0.0                  # drift alone removes enough salt: no blowdown


def test_water_balance_year_columns_and_summary():
    # three hours, stride 2: one failed hour is left out; volumes with 1000 kg/m^3; costs = make-up * price
    import pandas as pd
    from cooling_tower import water_balance as wb
    rows = pd.DataFrame(dict(m_dot_ev=[0.02, 0.01, math.nan], m_dot_c=[1.0, 1.0, 1.0], error=['', '', 'failed']))
    r = wb.add_columns(rows, KF=3.0)
    assert r['m_dot_mu'].iloc[0] == pytest.approx(0.02 * 1.5) and r['m_dot_ww'].iloc[1] == r['m_dot_bd'].iloc[1]
    assert math.isnan(r['m_dot_mu'].iloc[2]) and not r['bd_clipped'].any()
    s = wb.annual_summary(rows, hours_per_row=2.0, KF=3.0, water_eur_per_m3=2.0, wastewater_eur_per_m3=1.0)
    to_m3 = 3600.0 * 2.0 / 1e3
    assert s['water_evap_m3'] == pytest.approx(0.03 * to_m3)
    assert s['water_makeup_m3'] == pytest.approx(0.045 * to_m3)
    assert s['water_drift_m3'] == pytest.approx(4.0e-4 * to_m3)
    assert s['makeup_per_evap'] == pytest.approx(1.5)
    assert s['cost_water_eur'] == pytest.approx(2.0 * s['water_makeup_m3'])
    assert s['cost_wastewater_eur'] == pytest.approx(s['water_blowdown_m3'])


def test_water_balance_summary_recomputes_columns():
    # rows that already carry water columns (default KF, as from year_report.load_rows): a summary with another KF
    # must use that KF, not the old columns
    import pandas as pd
    from cooling_tower import water_balance as wb
    rows = wb.add_columns(pd.DataFrame(dict(m_dot_ev=[0.02, 0.01], m_dot_c=[1.0, 1.0], error=['', ''])))
    s = wb.annual_summary(rows, KF=3.0, drift_fraction=0.0)
    assert s['KF'] == 3.0
    assert s['makeup_per_evap'] == pytest.approx(3.0 / 2.0)               # KF/(KF-1) with KF = 3, not 2.19
    assert s['water_drift_m3'] == 0.0
    s0 = wb.annual_summary(rows)                                           # defaults: same as the stored columns
    assert s0['water_makeup_m3'] == pytest.approx(rows['m_dot_mu'].sum() * 3.6)


# =============================================================================
# costs.py: VDI 2067 Blatt 1 (annuity method), investment Kintner-Meyer / Towler
# =============================================================================

def _cost_rows(n=2):
    """n hours of the year file format with the columns the cost model needs (stride 1)."""
    import pandas as pd
    base = dict(regime='controlled', T_a_amb=10.0, load=0.5, V_dot_a=0.5, P_fan=100.0, P_pump=60.0, Q_kW=50.0,
                m_dot_ev=0.02, m_dot_c=1.0, T_c_o=25.0, target_met=True, limited=False, freeze=False,
                fill_in_range=True, error='')
    rows = pd.DataFrame([base] * n, index=pd.date_range('2026-01-01', periods=n, freq='h'))
    rows.index.name = 'utc'
    return rows


def _cost_tower():
    from cooling_tower import evaluate as ev
    return ev.Tower(A_fr=0.4, L_fi=1.2, m_dot_W=1.0, m_dot_L_design=1.2, fill=None)


def test_costs_vdi_factors():
    # a = (q-1)/(1-q^-T); b = [1-(r/q)^T]/(q-r); worked example of VDI 2067 Bl. 1: q = 1.07, T = 30 a
    from cooling_tower import costs
    assert costs.annuity_factor(1.07, 20) == pytest.approx(0.09439, abs=1e-5)
    assert costs.annuity_factor(1.0, 20) == 0.05
    assert costs.pv_factor(1.03, 1.07, 30) == pytest.approx(17.028, abs=5e-4)
    assert costs.pv_factor(1.02, 1.07, 30) == pytest.approx(15.241, abs=5e-4)
    assert costs.pv_factor(1.07, 1.07, 20) == pytest.approx(20 / 1.07)
    assert costs.annuity_factor(1.0, 20) * costs.pv_factor(1.0, 1.0, 20) == pytest.approx(1.0)


def test_costs_replacements_and_residual_value():
    from cooling_tower import costs
    assert [costs.n_replacements(20, T_N) for T_N in (15, 20, 8, 10, 30)] == [1, 0, 2, 1, 0]
    p = costs.CostParams(q=1.07, r_K=1.03, T=20)
    k = costs.capital_annuity(1000.0, 15, p)
    x = (1.03 / 1.07)**15
    R_W = 1000.0 * 1.03**15 * (2 * 15 - 20) / 15 / 1.07**20
    assert k['n'] == 1 and k['A_repl'] == pytest.approx(1000.0 * x) and k['R_W'] == pytest.approx(R_W)
    assert k['AN_K'] == pytest.approx((1000.0 + 1000.0 * x - R_W) * costs.annuity_factor(1.07, 20))
    k = costs.capital_annuity(1000.0, 10, p)                       # replacement after 10 a, no residual value
    assert k['A_repl'] == pytest.approx(1000.0 * (1.03 / 1.07)**10) and k['R_W'] == pytest.approx(0.0)
    p1 = costs.CostParams(q=1.0, r_K=1.0, T=20)
    assert costs.capital_annuity(1000.0, 20, p1)['AN_K'] == pytest.approx(50.0)     # static: A_0 / T


def test_costs_capex_tower():
    from cooling_tower import costs
    t = _cost_tower()
    c = costs.capex_tower(t)
    usd = 31185.0 + 1606.15 * 0.4 * 1.2 + 1097.5 * 1.2
    assert c['C_tower_usd'] == pytest.approx(usd)
    assert c['A0_tower_eur'] == pytest.approx(usd * 882.6 / 381.1 * 1.11 / 1.1312)
    assert costs.to_eur(1.0, 532.9) == pytest.approx(882.6 / 532.9 * 1.11 / 1.1312)     # other price basis


def test_costs_annual_cost_static_and_dynamic():
    # q = r = 1: the annuities reduce to the static annual costs; default factors: A_N = sum of the four groups
    from cooling_tower import costs
    rows, t = _cost_rows(2), _cost_tower()
    one = dict(q=1.0, r_K=1.0, r_V=1.0, r_B=1.0, r_I=1.0, r_S=1.0)
    s = costs.annual_cost(t, rows, 1.0, costs.CostParams(A0_pump_eur=1000.0, **one))
    A0 = s['A0_tower_eur'] + 1000.0
    assert s['A0_eur'] == pytest.approx(A0)
    assert s['E_el_kWh'] == pytest.approx(2 * 160.0 / 1e3)
    assert s['AN_V_eur'] == pytest.approx(s['A_V1_eur'])
    assert s['AN_B_eur'] == pytest.approx(0.035 * s['A0_tower_eur'] + 0.02 * 1000.0)
    assert s['AN_S_eur'] == pytest.approx(0.015 * A0)
    assert s['AN_K_eur'] == pytest.approx(s['A0_tower_eur'] / 20 + 2 * 1000.0 / 20)   # pump bought twice
    s = costs.annual_cost(t, rows, 1.0)
    assert s['AN_V_eur'] == pytest.approx(s['A_V1_eur'] * s['a'] * s['b_V'])
    assert s['AN_eur'] == pytest.approx(s['AN_K_eur'] + s['AN_V_eur'] + s['AN_B_eur'] + s['AN_S_eur'])


def test_year_report_cost_sheet(tmp_path):
    # with a tower the workbook gets the sheet 'Kosten'; the total annuity is a formula
    pytest.importorskip('openpyxl')
    from openpyxl import load_workbook
    from cooling_tower import year_report as yr
    rows = _cost_rows(3)
    path = yr.write_excel(rows, yr.monthly_table(rows), tmp_path / 'y.xlsx', tower=_cost_tower())
    wb = load_workbook(path)
    assert wb.sheetnames == ['Monate', 'Kosten', 'Stunden', 'Info']
    total = [r for r in wb['Kosten'].iter_rows(values_only=True) if r[0] == 'Annuität der Gesamtkosten A_N'][0]
    assert str(total[1]).startswith('=')
    path = yr.write_excel(rows, yr.monthly_table(rows), tmp_path / 'n.xlsx')
    assert 'Kosten' not in load_workbook(path).sheetnames
