"""
geometry.py -- the geometry of the forced-draft counterflow tower (one module), from the fill cross-section A_fr and
the fill height L_fi of the design (hand_design.py).

Arrangement: axial fan at the side of the tower, below the fill, blowing horizontally into the space between the
water basin and the fill (VDI-Wärmeatlas N4, Abb. 2, p. 1939: "Zwangsbelüfteter Gegenstromkühlturm mit drückender
Axialventilatoranordnung"). The air turns upwards into the fill.

Dimensions (decisions 2026-12-01):
  plan          square, side B = sqrt(A_fr) (own assumption)
  fan area      A_F = A_F_RATIO A_fr = 0.5 A_fr
                Monroe, "Improving Cooling Tower Fan System Efficiencies", Combustion 50(11), May 1979 (presented at the
                7th Turbomachinery Symposium, Houston, 1978), p. 5: fan coverage not less than 40 % of the bundle face
                area for induced draft, 50 % for forced draft units -- stated by Monroe as "a simple means to define
                the minimum fan diameter for dry cooling towers"; for wet towers he names optimum cell size and
                evaluated horsepower (economic criteria). Taken over here as the lower bound for the air distribution
                (own transfer, fan costs not modelled); Kröger 2004, Vol. 2, p. 29 gives the rule as A_c/A_fr.
                API 661 / ISO 13706 require at least 40 % in general. Optimisation of A_F/A_fr (0.5 ... pi/4) later in
                design.py.
  fan diameter  d_F = sqrt(4 A_F / pi) (casing area, hub not deducted, as A_c in Kröger)
  fan inlet     rounded, zeta_E = 0.05 (VDI L1.3, Fig. 4, p. 1365) -- pressure_drop.FlowPath default
  air inlet     H_3 = d_F + FREEBOARD: basin water level to fill bottom, takes the side fan. FREEBOARD = 0.1 m is an own
  height        assumption; Hensley 2009 (Sec. II.B, p. 39) and ASHRAE 2020 (Ch. 40, pp. 40.13 f.) only ask for
                sufficient freeboard above the operating water level for the water returning at shutdown, without a
                number. H_3 enters the pump head (evaluate.pump_power) and the plenum cross-section.
  plenum        A_plenum = B H_3, the cross-section normal to the horizontal fan jet; fan -> plenum as Borda-Carnot
                expansion without pressure recovery (pressure_drop item 1b; Kröger 2004, Vol. 2, pp. 26-28: the
                plenum recovery K_rec was measured for fans blowing directly onto the bundle, not for a side fan)
  spray zone    L_sp = 0.15 m as in Kloppers' fill tests (FlowPath default)
  outlet        open over A_fr (FlowPath default)

Checks: the fan fits at the side (d_F <= B, i.e. A_F/A_fr <= pi/4) and the jet expands (A_F < A_plenum).

Model limitation: at 1 kg/s the cross-section is only about 0.37 m^2 -- far smaller than the test facility the fill
data come from.
"""

import math
from dataclasses import dataclass

from cooling_tower import pressure_drop as pdp

A_F_RATIO = 0.5          # fan area / frontal area (Monroe 1979, p. 5; lower bound, see above)
FREEBOARD = 0.1          # [m] water level -> fan casing (own assumption)
L_SP = 0.15              # [m] spray zone height (Kloppers' fill tests)


@dataclass(frozen=True)
class TowerGeometry:
    """Dimensions of one tower module [m, m^2] from A_fr and L_fi."""
    A_fr: float
    L_fi: float
    A_F_ratio: float = A_F_RATIO
    freeboard: float = FREEBOARD
    L_sp: float = L_SP

    def __post_init__(self):
        if not (self.A_fr > 0.0 and self.L_fi > 0.0 and self.A_F_ratio > 0.0 and self.freeboard >= 0.0):
            raise ValueError(f"invalid geometry input: {self}")
        if self.d_F > self.B:
            raise ValueError(f"fan does not fit at the side: d_F = {self.d_F:.3f} m > B = {self.B:.3f} m "
                             f"(A_F/A_fr = {self.A_F_ratio} > pi/4)")
        if not self.A_F < self.A_plenum:
            raise ValueError(f"no expansion fan -> plenum: A_F = {self.A_F:.4f} m^2 >= A_plenum = "
                             f"{self.A_plenum:.4f} m^2")

    @property
    def B(self) -> float:
        """Side of the square plan [m]."""
        return math.sqrt(self.A_fr)

    @property
    def A_F(self) -> float:
        """Fan (casing) area [m^2]."""
        return self.A_F_ratio * self.A_fr

    @property
    def d_F(self) -> float:
        """Fan (casing) diameter [m]."""
        return math.sqrt(4.0 * self.A_F / math.pi)

    @property
    def H_3(self) -> float:
        """Air inlet height = basin water level to fill bottom [m]."""
        return self.d_F + self.freeboard

    @property
    def A_plenum(self) -> float:
        """Cross-section normal to the fan jet [m^2]."""
        return self.B * self.H_3

    def flow_path(self) -> pdp.FlowPath:
        """Air path for pressure_drop.tower_pressure_drop and evaluate.pump_power."""
        return pdp.FlowPath(A_fr=self.A_fr, A_F=self.A_F, A_plenum=self.A_plenum, L_sp=self.L_sp, H_3=self.H_3)

    def summary(self) -> str:
        return (f"B = {self.B:.3f} m, A_F = {self.A_F:.4f} m^2 (d_F = {self.d_F:.3f} m), H_3 = {self.H_3:.3f} m, "
                f"A_plenum = {self.A_plenum:.4f} m^2, L_fi = {self.L_fi} m, L_sp = {self.L_sp} m")
