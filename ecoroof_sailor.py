"""ecoroof_sailor.py: the EcoRoof (Sailor 2008) balances, with fixed LAI.

Schedule item of 11/12: "Parity mode: Sailor balances, fixed LAI".

What this is
------------
The green roof model of EnergyPlus (Material:RoofVegetation, Sailor 2008) is
built on the FASST vegetation models. Parity mode is FASST running with the
SAME balances as that model, so that the FMU can be compared with an EcoRoof
run on the same weather (the check of the schedule). It has:

  1. the foliage energy balance F_f and the ground (soil surface) energy
     balance F_g, solved together for T_f and T_g every step;
  2. heat conduction in the substrate (implicit, finite volumes), coupled to
     T_g in the same solve (no lag);
  3. the simplified moisture balance of two layers (top and root zone):
     precipitation, irrigation, evaporation, plant extraction, runoff and
     diffusion between the layers;
  4. a FIXED LAI (`SailorParams.lai`). The dynamic LAI is the 18/12 item.

Sign convention (as in the EnergyPlus reference): every flux is positive when
energy is absorbed by the layer.

What is sure and what is not (read this before trusting a number)
------------------------------------------------------------------
Taken from the EnergyPlus Engineering Reference ("Green Roof Model"), checked
against the page: sigma_f, F_f, F_g radiation terms, H_f, L_f, H_g, L_g, T_af,
W_af, C_f, Z_d, Z_o, C_hn^f, r_s with f1, f2, f3, r_a, r'', l_f, R_ib, Gamma_h,
q_af, the saturation pressure and the constants Kv, r_ch, Cp,a, Rv.

NOT readable from here (the formulas of the reference are images, and the
Fortran source of EcoRoofManager could only be summarized). Each one is an
explicit choice below, marked `CHECK`, and has to be compared with
`EcoRoofManager.cc` (CalcEcoRoof and UpdateSoilProps) before comparing numbers
with EnergyPlus:
  * the sign convention of Gamma_h (the text version of the formula gives the
    opposite of the physics, see `_fluxes`), and its upper limit;
  * the ground term of q_af (the text version says q_f,sat, here q_g,sat);
  * the ground roughness length Zog, the height Za and C_en^g;
  * the value of the Stefan-Boltzmann constant;
  * the moisture balance: the thickness rule of the top layer is the
    documented one (6 cm, or half of the depth), but the infiltration limit,
    the diffusion rate, which layer the transpiration comes from and how the
    thermal properties follow the moisture are NOT.

Differences from EnergyPlus that are on purpose
-----------------------------------------------
* EnergyPlus linearizes the two equations and averages 3 iterations. Here the
  same equations are solved to convergence (Newton), so the difference to
  EnergyPlus is the one of its 3 iterations, not of the equations.
* EnergyPlus inverts the CTF of the roof. Here the substrate is a column of
  finite volumes, which is the same physics (1-D conduction) and also makes
  it possible to have a bottom temperature from DOMUS.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Optional, Sequence

import numpy as np

# ---------------------------------------------------------------------------
# constants (EnergyPlus Engineering Reference, Green Roof Model)
# ---------------------------------------------------------------------------
SIGMA_SB = 5.6697e-8     # W/m^2/K^4. CHECK: the reference page prints 5.699e8 (a typo), 5.6697e-8 is the value EnergyPlus uses as far as remembered
KV = 0.4                 # von Karman
R_CH = 0.63              # turbulent Schmidt number
CP_AIR = 1005.6          # J/kg/K
R_AIR = 287.04           # J/kg/K, dry air gas constant
RV = 461.53              # J/kg/K
GRAV = 9.81              # m/s^2
RHO_W = 1000.0           # kg/m^3
CP_W = 4186.0            # J/kg/K
T0 = 273.15
WIND_FLOOR = 2.0         # m/s, W = max(2, wind)


def e_sat(t_k: float) -> float:
    """Saturation vapor pressure (Pa): 611.2 exp(17.67 (T-273.15)/(T-29.65))."""
    return 611.2 * math.exp(17.67 * (t_k - T0) / (t_k - 29.65))


def mixing_ratio(e_pa: float, p_pa: float) -> float:
    return 0.622 * e_pa / (p_pa - e_pa)


def latent_heat(t_k: float) -> float:
    """l_f = 1.91846e6 [T/(T-33.91)]^2 (J/kg)."""
    return 1.91846e6 * (t_k / (t_k - 33.91)) ** 2


# ---------------------------------------------------------------------------
# parameters
# ---------------------------------------------------------------------------
def sigma_f_of(lai: float) -> float:
    """Foliage cover: 0.9 - 0.7 exp(-0.75 LAI) (EnergyPlus reference).
    Note that it does not go to 0 when LAI goes to 0 (it gives 0.2)."""
    return 0.9 - 0.7 * math.exp(-0.75 * lai)


@dataclass
class SailorParams:
    """Material:RoofVegetation, plus the options of parity mode.

    Defaults are the ones of the EnergyPlus input object, as remembered
    (height 0.2 m, LAI 1, leaf reflectivity 0.22, leaf emissivity 0.95,
    minimum stomatal resistance 180 s/m, soil conductivity 0.35, density 1100,
    specific heat 1200, thermal absorptance 0.9, solar absorptance 0.7,
    saturation 0.3, residual 0.01, initial 0.1). CHECK them against the
    Input Output Reference of the EnergyPlus version used in the comparison.
    """
    # --- vegetation (LAI is FIXED in this mode)
    lai: float = 1.0
    height_m: float = 0.2                    # Z_f
    leaf_albedo: float = 0.22                # alpha_f
    leaf_emissivity: float = 0.95            # epsilon_f
    rs_min: float = 180.0                    # s/m, minimum stomatal resistance

    # --- soil surface
    soil_albedo: float = 0.30                # alpha_g = 1 - solar absorptance (0.7)
    soil_emissivity: float = 0.90            # epsilon_g (thermal absorptance)

    # --- substrate (dry properties, moisture changes them)
    k_dry: float = 0.35                      # W/m/K
    rho_dry: float = 1100.0                  # kg/m^3
    cp_dry: float = 1200.0                   # J/kg/K
    theta_sat: float = 0.30                  # saturation (porosity), m3/m3
    theta_res: float = 0.01                  # residual, m3/m3
    theta_init: float = 0.10                 # initial, m3/m3
    # CHECK: how EnergyPlus makes conductivity follow moisture. Here linear in
    # theta/theta_sat between k_dry and k_dry + k_wet_gain.
    moisture_dependent_props: bool = True
    k_wet_gain: float = 0.40                 # W/m/K

    # --- aerodynamics
    za_m: Optional[float] = None             # CHECK: None = max(2, Z_f + 1.5)
    z0g_m: float = 0.005                     # CHECK: ground roughness length Zog
    ri_max: float = 0.15                     # guard: 1/(1 - 5 R) is singular at R = 0.2, so Gamma_h <= 4

    # --- moisture balance (two layers)
    top_thickness_m: float = 0.06            # documented: 6 cm, or half the depth if thinner
    irrigation_mm_h: float = 0.0             # constant irrigation on the top layer
    max_infiltration_mm_h: float = 50.0      # CHECK: EnergyPlus uses a fixed hourly limit
    diffusion_per_h: float = 0.02            # CHECK: top <-> root exchange, fraction of the gap per hour

    # --- mesh of the conduction column
    n_cells: int = 12                        # cells, edges z_j = D (j/n)^1.5

    def __post_init__(self):
        if self.lai <= 0.0:
            raise ValueError("SailorParams.lai must be > 0 (fixed LAI)")
        if not (0.0 < self.height_m <= 5.0):
            raise ValueError("SailorParams.height_m must be in (0, 5] m")
        for name in ("leaf_albedo", "leaf_emissivity", "soil_albedo",
                     "soil_emissivity", "theta_sat"):
            v = getattr(self, name)
            if not (0.0 < v <= 1.0):
                raise ValueError("SailorParams.%s must be in (0, 1]" % name)
        if not (0.0 <= self.theta_res < self.theta_sat):
            raise ValueError("need 0 <= theta_res < theta_sat")
        if not (self.theta_res <= self.theta_init <= self.theta_sat):
            raise ValueError("theta_init must be between theta_res and theta_sat")
        if self.rs_min <= 0.0 or self.k_dry <= 0.0 or self.rho_dry <= 0.0 or self.cp_dry <= 0.0:
            raise ValueError("rs_min, k_dry, rho_dry and cp_dry must be > 0")
        if self.n_cells < 3:
            raise ValueError("n_cells must be >= 3")

    @property
    def sigma_f(self) -> float:
        """Foliage cover of the (initial or fixed) LAI."""
        return sigma_f_of(self.lai)


# ---------------------------------------------------------------------------
# the energy balance of foliage and ground
# ---------------------------------------------------------------------------
@dataclass
class Forcing:
    """Weather of one step, in the units of the FASST `.met` columns."""
    t_air_c: float          # TMP
    rh_pct: float           # RH
    wind: float             # WS, m/s
    p_mbar: float           # AP
    sw_down: float          # TSOL, W/m^2
    lw_down: float          # IR, W/m^2
    precip_mm_h: float = 0.0   # PREC


@dataclass
class BalanceResult:
    t_f: float
    t_g: float
    h_f: float
    l_f: float
    h_g: float
    l_g: float
    g_cond: float           # conduction from the soil to the surface (W/m^2, + = toward the surface)
    rn_f: float             # radiation terms of F_f
    rn_g: float             # radiation terms of F_g
    r_pp: float             # r'' (wetness factor)
    m_g: float
    t_af: float             # air temperature inside the canopy (K)
    iterations: int
    residual: float


class _Air:
    """Everything that depends only on the weather of the step."""

    def __init__(self, p: SailorParams, f: Forcing, lai: Optional[float] = None):
        self.p = p
        self.f = f
        self.lai = p.lai if lai is None else float(lai)   # LAI of this step
        self.sf = sigma_f_of(self.lai)
        self.t_a = f.t_air_c + T0
        self.p_pa = f.p_mbar * 100.0
        self.e_a = max(0.0, min(1.0, f.rh_pct / 100.0)) * e_sat(self.t_a)
        self.q_a = mixing_ratio(self.e_a, self.p_pa)
        self.rho_a = self.p_pa / (R_AIR * self.t_a)
        zf = p.height_m
        self.za = p.za_m if p.za_m is not None else max(2.0, zf + 1.5)
        zd = 0.701 * zf ** 0.979
        zo = 0.131 * zf ** 0.997
        if self.za - zd <= zo:
            raise ValueError("Za too low for the canopy height (Za - Zd <= Zo)")
        self.chn_f = KV ** 2 / math.log((self.za - zd) / zo) ** 2
        self.chn_g = (1.0 / R_CH) * (KV / math.log(self.za / p.z0g_m)) ** 2
        w = max(WIND_FLOOR, f.wind)
        sf = self.sf
        self.waf = 0.83 * sf * w * math.sqrt(self.chn_f) + (1.0 - sf) * w
        self.cf = 0.01 * (1.0 + 0.3 / self.waf)


def _fluxes(air: _Air, t_f: float, t_g: float, theta_top: float, theta_root: float,
            i_s: float, i_ir: float):
    """F_f and F_g without the conduction term, and the pieces."""
    p = air.p
    sf = air.sf
    ef, eg = p.leaf_emissivity, p.soil_emissivity
    e1 = eg + ef - ef * eg
    m_g = max(0.0, min(1.0, theta_top / p.theta_sat))

    # air in the canopy
    t_af = (1.0 - sf) * air.t_a + sf * (0.3 * air.t_a + 0.6 * t_f + 0.1 * t_g)
    rho_f = air.p_pa / (R_AIR * t_f)
    rho_g = air.p_pa / (R_AIR * t_g)
    rho_af = 0.5 * (air.rho_a + rho_f)
    rho_ag = 0.5 * (air.rho_a + rho_g)

    # stomatal resistance
    x = 0.004 * i_s
    inv_f1 = min(1.0, (x + 0.005) / (0.81 * (x + 1.0)))
    f1 = 1.0 / inv_f1
    if theta_root < p.theta_res:
        inv_f2 = 0.0
    else:
        inv_f2 = (theta_root - p.theta_res) / (p.theta_sat - p.theta_res)
    f2 = 1.0 / max(inv_f2, 1e-3)             # guard: dry root zone, rs huge but finite
    f3 = 1.0                                  # g_d = 0 outside trees
    rs = (p.rs_min / air.lai) * f1 * f2 * f3
    ra = 1.0 / (air.cf * air.waf)
    r_pp = ra / (ra + rs)

    # saturation values
    qf_sat = mixing_ratio(e_sat(t_f), air.p_pa)
    qg_sat = mixing_ratio(e_sat(t_g), air.p_pa)

    # mixing ratio in the canopy air
    num = (1.0 - sf) * air.q_a + sf * (0.3 * air.q_a + 0.6 * qf_sat * r_pp + 0.1 * qg_sat * m_g)
    den = 1.0 - sf * (0.6 * (1.0 - r_pp) + 0.1 * (1.0 - m_g))
    q_af = num / den
    q_g = m_g * qg_sat + (1.0 - m_g) * q_af

    # foliage
    h_f = 1.1 * air.lai * rho_af * CP_AIR * air.cf * air.waf * (t_af - t_f)
    l_f = (latent_heat(t_f) * air.lai * rho_af * air.cf * air.waf * r_pp * (q_af - qf_sat))

    # ground: stability correction from the bulk Richardson number.
    # CHECK: the formulas of the reference are images that could not be read
    # here. The text version gives Gamma_h = 1/sqrt(1 - 16 R) for R < 0 and
    # 1/(1 - 5 R) for R > 0 with R_ib = 2 g Za (T_af - T_g) / ((T_af + T_g) W_af^2).
    # Taken literally, the sign makes stable air (T_af > T_g) AMPLIFY the
    # exchange, which is the opposite of the physics. The reading kept here is
    # the physically consistent one: R is positive when the ground is warmer
    # than the air (unstable, exchange enhanced, 1/(1 - 5 R)) and negative when
    # it is colder (stable, exchange reduced, 1/sqrt(1 - 16 R)).
    ri = 2.0 * GRAV * air.za * (t_g - t_af) / ((t_af + t_g) * air.waf ** 2)
    ri = min(ri, p.ri_max)
    gam = 1.0 / (1.0 - 5.0 * ri) if ri > 0.0 else 1.0 / math.sqrt(1.0 - 16.0 * ri)
    ch_g = gam * ((1.0 - sf) * air.chn_g + sf * air.chn_f)
    ce_g = gam * ((1.0 - sf) * air.chn_g + sf * air.chn_f)      # CHECK: C_en^g taken equal to C_hn^g
    h_g = rho_ag * CP_AIR * ch_g * air.waf * (t_af - t_g)
    l_g = ce_g * latent_heat(t_g) * air.waf * rho_ag * (q_af - q_g)

    # radiation
    exch = sf * eg * ef * SIGMA_SB / e1 * (t_g ** 4 - t_f ** 4)
    rn_f = sf * (i_s * (1.0 - p.leaf_albedo) + ef * i_ir - ef * SIGMA_SB * t_f ** 4) + exch
    rn_g = (1.0 - sf) * (i_s * (1.0 - p.soil_albedo) + eg * i_ir - eg * SIGMA_SB * t_g ** 4) - exch

    return rn_f, h_f, l_f, rn_g, h_g, l_g, r_pp, m_g, t_af


def solve_surface(air: _Air, t_f0: float, t_g0: float, theta_top: float,
                  theta_root: float, i_s: float, i_ir: float,
                  cond_a: float, cond_b: float,
                  tol: float = 1e-6, max_iter: int = 80):
    """Solve F_f = 0 and F_g + G = 0 for (T_f, T_g), with G = a + b T_g.

    `cond_a`, `cond_b`: the conduction into the surface from the substrate,
    G = cond_a + cond_b * T_g (W/m^2), from the implicit column solve.
    Damped Newton with a finite-difference Jacobian (2x2).
    """
    def res(tf, tg):
        rn_f, h_f, l_f, rn_g, h_g, l_g, r_pp, m_g, t_af = _fluxes(
            air, tf, tg, theta_top, theta_root, i_s, i_ir)
        g = cond_a + cond_b * tg
        return (rn_f + h_f + l_f, rn_g + h_g + l_g + g,
                (h_f, l_f, h_g, l_g, g, rn_f, rn_g, r_pp, m_g, t_af))

    tf, tg = t_f0, t_g0
    r1, r2, parts = res(tf, tg)
    it = 0
    for it in range(1, max_iter + 1):
        err = max(abs(r1), abs(r2))
        if err < tol:
            break
        # Central differences with a 0.02 K step. The balance has a kink at
        # R_ib = 0 (Gamma_h changes formula), and a one-sided 1e-4 K step makes
        # Newton cycle between the two sides when the root is there.
        d = 2e-2
        a1p, a2p, _ = res(tf + d, tg)
        a1m, a2m, _ = res(tf - d, tg)
        b1p, b2p, _ = res(tf, tg + d)
        b1m, b2m, _ = res(tf, tg - d)
        j11, j21 = (a1p - a1m) / (2 * d), (a2p - a2m) / (2 * d)
        j12, j22 = (b1p - b1m) / (2 * d), (b2p - b2m) / (2 * d)
        det = j11 * j22 - j12 * j21
        if abs(det) < 1e-12:
            raise RuntimeError("EcoRoof surface balance: singular Jacobian")
        dtf = -(j22 * r1 - j12 * r2) / det
        dtg = -(-j21 * r1 + j11 * r2) / det
        # damping: never move more than 20 K in one iteration, halve if worse
        lam = min(1.0, 20.0 / max(abs(dtf), abs(dtg), 1e-12))
        for _ in range(12):
            n1, n2, nparts = res(tf + lam * dtf, tg + lam * dtg)
            if max(abs(n1), abs(n2)) < err or lam < 1e-3:
                break
            lam *= 0.5
        tf, tg = tf + lam * dtf, tg + lam * dtg
        r1, r2, parts = n1, n2, nparts
    else:
        err = max(abs(r1), abs(r2))
        if err > 1e-3:
            raise RuntimeError("EcoRoof surface balance did not converge "
                               "(residual %.3g W/m^2)" % err)
    h_f, l_f, h_g, l_g, g, rn_f, rn_g, r_pp, m_g, t_af = parts
    return BalanceResult(tf, tg, h_f, l_f, h_g, l_g, g, rn_f, rn_g, r_pp, m_g, t_af,
                         it, max(abs(r1), abs(r2)))


# ---------------------------------------------------------------------------
# the column: conduction + moisture + balance, one step per call
# ---------------------------------------------------------------------------
class EcoRoofColumn:
    """Substrate column with the EcoRoof balances. `step()` advances one
    time step. Depth is the total substrate thickness (m)."""

    def __init__(self, depth_m: float, params: SailorParams,
                 t_init_k: float, initial_temperatures=(), initial_moistures=()):
        if depth_m <= 0.0:
            raise ValueError("depth_m must be > 0")
        self.p = params
        self.depth = float(depth_m)
        n = params.n_cells
        edges = self.depth * (np.arange(n + 1) / n) ** 1.5
        self.dz = np.diff(edges)                       # cell thickness, top first
        self.z = 0.5 * (edges[:-1] + edges[1:])        # cell centers (m below the surface)
        self.t_soil = np.full(n, float(t_init_k))
        if len(initial_temperatures) > 0:
            zs = [z for z, _ in initial_temperatures]
            ts = [t + T0 for _, t in initial_temperatures]
            self.t_soil = np.interp(self.z, zs, ts)
        # two moisture layers
        top = params.top_thickness_m
        self.top_depth = top if self.depth > 2.0 * top else 0.5 * self.depth
        self.root_depth = self.depth - self.top_depth
        th_top = th_root = params.theta_init
        if len(initial_moistures) > 0:
            zs = [z for z, _ in initial_moistures]
            ths = [t for _, t in initial_moistures]
            th_top = float(np.interp(0.5 * self.top_depth, zs, ths))
            th_root = float(np.interp(self.top_depth + 0.5 * self.root_depth, zs, ths))
        self.theta_top = min(max(th_top, params.theta_res), params.theta_sat)
        self.theta_root = min(max(th_root, params.theta_res), params.theta_sat)
        self.t_f = float(t_init_k)
        self.t_g = float(t_init_k)
        self.lai = float(params.lai)                   # current LAI (fixed, or set by a LAI model)
        self.runoff_mm = 0.0                           # accumulated, mm
        self.ev_g = 0.0                                # soil evaporation of the last step, kg/m2/s
        self.ev_f = 0.0                                # transpiration of the last step, kg/m2/s
        self.last: Optional[BalanceResult] = None

    def set_lai(self, lai: float):
        if not (lai > 0.0):
            raise ValueError("LAI must be > 0, got %r" % lai)
        self.lai = float(lai)

    def reference_temperature(self, ref_depth_m: float = 0.2) -> float:
        """Substrate temperature (K) at min(ref_depth_m, depth/2), interpolated
        between cell centers. FASST takes the node with 0.1 < depth < 0.3 m,
        which does not exist in a roof of a few centimeters."""
        z = min(float(ref_depth_m), 0.5 * self.depth)
        return float(np.interp(z, self.z, self.t_soil))

    def root_saturation(self) -> float:
        """Relative saturation of the root zone, (theta - res) / (sat - res), in [0, 1]."""
        p = self.p
        return (self.theta_root - p.theta_res) / (p.theta_sat - p.theta_res)

    # -- thermal properties of each cell (depend on the moisture of its layer)
    def _props(self):
        p = self.p
        theta = np.where(self.z < self.top_depth, self.theta_top, self.theta_root)
        if p.moisture_dependent_props:
            rho = p.rho_dry + theta * RHO_W
            cp = (p.rho_dry * p.cp_dry + theta * RHO_W * CP_W) / rho
            k = p.k_dry + p.k_wet_gain * (theta / p.theta_sat)
        else:
            rho = np.full_like(theta, p.rho_dry)
            cp = np.full_like(theta, p.cp_dry)
            k = np.full_like(theta, p.k_dry)
        return k, rho * cp * self.dz                   # k, heat capacity per area (J/m2/K)

    def _column_response(self, dt, k, c, t_bottom_k):
        """Implicit (backward Euler) column with the surface temperature as
        unknown: returns (a, b) such that the conduction into the surface is
        G = a + b T_g, and a function that gives the new soil temperatures."""
        n = len(self.dz)
        # conductance between node i and i+1, surface to node 0, bottom to node n-1
        g_int = 1.0 / (0.5 * self.dz[:-1] / k[:-1] + 0.5 * self.dz[1:] / k[1:])
        g_top = k[0] / (0.5 * self.dz[0])
        g_bot = k[-1] / (0.5 * self.dz[-1]) if t_bottom_k is not None else 0.0
        lower = np.zeros(n)
        upper = np.zeros(n)
        diag = c / dt
        diag = diag.copy()
        diag[0] += g_top
        diag[:-1] += g_int
        diag[1:] += g_int
        diag[-1] += g_bot
        lower[1:] = -g_int
        upper[:-1] = -g_int
        rhs = c / dt * self.t_soil
        if t_bottom_k is not None:
            rhs = rhs.copy()
            rhs[-1] += g_bot * t_bottom_k

        def solve(rhs_vec):
            return _thomas(lower, diag, upper, rhs_vec)

        r0 = solve(rhs)                                # T_g = 0
        e0 = np.zeros(n)
        e0[0] = g_top
        r1 = solve(e0)                                 # response to T_g
        # T_soil = r0 + r1 * T_g ; G = g_top (T_0 - T_g)
        a = g_top * r0[0]
        b = g_top * (r1[0] - 1.0)
        return a, b, r0, r1

    def step(self, forcing: Forcing, dt_s: float,
             t_bottom_k: Optional[float] = None) -> BalanceResult:
        p = self.p
        if dt_s <= 0.0:
            raise ValueError("dt_s must be > 0")
        air = _Air(p, forcing, self.lai)
        k, c = self._props()
        a, b, r0, r1 = self._column_response(dt_s, k, c, t_bottom_k)
        res = solve_surface(air, self.t_f, self.t_g, self.theta_top,
                            self.theta_root, forcing.sw_down, forcing.lw_down, a, b)
        self.t_f, self.t_g = res.t_f, res.t_g
        self.t_soil = r0 + r1 * self.t_g
        self._update_moisture(res, forcing, dt_s)
        self.last = res
        return res

    # -- two-layer moisture balance
    def _update_moisture(self, res: BalanceResult, f: Forcing, dt_s: float):
        p = self.p
        # evaporation rates (m/s of water). Negative rates (condensation) are set to zero.
        ev_g = max(0.0, -res.l_g / latent_heat(res.t_g)) / RHO_W      # soil evaporation, from the top layer
        ev_f = max(0.0, -res.l_f / latent_heat(res.t_f)) / RHO_W      # transpiration, from the root zone
        self.ev_g = ev_g * RHO_W
        self.ev_f = ev_f * RHO_W
        dth_top = -ev_g * dt_s / self.top_depth
        dth_root = -ev_f * dt_s / self.root_depth
        # precipitation and irrigation enter the top layer, infiltration is limited
        water_mm = (f.precip_mm_h + p.irrigation_mm_h) * dt_s / 3600.0
        max_in_mm = p.max_infiltration_mm_h * dt_s / 3600.0
        runoff = max(0.0, water_mm - max_in_mm)
        infil_m = min(water_mm, max_in_mm) / 1000.0
        theta_top = self.theta_top + dth_top + infil_m / self.top_depth
        theta_root = self.theta_root + dth_root
        # diffusion between layers, proportional to the gap, mass conserving
        flux = p.diffusion_per_h * (dt_s / 3600.0) * (theta_top - theta_root)
        mass = flux * (self.top_depth * self.root_depth) / self.depth     # m of water moved
        theta_top -= mass / self.top_depth
        theta_root += mass / self.root_depth
        # saturation overflow of the top layer goes down, then to runoff
        if theta_top > p.theta_sat:
            extra = (theta_top - p.theta_sat) * self.top_depth
            theta_top = p.theta_sat
            theta_root += extra / self.root_depth
        if theta_root > p.theta_sat:
            runoff += (theta_root - p.theta_sat) * self.root_depth * 1000.0
            theta_root = p.theta_sat
        self.theta_top = max(theta_top, p.theta_res)
        self.theta_root = max(theta_root, p.theta_res)
        self.runoff_mm += runoff


def _thomas(lower, diag, upper, rhs):
    """Tridiagonal solve (lower[0] and upper[-1] unused)."""
    n = len(diag)
    cp = np.zeros(n)
    dp = np.zeros(n)
    cp[0] = upper[0] / diag[0]
    dp[0] = rhs[0] / diag[0]
    for i in range(1, n):
        m = diag[i] - lower[i] * cp[i - 1]
        cp[i] = upper[i] / m if i < n - 1 else 0.0
        dp[i] = (rhs[i] - lower[i] * dp[i - 1]) / m
    x = np.zeros(n)
    x[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        x[i] = dp[i] - cp[i] * x[i + 1]
    return x
