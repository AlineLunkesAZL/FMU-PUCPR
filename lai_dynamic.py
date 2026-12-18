"""lai_dynamic.py: dynamic LAI of the green roof (FASST + proposed adjustments).

Schedule item of 18/12: "Dynamic LAI (FASST + proposed adjustments)".

Parity mode (11/12) ran with a FIXED LAI. This module makes the LAI change
along the simulation, with the rule that FASST already has for low vegetation
(`low_veg_prop` in `module_lowveg.py`), and with adjustments that can be
switched on one by one.

How FASST computes the LAI (what `LaiParams(lai_min, lai_max)` alone gives)
---------------------------------------------------------------------------
    ftg   = 1 - 1.6e-3 (298 - T_ref)^2          T_ref: soil temperature at 0.1 to 0.3 m (K)
    LAI   = lai_min + ftg (lai_max - lai_min)
    LAI   = min(LAI, lai_max)
    if LAI < lai_min and LAI < ilail: LAI = lai_min
    if season < iseason and LAI > ilail: LAI = ilail
    LAI   = 0.5 (LAI_previous_record + LAI)      (not in the first record)

`ilail` and `iseason` are the LAI and the season of the first record. The
season is 1 winter, 2 spring, 3 summer, 4 autumn, from the day of the year
and the hemisphere. `lai_min` and `lai_max` are columns 7 and 6 of
`FASST_defaultvegprop.inp` (laimin and laimax of the vegetation type).
With the default options this module reproduces `low_veg_prop` (checked
against the real function).

Proposed adjustments (all PROPOSALS, off by default, `LaiParams.proposed()`
turns them on). Each one answers a defect that can be shown:

  1. `season_cap=False`. In FASST, a run that starts in a season with a higher
     number than a later one (for example it starts in autumn, 4, in the
     southern hemisphere) caps the LAI at its value of the first record for the
     rest of the run. The LAI then depends on the date the run starts.
  2. `tau_days`. FASST averages each record with the previous one, so the speed
     of the LAI depends on the time step of the record (0.5 per record: a
     factor of 2 between 1 h and 30 min). With `tau_days` the LAI relaxes to its
     target with a time constant in days, whatever the step. The schedule of
     15/01 tests steps of 600, 300, 120 and 60 s, so this matters.
  3. `water_stress_s_crit`. FASST ties the LAI only to the temperature. In a
     shallow substrate the vegetation dries out. The target is multiplied by
     min(1, s / s_crit), with s the relative saturation of the root zone.
  4. The reference depth is min(ref_depth_m, depth / 2) also in the plain
     FASST mode, because a roof with 5 cm has no node at 0.1 to 0.3 m. (This is
     not a switch: it is how the reference temperature is taken in a roof.)

A general, adaptable formula (advisor's guidance of 18/12)
----------------------------------------------------------
The FASST rule has one fixed temperature response, a parabola with its maximum
at 298 K and zeros at 273 K and 323 K, the same for every plant. To adapt it to
a species (native grasses, Dyckia, mosses) the response has to take its own
cardinal temperatures. `temp_response="cardinal"` replaces the parabola by the
beta function of Yan and Hunt (1999), which uses only the minimum, optimum and
maximum temperatures of the species:

    f(T) = (t_max - T) / (t_max - t_opt) * ((T - t_min) / (t_opt - t_min)) ^ ((t_opt - t_min) / (t_max - t_opt))

with f = 1 at t_opt and f = 0 at t_min and at t_max (and outside). With
t_min = 273 K, t_opt = 298 K and t_max = 323 K the exponent is 1 and the
function is exactly 1 - 1.6e-3 (298 - T)^2, the FASST parabola. So the FASST
temperature response is a special case of this one, not a different thing.
The LAI target is then

    LAI_target = lai_min + (lai_max - lai_min) f(T_ref) f_water

and the LAI relaxes to it with a time constant for growth (`tau_days`) and a
longer or shorter one for senescence (`tau_sen_days`). The general formula is
therefore: temperature response with the cardinal temperatures of the species,
times a water factor, relaxed in time. The FASST rule is the special case with
the parabola (cardinal temperatures 273, 298 and 323 K) and the per-record
average. `LaiParams.general()` sets it up.
The cardinal temperatures of the native species are the data that the table of
22/01 has to bring; until then they are inputs, not results.

The numbers in `proposed()` and `general()` (tau_days = 10, s_crit = 0.25) are
first values to be calibrated, not results. They have no data behind them yet.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional


def season_of(doy: int, lat_deg: float) -> int:
    """1 winter, 2 spring, 3 summer, 4 autumn (the numbering of FASST)."""
    doy = int(doy)
    if lat_deg >= 0.0:
        if doy >= 335 or doy <= 80:
            return 1
        if doy <= 151:
            return 2
        if doy <= 243:
            return 3
        return 4
    if doy >= 335 or doy <= 80:
        return 3
    if doy <= 151:
        return 4
    if doy <= 243:
        return 1
    return 2


@dataclass
class LaiParams:
    lai_min: float                      # laimin of the vegetation type (column 7 of the table)
    lai_max: float                      # laimax of the vegetation type (column 6 of the table)
    t_opt_k: float = 298.0              # temperature of maximum growth (FASST)
    t_width: float = 1.6e-3             # 1/K^2 (FASST parabola)
    temp_response: str = "fasst"        # "fasst" (parabola) or "cardinal" (Yan and Hunt beta function)
    t_min_k: Optional[float] = None     # cardinal only: temperature below which there is no growth
    t_max_k: Optional[float] = None     # cardinal only: temperature above which there is no growth
    ref_depth_m: float = 0.2            # depth of the reference temperature (m)
    # proposed adjustments, off by default
    tau_days: Optional[float] = None    # None = FASST, average with the previous record
    tau_sen_days: Optional[float] = None  # time constant when the LAI falls (None = same as tau_days)
    season_cap: bool = True             # True = FASST
    water_stress_s_crit: Optional[float] = None   # None = no water factor
    lai_init: Optional[float] = None    # LAI of the first record (None = the one of the rule)
    lai_floor: float = 1e-3             # the balances divide by LAI (stomatal resistance)

    def __post_init__(self):
        if not (0.0 <= self.lai_min <= self.lai_max):
            raise ValueError("need 0 <= lai_min <= lai_max, got %r and %r" % (self.lai_min, self.lai_max))
        if self.lai_max <= 0.0:
            raise ValueError("lai_max must be > 0")
        if self.t_width <= 0.0 or self.ref_depth_m <= 0.0:
            raise ValueError("t_width and ref_depth_m must be > 0")
        if self.tau_days is not None and self.tau_days <= 0.0:
            raise ValueError("tau_days must be None or > 0")
        if self.tau_sen_days is not None:
            if self.tau_sen_days <= 0.0:
                raise ValueError("tau_sen_days must be None or > 0")
            if self.tau_days is None:
                raise ValueError("tau_sen_days needs tau_days (the FASST average has one speed)")
        if self.temp_response not in ("fasst", "cardinal"):
            raise ValueError("temp_response must be 'fasst' or 'cardinal'")
        if self.temp_response == "cardinal":
            if self.t_min_k is None or self.t_max_k is None:
                raise ValueError("temp_response='cardinal' needs t_min_k and t_max_k")
            if not (self.t_min_k < self.t_opt_k < self.t_max_k):
                raise ValueError("need t_min_k < t_opt_k < t_max_k, got %r, %r, %r"
                                 % (self.t_min_k, self.t_opt_k, self.t_max_k))
        if self.water_stress_s_crit is not None and not (0.0 < self.water_stress_s_crit <= 1.0):
            raise ValueError("water_stress_s_crit must be None or in (0, 1]")
        if self.lai_floor <= 0.0:
            raise ValueError("lai_floor must be > 0")
        if self.lai_init is not None and self.lai_init <= 0.0:
            raise ValueError("lai_init must be None or > 0")

    @classmethod
    def proposed(cls, lai_min: float, lai_max: float, **kw) -> "LaiParams":
        """FASST + the proposed adjustments (values to be calibrated)."""
        base = dict(tau_days=10.0, season_cap=False, water_stress_s_crit=0.25)
        base.update(kw)
        return cls(lai_min, lai_max, **base)

    @classmethod
    def general(cls, lai_min: float, lai_max: float, t_min_k: float, t_opt_k: float,
                t_max_k: float, **kw) -> "LaiParams":
        """General formula: cardinal temperatures of the species, water factor,
        and relaxation in time. The temperatures are inputs of the species."""
        return cls.proposed(lai_min, lai_max, temp_response="cardinal", t_min_k=t_min_k,
                            t_opt_k=t_opt_k, t_max_k=t_max_k, **kw)


class LaiModel:
    """One `update()` per weather record. Keeps the state of the rule
    (`ilail`, `iseason`, previous LAI)."""

    def __init__(self, params: LaiParams, lat_deg: float):
        self.p = params
        self.lat = float(lat_deg)
        self.lai: Optional[float] = None
        self.target: Optional[float] = None
        self.ftg: Optional[float] = None
        self.ilail = 0.0                 # FASST starts it at 0 and sets it in the first record
        self.iseason = 0
        self.n = 0

    def ftg_of(self, t_ref_k: float) -> float:
        """Temperature factor. FASST: 1 - c (T_opt - T)^2 (can be negative).
        Cardinal: the beta function of Yan and Hunt, in [0, 1]."""
        p = self.p
        if p.temp_response == "cardinal":
            if t_ref_k <= p.t_min_k or t_ref_k >= p.t_max_k:
                return 0.0
            a = (p.t_max_k - t_ref_k) / (p.t_max_k - p.t_opt_k)
            b = (t_ref_k - p.t_min_k) / (p.t_opt_k - p.t_min_k)
            return a * b ** ((p.t_opt_k - p.t_min_k) / (p.t_max_k - p.t_opt_k))
        return 1.0 - p.t_width * (p.t_opt_k - t_ref_k) ** 2

    def update(self, t_ref_k: float, doy: int, dt_s: float,
               root_saturation: Optional[float] = None) -> float:
        """LAI of the record. `t_ref_k`: reference soil temperature (K).
        `root_saturation`: relative saturation of the root zone in [0, 1],
        needed only when `water_stress_s_crit` is set."""
        p = self.p
        if dt_s <= 0.0:
            raise ValueError("dt_s must be > 0")
        if p.water_stress_s_crit is not None and root_saturation is None:
            raise ValueError("water_stress_s_crit is set: root_saturation is needed")
        first = self.n == 0
        season = season_of(doy, self.lat)
        if first:
            self.iseason = season

        ftg = self.ftg_of(t_ref_k)
        fw = 1.0
        if p.water_stress_s_crit is not None:
            fw = max(0.0, min(1.0, root_saturation / p.water_stress_s_crit))
        lai = p.lai_min + ftg * fw * (p.lai_max - p.lai_min)
        lai = min(lai, p.lai_max)

        if p.season_cap:
            # FASST, literally
            if lai < p.lai_min and lai < self.ilail:
                lai = p.lai_min
            if first:
                self.ilail = lai
            if season < self.iseason and lai > self.ilail:
                lai = self.ilail
        else:
            lai = max(lai, p.lai_min)
        self.target = lai
        self.ftg = ftg

        if first:
            if p.lai_init is not None:
                lai = p.lai_init
        elif p.tau_days is None:
            lai = 0.5 * (self.lai + lai)                          # FASST
        else:
            tau = p.tau_days
            if lai < self.lai and p.tau_sen_days is not None:
                tau = p.tau_sen_days                               # senescence
            lai = self.lai + (lai - self.lai) * (1.0 - math.exp(-dt_s / (tau * 86400.0)))

        self.lai = max(lai, p.lai_floor)
        self.n += 1
        return self.lai
