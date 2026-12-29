"""fasst_step.py: FasstStep, FASST as an object with `__init__` and `step()`.

Schedule item of 19/11: "Write the __init__: parameters, mesh and initial
condition", and of 27/11: "step()". This file has the parameter classes, the
`__init__` (validated bit by bit against the driver) and `step()` (written on
04/12 on top of the final `fasst_main.py` of the main branch).

What `__init__` does
--------------------
It is the "BEFORE THE LOOP" part that was marked in `fasst_driver_marcado.py`:
everything `main()` in `fasst_driver.py` builds before the loop
`for state.iw in range(state.istart, state.iend + 1)` (STEP 1 to STEP 4).
Instead of reading `fassti.inp` and the `.met` file, it receives the same
values as arguments:

  STEP 1 (fassti.inp)    -> `FasstParameters` (surface, soil layers,
                            vegetation, snow/ice, initial temperature and
                            moisture). Same conversions and checks as the
                            driver (`sloper`, 0.98 limit on foliage density,
                            null `ilai`/`iclump`, K = C + TREF...).
  STEP 2 (.met header)   -> fields `lat`, `lon`, `elev`, `timeoffset`,
                            `timstep`, `mflag`, `iheight` of `FasstParameters`
                            (`iheight` <= 0 becomes 2 m, as in fasst_driver.py).
  STEP 3 (tables, arrays)-> opens FASST_defaultlayerprop.inp (unit30) and
                            FASST_defaultvegprop.inp (unit31), and
                            fasstusersoil.inp (unit90) only if some layer is
                            `-1`, and allocates the series (`allocate_run_arrays`).
  STEP 4 (before loop)   -> creates `OpenWaterState`/`FasstMainState`, zeroes
                            the parameters, stores the FIRST weather record,
                            zeroes `code1..code5`, `first_loop`, `sdensi`,
                            `phie`, `oldsd`, `oldhi` and calls `initsurface`
                            (mesh + initial condition).

Deliberate differences from the driver
--------------------------------------
1. The weather does not come from a whole file: `__init__` receives only the
   first record (`initial_weather`), which `initsurface` needs (initial snow,
   `met(istart, ip_sd)`). While `initsurface` runs the series has 1 record
   (`state.iend = state.istart`), afterwards `iend` becomes the series
   capacity (`max_steps`).
2. The series (`state.met`, `state.dmet1`, ...) are allocated with
   `max_steps` rows, because the FMU does not know how many steps there will
   be (in the driver, `maxlines = iend + mtsteps`). `step()` raises
   `RuntimeError` at step `max_steps + 1`. With `iend = max_steps` (the
   default, `open_ended=False`) the last `MOVERLAP - 1` steps run the
   end-of-run logic of `step6` in `fasst_main.py` (`read_old_data`, mode 2,
   which changes `phie`), exactly as the driver does. With
   `open_ended=True`, `iend = max_steps + MOVERLAP` and that logic never runs
   (the FMU has no "last step"). The arrays get `MOVERLAP + 1` extra rows so
   `dmet1(iw + 1, .)` in `new_profile` stays inside them.
3. Only single point, land (`water_flag == 0`), no hot start
   (`infer_test == 0`) and FASST default vegetation types
   (`biome_source == 0`). The open water branches (types 13 to 15, soil layer
   26), MODIS/UMD and multipoint are not part of the FMU, and asking for one
   of them raises `ValueError` instead of continuing silently.
4. No output file is opened (`nprint = sprint = 0`, no units
   2, 3, 24, 28, 55, 17, 18). `state.unit10` (the "inferred data" messages
   the driver writes to `inferred.out`) is an `io.StringIO`.
5. The tables are closed at the end of `__init__`: only `initprofile` and
   `initsurface` read them.
6. Vegetation tables: `initsurface.py` (`_read_table_lines`) and
   `module_canopy.py` (`_read_veg_table_row`) used to raise
   `NotImplementedError`, and now read `state.unit31`. Without this no
   vegetation can be initialized.

What `step()` does
------------------
One call = one iteration of the driver loop body (fasst_driver.py 2116-2121):
`prepare_met_record` for the weather of the step, `state.iw = iw`, then
`fasst_main(...)`, then it keeps the `intent(inout)` values for the next call.
The previous record (`iw - 1`) is already in the series, nothing is copied.
It returns a dictionary with the outputs, named like the columns of the
output files of `write_outputs.py` (see `FasstStep.OUTPUTS`).

What is NOT here
----------------
- Missing data filling record by record. The driver does it ONCE for the whole
  series, inside `initsurface` (`missing_met`). `step()` only converts the
  record it receives, so the caller has to give the columns the model needs.
  `step()` demands the date, T_ar (`TMP`), UR (`RH`), vento (`WS`), chuva
  (`PREC`), G_sol (`TSOL`), L_ceu (`IR`) and `AP`, and raises `ValueError`
  otherwise. To match the driver bit by bit (Grayling, 648 h) `ZEN`, `AZ`,
  `PREC2`, `PT` and `PT2` were also needed, and with rain or snow more
  columns may be needed (not tested). Which inputs the FMU really has is a
  decision of the advisor.
- The FMU unit conversion (outputs come in the units of the output files:
  temperatures in K, `LHeat` in W/m^2, moisture as stored in the state).
- Interpolation of the vegetation output inside the step (`vegint` of
  `write_outputs`): outputs are at the model time step.
"""

from __future__ import annotations

import io
import os
from dataclasses import dataclass, field
from typing import Mapping, Optional, Sequence, Tuple, Union

import numpy as np

from .constants import EPS, MAXCOL, MAXL, MAXN, MOVERLAP, NCLAYERS, PI, SPFLAG, TREF
from .fasst_driver import MET_COL, _aint, _anint, allocate_run_arrays
from .fasst_main import FasstMainState, fasst_main
from .functions import map_usda_soiltype_to_uscs
from .indices import MetCol
from .initsurface import initsurface
from .open_water import OpenWaterState
from .state import FasstState
from .zerovars import zero_mxl_params, zero_parameters

# table files that `__init__` opens (driver names, fasst_driver.py STEP 3).
# The driver opens them in the working directory, here they are in `tables_dir`.
SOIL_TABLE = "FASST_defaultlayerprop.inp"      # unit30
VEG_TABLE = "FASST_defaultvegprop.inp"         # unit31
USER_SOIL_TABLE = "fasstusersoil.inp"          # unit90 (driver default)


# ---------------------------------------------------------------------------
# parameters (what the driver reads from fassti.inp and the .met header)
# ---------------------------------------------------------------------------
@dataclass
class SoilLayer:
    """One soil layer of `fassti.inp` (`state.soiltype[i]`, `state.lthick[i]`).

    `soil_type`: USCS (< 100), USDA (>= 100, converted as in the driver) or -1
    (user soil, with a `user_name` of up to 4 letters in
    `fasstusersoil.inp`). 26 (water) is not accepted.
    """
    soil_type: int
    thickness: float                       # m
    user_name: Optional[str] = None        # only for soil_type == -1


@dataclass
class LowVegetation:
    """Low vegetation of `fassti.inp` (`vegl_type`, `isigfl`, `iepf`, `ifola`,
    `ihfol`). `veg_type = 0` means no low vegetation. `None` means not given:
    the field keeps the value that `zero_parameters` leaves (sentinel), like a
    null item in the control file."""
    veg_type: int = 0
    density: Optional[float] = None         # isigfl: initial foliage density (0-1, capped at 0.98)
    emissivity: Optional[float] = None      # iepf
    absorptivity: Optional[float] = None    # ifola (1 - albedo)
    height_cm: Optional[float] = None       # ihfol


@dataclass
class CanopyLayer:
    """One of the `NCLAYERS` (3) canopy layers of the high vegetation
    (the 8 columns of each record of `fassti.inp`, fasst_driver.py STEP 1)."""
    leaf_type: Optional[float] = None       # ifoliage_type
    lai: Optional[float] = None             # ilai (0 becomes 0.5)
    clump: Optional[float] = None           # iclump (0 becomes 1e-2)
    thickness: Optional[float] = None       # idzveg
    reflectance: Optional[float] = None     # irho
    transmittance: Optional[float] = None   # itau
    absorptivity: Optional[float] = None    # ialp; no effect: the layers absorb longwave with `emissivity`
    emissivity: Optional[float] = None      # ieps


@dataclass
class HighVegetation:
    """High vegetation (trees): `vegh_type`, `izh`, `isigfh` and the 3 layers."""
    veg_type: int = 0
    canopy_height_m: Optional[float] = None      # izh
    density: Optional[float] = None              # isigfh (0-1, capped at 0.98; 999 = vegetation table); required
    layers: Sequence[CanopyLayer] = field(default_factory=list)


@dataclass
class FasstParameters:
    """Everything the driver reads from `fassti.inp` (STEP 1) and from the
    `.met` header (STEP 2), plus what the FMU has to decide by itself."""

    # --- .met header (fasst_driver.py STEP 2)
    lat: float = 0.0                 # degrees
    lon: float = 0.0                 # degrees (mlong)
    elev: float = 0.0                # m
    timeoffset: float = 0.0          # offset from zulu (h)
    timstep: float = 1.0             # interval between weather records (h)
    iheight: float = 2.0             # instrument height (m), <= 0 becomes 2
    mflag: float = -999.0            # missing data sentinel

    # --- surface (fassti.inp)
    slope_deg: float = 0.0           # slope_fasst
    aspect_deg: float = 0.0          # aspect
    roughness: float = 0.0           # rough (m), 0 = initsurface picks it from the soil type
    gwl: float = -1.0                # water table, < 0 = initprofile computes it

    # --- profile
    layers: Sequence[SoilLayer] = field(default_factory=list)
    initial_temperatures: Sequence[Tuple[float, float]] = ()   # (depth m, C)
    initial_moistures: Sequence[Tuple[float, float]] = ()      # (depth m, fraction)
    snow_m: float = 0.0              # hsaccum
    snow_water_equiv_m: float = 0.0  # iswe
    ice_m: float = 0.0               # hi

    # --- vegetation
    low_veg: LowVegetation = field(default_factory=LowVegetation)
    high_veg: HighVegetation = field(default_factory=HighVegetation)

    # --- control
    mgap: float = 0.0                # data gap (h) that `missing_met` interpolates
    frozen: int = 0                  # `frozen` argument of fasst_main
    vitd_index: int = 1
    mstflag: int = 1                 # 0 = AFWA product, 1 = other
    tables_dir: str = "."            # where the FASST_*.inp files are
    user_soil_file: str = USER_SOIL_TABLE
    max_steps: int = 8784            # series capacity (1 hourly year)
    open_ended: bool = False         # True: never run the end-of-run logic (FMU)

    # --- mesh. With the defaults the profile is the original FASST one, so the
    # result is the same as the driver's. For a green roof, of any depth, use
    # `min_depth_m = 0`: the profile ends at the sum of the layers (no stretch
    # to 2 m) and the mesh adapts to that depth by itself (`mesh_dz0_m` None =
    # automatic, `min_deltat_s` None = the original 300 s, see `initprofile.py`).
    min_depth_m: float = 2.0                  # minimum total depth (m), 0 = none
    mesh_dz0_m: Optional[float] = None        # base spacing dz0*(2i-3) (m), None = automatic
    min_deltat_s: Optional[float] = None      # floor of the internal time step (s), None = 300


# ---------------------------------------------------------------------------
# one weather record (the conversion the driver does record by record)
# ---------------------------------------------------------------------------
def prepare_met_record(weather: Mapping[Union[str, int], float],
                       mflag: float) -> np.ndarray:
    """Build ONE row of `state.met` (indices 1..MAXCOL) as the driver does.

    `weather`: dictionary with `MetCol` names (e.g. "TMP", "RH", "TSOL") or
    the `MetCol` members themselves. Missing columns get `mflag` (missing
    data: the `missing_met` called by `initsurface` infers them).

    Reproduces, from `fasst_driver.py`:
      * lines 1692-1693: each of the 32 columns read goes through
        `anint(x, 15)` (columns 33-35 stay as they are),
      * lines 1696-1699: without precipitation (`PREC`/`PREC2` <= 1e-4) the
        type `PT`/`PT2` becomes 1,
      * lines 2077-2083: zenith above 90 degrees zeroes `TSOL`, `DIR`,
        `DIF` and `UPSOL` (only if the zenith is not the sentinel),
      * lines 2085-2092: `UPSOL` greater than `TSOL` (or < eps) becomes
        missing data (`mflag`).
    """
    row = np.full(MAXCOL + 1, float(mflag), dtype=np.float64)
    row[0] = 0.0
    for key, value in weather.items():
        col = MetCol[key.upper()] if isinstance(key, str) else MetCol(key)
        row[int(col)] = float(value)

    # lines 1692-1693: quantize the 32 columns read (the others stay)
    mflag_q = _anint(mflag, 10)
    for k in range(1, MET_COL + 1):
        row[k] = _anint(row[k], 15)
    for k in range(MET_COL + 1, MAXCOL + 1):
        row[k] = mflag_q

    # lines 1696-1699
    if row[MetCol.PREC] <= 1e-4:
        row[MetCol.PT] = 1
    if row[MetCol.PREC2] <= 1e-4:
        row[MetCol.PT2] = 1

    # lines 2077-2083
    if (_aint(abs(row[MetCol.ZEN] - mflag_q) * 1e5) * 1e-5 > EPS
            and abs(row[MetCol.ZEN]) > abs(9e1)):
        row[MetCol.TSOL] = 0.0
        row[MetCol.DIR] = 0.0
        row[MetCol.DIF] = 0.0
        row[MetCol.UPSOL] = 0.0

    # lines 2085-2092
    if _aint(abs(row[MetCol.UPSOL] - mflag_q) * 1e5) * 1e-5 > EPS:
        if (row[MetCol.UPSOL] - row[MetCol.TSOL] > EPS
                or row[MetCol.UPSOL] < EPS):
            row[MetCol.UPSOL] = mflag_q
    return row


# ---------------------------------------------------------------------------
# FasstStep
# ---------------------------------------------------------------------------
class FasstStep:
    """Single point FASST (land) as an object: `__init__` builds the initial
    state, `step()` advances one time step and returns the outputs."""

    # name -> (where it comes from, unit). Names follow the columns of the
    # output files of `write_outputs.py` (unit 2 main, 24 fluxes, 28 vegetation).
    OUTPUTS = {
        "Grtemp":   ("met[TSOIL], temperature of the top node", "K"),
        "Grmoistv": ("surfmoist + surfice", "as stored in the state"),
        "Grmoistm": ("surfmoistp + surficep", "as stored in the state"),
        "Snow":     ("met[SD], snow depth", "m"),
        "Ice":      ("met[HI], ice thickness", "m"),
        "SDown":    ("sdown", "W/m^2"),
        "SUp":      ("sup", "W/m^2"),
        "IRdown":   ("irdown", "W/m^2"),
        "IRup":     ("irup", "W/m^2"),
        "LHeat":    ("lheat, ground latent heat", "W/m^2"),
        "SHeat":    ("sheat", "W/m^2"),
        "PHeat":    ("pheat1", "W/m^2"),
        "CHeat":    ("cheat", "W/m^2"),
        "CHeat1":   ("cheat1", "W/m^2"),
        "Sum":      ("evap_heat", "W/m^2"),
        "MlTmp":    ("tmelt", "K"),
        "SurfTmp":  ("tt", "K"),
        "LVegTmp":  ("ft, low vegetation temperature (mflag without it)", "K"),
        "LVegEms":  ("surfemisf", "-"),
        "LVegEvp":  ("lheatf / lhes", "kg/m^2*s"),
        "CTopTmp":  ("canopy_temp[1]", "K"),
        "CMTmp":    ("canopy_temp[2]", "K"),
        "CLTmp":    ("canopy_temp[3]", "K"),
        "CAvEms":   ("surfemisc", "-"),
        "CTotEvp":  ("cevap", "kg/m^2*s"),
        "GrEvp":    ("lheat / lhes", "kg/m^2*s"),
        "ATTmp":    ("airt[1], air above the canopy", "K"),
        "ASTmp":    ("airt[2], air below the canopy", "K"),
    }

    # columns that `step()` demands in each weather record
    REQUIRED_WEATHER = ("YEAR", "DOY", "HR", "MIN", "TMP", "RH", "WS", "PREC",
                        "TSOL", "IR", "AP")

    def __init__(self, params: FasstParameters,
                 initial_weather: Mapping[Union[str, int], float]):
        p = params
        self._validate(p, initial_weather)

        state = FasstState()
        # mesh options read by `initprofile` (optional attributes of the state)
        state.min_depth = float(p.min_depth_m)
        state.mesh_dz0 = None if p.mesh_dz0_m is None else float(p.mesh_dz0_m)
        state.min_deltat = None if p.min_deltat_s is None else float(p.min_deltat_s)

        # ---------------- STEP 1: fassti.inp (fasst_driver.py 1041-1070) ----
        # These fields are read BEFORE `zero_parameters`, which keeps them.
        state.infer_test = 0
        state.single_multi_flag = 0
        state.mgap = float(p.mgap)
        state.oldpos = 1
        state.istart = 1
        state.gwl = float(p.gwl)
        state.mstflag = int(p.mstflag)

        zp = zero_parameters(state)
        lcount = zp.lcount
        sname = zp.sname
        ttest = zp.ttest
        mtest = zp.mtest
        nt0 = zp.nt0
        nm0 = zp.nm0

        state.vitd_index = int(p.vitd_index)
        state.slope_fasst = float(p.slope_deg)
        state.aspect = float(p.aspect_deg)
        state.sloper = max(0.0, min(1.57, state.slope_fasst * PI / 1.8e2))
        state.sloper = _anint(state.sloper, 20)
        state.rough = float(p.roughness)
        state.water_flag = 0

        state.hsaccum = float(p.snow_m)
        state.iswe = float(p.snow_water_equiv_m)
        state.hi = float(p.ice_m)

        self._apply_low_veg(state, p.low_veg)
        self._apply_high_veg(state, p.high_veg)

        # soil layers (1365-1394)
        state.nlayers = len(p.layers)
        for i, layer in enumerate(p.layers, start=1):
            state.soiltype[i] = int(layer.soil_type)
            state.lthick[i] = float(layer.thickness)
            if abs(state.soiltype[i]) < 100:
                state.sclass[i] = "USCS"
            else:
                state.sclass[i] = "USDA"
                if state.soiltype[i] > 0:
                    state.soiltype[i] = map_usda_soiltype_to_uscs(state.soiltype[i] - 100)
                else:
                    state.soiltype[i] = -(abs(state.soiltype[i]) - 100)
            if state.soiltype[i] == -1:
                lcount = i
                sname[i] = (layer.user_name or "")[:4]     # character(len=4)

        # initial temperatures and moistures (1511-1542)
        if len(p.initial_temperatures) > 0:
            ttest = "y"
            nt0 = len(p.initial_temperatures)
            for j, (z, t_c) in enumerate(p.initial_temperatures, start=1):
                state.zti[j] = float(z)
                state.tm[j] = float(t_c)
                state.tm[j] = state.tm[j] + TREF        # K
        else:
            ttest = "n"
        if len(p.initial_moistures) > 0:
            mtest = "y"
            nm0 = len(p.initial_moistures)
            for j, (z, th) in enumerate(p.initial_moistures, start=1):
                state.zm[j] = float(z)
                state.sm[j] = float(th)
        else:
            mtest = "n"

        surfdepth = 5e-2                                # fasst_driver.py 1553

        # ---------------- STEP 2: .met header (1572-1593) -------------------
        state.ncols = MET_COL
        state.met_count = 1
        state.lat = _anint(float(p.lat), 10)
        state.mlong = _anint(float(p.lon), 10)
        state.elev = _anint(float(p.elev), 10)
        state.timeoffset = float(p.timeoffset)
        state.timstep = _anint(float(p.timstep), 10)
        state.mflag = _anint(float(p.mflag), 10)
        state.iheight = float(p.iheight)
        if state.iheight < EPS:                         # in practice: <= 0
            state.iheight = 2e0
        state.iheight = _anint(state.iheight, 10)
        state.dstart = 2                                # 1632-1636 (timstep != 3 or 1 site)

        # the series has 1 record while `initsurface` runs, afterwards the
        # capacity (difference 1 of the module docstring)
        capacity = int(p.max_steps)
        state.iend = state.istart

        # ---------------- STEP 3: tables and arrays (1714-2018) -------------
        # `unit10` ("inferred.out" in the driver): inferred data messages.
        state.unit10 = io.StringIO()
        opened = []
        try:
            state.unit30 = self._open(p.tables_dir, SOIL_TABLE, opened)
            state.unit31 = self._open(p.tables_dir, VEG_TABLE, opened)
            if lcount != 0:
                state.unit90 = self._open(p.tables_dir, p.user_soil_file, opened)
            # open_ended: extra rows, so that `iend` can sit MOVERLAP rows
            # beyond the last step the FMU accepts
            state.maxlines = capacity + (MOVERLAP + 1 if p.open_ended else 0)
            allocate_run_arrays(state)

            # ---------------- STEP 4: before the loop (2044-2112) -----------
            ow = OpenWaterState()
            fm = FasstMainState(snow=ow.snow, canopy=ow.canopy, alb=ow.alb,
                                lowveg=ow.lowveg)

            zero_mxl_params(state)          # after the allocation, never before

            state.met[1, :] = prepare_met_record(initial_weather, state.mflag)
            # `missing_met` (called by `initsurface`) fills the missing data of
            # record 1 by copying record 2. In the driver record 2 is real data
            # or `mflag`. Here it is not known yet, so it is `mflag` (and not
            # the 0 of `allocate_run_arrays`), otherwise a missing column of
            # record 1 (AP, for instance) would become 0 instead of being
            # inferred.
            if capacity >= 2:
                state.met[2, 1:MAXCOL + 1] = state.mflag

            code1 = 0
            code2 = 0
            code3 = 0
            code4 = 0
            code5 = 0
            first_loop = 0
            sdensi = 0e0
            phie = 0e0
            oldsd = 0e0
            oldhi = 0e0
            pdens = 0e0

            nprint = 0
            sprint = 0
            (nstr_flag, code1, phie, pdens, oldsd, oldhi, sdensi,
             mtest, nt0, nm0) = initsurface(
                state, nt0, nm0, nprint, sprint, sname, ttest,
                mtest, code1, phie, pdens, oldsd, oldhi, sdensi)
        finally:
            for f in opened:
                f.close()
            state.unit30 = state.unit31 = None
            if lcount != 0:
                state.unit90 = None

        state.iend = capacity + (MOVERLAP if p.open_ended else 0)

        # ---------------- state that step() will use ------------------------
        self.state = state
        self.fm = fm
        self.ow = ow
        self.params = p
        self.nprint = nprint
        self.sprint = sprint
        self.frozen = int(p.frozen)
        self.surfdepth = surfdepth
        self.nstr_flag = nstr_flag
        self.code1 = code1
        self.code2 = code2
        self.code3 = code3
        self.code4 = code4
        self.code5 = code5
        self.first_loop = first_loop
        self.sdensi = sdensi
        self.phie = phie
        self.pdens = pdens
        self.oldsd = oldsd
        self.oldhi = oldhi
        self.n_steps = 0                    # steps already taken by step()
        self.last_outputs = None            # dictionary of the last step()

    # ------------------------------------------------------------------
    def inference_log(self) -> str:
        """What the driver would write to `inferred.out` (`state.unit10`)."""
        return self.state.unit10.getvalue()

    # ------------------------------------------------------------------
    def step(self, weather: Optional[Mapping[Union[str, int], float]] = None,
             dt_hours: Optional[float] = None) -> dict:
        """Advance ONE time step (one turn of the driver loop) and return the
        outputs of that step.

        `weather`: dictionary like `initial_weather` (names or `MetCol`
        members), with the record of THIS step. In the first call it may be
        `None` (the record already stored by `__init__`, which keeps what
        `initsurface` did to it). If it is given in the first call, it has
        to be the same as `initial_weather` in the required columns.
        `dt_hours`: optional, interval of this call. It has to be equal to
        `timstep` of `__init__`, because the model was built for that step.

        Returns a dictionary: `iw`, the date (`Year`, `JD`, `Hr`, `M`) and the
        entries of `FasstStep.OUTPUTS`. The same dictionary stays in
        `self.last_outputs`.
        """
        st = self.state
        capacity = int(self.params.max_steps)
        if self.n_steps >= capacity:
            raise RuntimeError(
                "series exhausted: max_steps = %d steps already taken "
                "(build the object with a larger max_steps)" % capacity)
        if dt_hours is not None and abs(float(dt_hours) - float(st.timstep)) > 1e-9:
            raise ValueError("dt_hours = %r, but the model was built with "
                             "timstep = %r h" % (dt_hours, float(st.timstep)))

        iw = st.istart + self.n_steps
        if weather is None:
            if self.n_steps != 0:
                raise ValueError("step() needs the weather of the step "
                                 "(None is only accepted in the first call)")
        else:
            self._check_weather(weather)
            row = prepare_met_record(weather, st.mflag)
            if self.n_steps == 0:
                # the first record is the one `initsurface` already worked on
                for col in self.REQUIRED_WEATHER:
                    k = int(MetCol[col])
                    if abs(row[k] - st.met[iw, k]) > 1e-9:
                        raise ValueError(
                            "first step(): %s = %r differs from initial_weather "
                            "(%r). Pass the same weather or None."
                            % (col, row[k], st.met[iw, k]))
            else:
                st.met[iw, :] = row

        st.iw = iw
        (self.code2, self.code3, self.code4, self.code5, self.first_loop,
         self.phie, self.pdens, self.oldsd, self.oldhi) = fasst_main(
            st, self.fm, self.nprint, self.sprint, self.frozen, self.nstr_flag,
            self.sdensi, self.surfdepth, self.code2, self.code3, self.code4,
            self.code5, self.first_loop, self.phie, self.pdens, self.oldsd,
            self.oldhi)
        self.n_steps += 1
        self.last_outputs = self._outputs(iw)
        return self.last_outputs

    def _check_weather(self, weather):
        by_name = {}
        for key, value in weather.items():
            col = MetCol[key.upper()] if isinstance(key, str) else MetCol(key)
            by_name[col.name] = value
        missing = [c for c in self.REQUIRED_WEATHER if c not in by_name]
        if missing:
            raise ValueError("weather without the required columns: %s"
                             % ", ".join(missing))
        if float(by_name["PREC"]) > 1e-4 and "PT" not in by_name:
            raise ValueError("precipitation without its type (column PT)")

    def _outputs(self, iw: int) -> dict:
        """Outputs of step `iw`, from the state (what `write_outputs` prints,
        without the file formatting and without the vegetation interpolation)."""
        st = self.state
        met = st.met

        def div(x, y):                       # IEEE division, like write_outputs `_fdiv`
            x, y = float(x), float(y)
            if y == 0.0:
                return float("nan") if (x == 0.0 or x != x) else (
                    float("inf") if x > 0 else float("-inf"))
            return x / y

        return {
            "iw": iw,
            "Year": int(met[iw, MetCol.YEAR]), "JD": int(met[iw, MetCol.DOY]),
            "Hr": int(met[iw, MetCol.HR]), "M": int(met[iw, MetCol.MIN]),
            "Grtemp": float(met[iw, MetCol.TSOIL]),
            "Grmoistv": float(st.surfmoist[iw] + st.surfice[iw]),
            "Grmoistm": float(st.surfmoistp[iw] + st.surficep[iw]),
            "Snow": float(met[iw, MetCol.SD]),
            "Ice": float(met[iw, MetCol.HI]),
            "SDown": float(st.sdown[iw]), "SUp": float(st.sup[iw]),
            "IRdown": float(st.irdown[iw]), "IRup": float(st.irup[iw]),
            "LHeat": float(st.lheat[iw]), "SHeat": float(st.sheat[iw]),
            "PHeat": float(st.pheat1[iw]), "CHeat": float(st.cheat[iw]),
            "CHeat1": float(st.cheat1[iw]), "Sum": float(st.evap_heat[iw]),
            "MlTmp": float(st.tmelt[iw]), "SurfTmp": float(st.tt[iw]),
            "LVegTmp": float(st.ft[iw]), "LVegEms": float(st.surfemisf[iw]),
            "LVegEvp": div(st.lheatf[iw], st.lhes[iw]),
            "CTopTmp": float(st.canopy_temp[1, iw]),
            "CMTmp": float(st.canopy_temp[2, iw]),
            "CLTmp": float(st.canopy_temp[3, iw]),
            "CAvEms": float(st.surfemisc[iw]), "CTotEvp": float(st.cevap[iw]),
            "GrEvp": div(st.lheat[iw], st.lhes[iw]),
            "ATTmp": float(st.airt[1, iw]), "ASTmp": float(st.airt[2, iw]),
        }

    # ------------------------------------------------------------------
    @staticmethod
    def _open(folder, name, opened):
        path = os.path.join(folder, name)
        try:
            f = open(path, "r")
        except OSError as err:
            raise FileNotFoundError(
                "FasstStep: could not open the table %s (%s)" % (path, err)) from err
        opened.append(f)
        return f

    @staticmethod
    def _validate(p: FasstParameters, initial_weather):
        """Same `_stop(...)` checks as the driver (STEP 1), plus the refusal
        of the branches the FMU does not use."""
        if p.slope_deg > 90.0:
            raise ValueError("Slope can not be greater than 90")
        if abs(p.aspect_deg) > 360.0:
            raise ValueError("Aspect can not be greater than +/-360")
        if p.snow_m < 0.0:
            raise ValueError("Initial snow depth can not be less than 0")
        if p.snow_water_equiv_m < 0.0:
            raise ValueError("Initial snow water equivalent can not be less than 0")
        if p.ice_m < 0.0:
            raise ValueError("Initial ice thickness can not be less than 0")
        if p.timstep <= 0.0:
            raise ValueError("timstep must be > 0 (hours between records)")
        if p.max_steps < 1:
            raise ValueError("max_steps must be >= 1")

        n = len(p.layers)
        if n < 1 or n > MAXL:
            raise ValueError("number of soil layers must be between 1 and %d" % MAXL)
        for layer in p.layers:
            if layer.soil_type == 26:
                raise ValueError("water layer (type 26): open water is not part of the FMU")
            if layer.soil_type == -1 and not layer.user_name:
                raise ValueError("a layer of type -1 needs user_name")
        for z, t_c in p.initial_temperatures:
            if abs(t_c) > 100.0:
                raise ValueError("Measured soil temperatures out of range")
        for z, th in p.initial_moistures:
            if th > 1.0:
                raise ValueError("Measured soil moistures out of range")
        if len(p.initial_temperatures) > MAXN or len(p.initial_moistures) > MAXN:
            raise ValueError("too many initial temperatures/moistures (max %d)" % MAXN)

        if p.min_depth_m < 0.0:
            raise ValueError("min_depth_m must be >= 0 (0 = no minimum depth)")
        if p.mesh_dz0_m is not None and not (1e-4 <= p.mesh_dz0_m <= 5e-2):
            raise ValueError("mesh_dz0_m must be None or between 1e-4 and 5e-2 m (original: 1.5e-2)")
        if p.min_deltat_s is not None and p.min_deltat_s <= 0.0:
            raise ValueError("min_deltat_s must be None or > 0")

        for name, veg_type in (("low_veg", p.low_veg.veg_type), ("high_veg", p.high_veg.veg_type)):
            if veg_type >= 1000:
                raise ValueError("%s: MODIS/UMD types (>= 1000) are not part of the FMU" % name)
        if p.low_veg.veg_type in (13, 14, 15):
            raise ValueError("low_veg 13-15 (swamp/water) turns the point into water: outside the FMU")
        if p.high_veg.veg_type in (14, 15):
            raise ValueError("high_veg 14-15 (water/ocean): outside the FMU")
        if len(p.high_veg.layers) > NCLAYERS:
            raise ValueError("high_veg.layers: at most %d" % NCLAYERS)

        for required in ("YEAR", "DOY", "HR", "MIN"):
            if not any((isinstance(k, str) and k.upper() == required) or
                       (not isinstance(k, str) and int(k) == int(MetCol[required]))
                       for k in initial_weather):
                raise ValueError("initial_weather needs %s (date of the first record)" % required)

    # ------------------------------------------------------------------
    @staticmethod
    def _apply_low_veg(state, v: LowVegetation):
        """fasst_driver.py 1179-1273 (biome_source == 0)."""
        state.vegl_type = int(v.veg_type)
        if state.vegl_type == 0:
            return
        state.veg_flagl = 1
        # biome_source == 0: new_vtl = vegl_type. Only the `new_vtl > 0`
        # branch changes nothing, and `<= 0` zeroes the type
        state.new_vtl = state.vegl_type - state.biome_source
        if state.new_vtl <= 0:
            state.vegl_type = 0
            state.veg_flagl = 0

        if v.density is not None:
            state.isigfl = float(v.density)
        if state.isigfl > 0.98 and abs(_aint(state.isigfl - SPFLAG, 5)) > EPS:
            state.isigfl = 0.98
        if v.emissivity is not None:
            state.iepf = float(v.emissivity)
        if v.absorptivity is not None:
            state.ifola = float(v.absorptivity)
        if v.height_cm is not None:
            state.ihfol = float(v.height_cm)

        if abs(state.isigfl) <= EPS:
            state.vegl_type = 0
            state.veg_flagl = 0
        if state.vegl_type == 12:                       # ice cap
            state.veg_flagl = 0

    @staticmethod
    def _apply_high_veg(state, v: HighVegetation):
        """fasst_driver.py 1275-1363 (biome_source == 0)."""
        state.vegh_type = int(v.veg_type)
        if state.vegh_type == 0:
            return
        state.veg_flagh = 1
        state.new_vth = max(0, state.vegh_type - state.biome_source)
        if state.new_vth <= 0:
            state.vegh_type = 0
            state.veg_flagh = 0

        if v.density is None and state.vegh_type != 0:
            raise ValueError("HighVegetation: informe density (0 a 1, ou 999 para a fração da tabela de vegetação); "
                             "sem ela o dossel ficava desligado sem aviso")
        if v.canopy_height_m is not None:
            state.izh = float(v.canopy_height_m)
        state.isigfh = float(v.density or 0.0)
        if state.isigfh > 0.98 and abs(_aint(state.isigfh - SPFLAG, 5)) > EPS:
            state.isigfh = 0.98

        fields = (("ifoliage_type", "leaf_type"), ("ilai", "lai"),
                  ("iclump", "clump"), ("idzveg", "thickness"),
                  ("irho", "reflectance"), ("itau", "transmittance"),
                  ("ialp", "absorptivity"), ("ieps", "emissivity"))
        for j in range(1, NCLAYERS + 1):
            layer = v.layers[j - 1] if j - 1 < len(v.layers) else CanopyLayer()
            for state_field, layer_field in fields:
                value = getattr(layer, layer_field)
                if value is not None:
                    getattr(state, state_field)[j] = float(value)
            if abs(state.ilai[j]) <= EPS:
                state.ilai[j] = 0.5
            if abs(state.iclump[j]) <= EPS:
                state.iclump[j] = 1e-2

        if abs(state.isigfh) <= EPS:
            state.vegh_type = 0
            state.veg_flagh = 0
        if state.vegh_type == 12:
            state.veg_flagh = 0
