"""
ADAPTADOR: o UNICO arquivo que conhece a estrutura interna do FASST em Python.

A FMU (greenroof_fmu.py) so chama:
    a = FasstAdaptador(params, inicio)
    saidas = a.passo(dt, **entradas)

Por baixo esta a `FasstStep` (fasst/fasst_step.py, do Allan): o FASST dividido em
`__init__` (o que o driver faz antes do laco no tempo) e `step()` (um passo do laco).
O adaptador so converte as entradas da FMU (SI) no registro meteorologico do FASST e as
saidas do FASST nas da FMU.

Convencoes do FASST que o adaptador respeita:
  1. CONTORNO INFERIOR. So o original do FASST: fluxo de calor FIXO de 0,15 W/m2 no fundo
     e o lencol freatico como contorno hidrico (contorno="fasst_original"). O fundo acoplado
     a laje (T_laje, q_laje, escoamento) e uma tarefa a parte: contorno="laje" da erro.
  2. METEOROLOGIA DO FIM DO PASSO. O FASST avanca [t, t+dt] com a meteorologia de t+dt.
     O 1o `passo` e o registro inicial (t0): monta o FASST e devolve as saidas de t0. Os
     seguintes recebem a meteorologia do fim de cada passo.
  3. CHUVA. O FASST le lamina por passo [mm/passo]. A FMU recebe taxa [kg/(m2 s)]:
     mm_no_passo = chuva * dt.
  4. PASSO. O FASST e montado com timstep = dt do 1o passo; todo passo seguinte tem que ter
     o mesmo dt (a FasstStep recusa outro).
  5. DATA E SOL. O adaptador conta o tempo a partir de `inicio` e calcula zenite e azimute
     com o `sol_zen` do proprio FASST (no registro inicial quem calcula e o `missing_met`).
"""
import dataclasses
import datetime

from fasst.fasst_step import FasstStep
from fasst.module_radiation import sol_zen


class FasstAdaptador:
    def __init__(self, params, inicio, contorno="fasst_original"):
        """params: FasstParameters (fasst/fasst_step.py). inicio: datetime do 1o registro,
        na hora local do .met (a mesma de `params.timeoffset`)."""
        if contorno != "fasst_original":
            raise NotImplementedError(
                f"contorno={contorno!r}: so 'fasst_original' existe. O fundo acoplado a laje "
                "(T_laje, q_laje, escoamento) ainda nao foi implementado no FASST.")
        self.params = params
        self.inicio = inicio
        self.m = None          # FasstStep, montada no 1o passo (precisa do dt e do 1o registro)
        self.k = 0             # passos ja dados
        self.nc = 0            # subpassos aceitos sem convergir, acumulado ate o passo anterior

    def _registro(self, dt, T_ar, UR, G_sol, L_ceu, vento, chuva, p_atm):
        t = self.inicio + datetime.timedelta(seconds=self.k * dt)
        prec = chuva * dt                                       # kg/m2s -> mm/passo
        r = dict(YEAR=t.year, DOY=t.timetuple().tm_yday, HR=t.hour, MIN=t.minute,
                 TMP=T_ar - 273.15, RH=UR * 100.0, WS=vento, TSOL=G_sol, IR=L_ceu,
                 AP=p_atm / 100.0,                              # Pa -> mbar
                 PREC=prec, PREC2=0.0, PT2=1)
        # ponytail: precipitacao sempre liquida (PT=2); neve exige PT/PREC2 vindos do mestre
        if prec > 1e-4:
            r["PT"] = 2
        if self.m is not None:      # no registro inicial o missing_met calcula o sol
            r["ZEN"], r["AZ"] = sol_zen(self.m.state, r["YEAR"], r["DOY"], r["HR"], r["MIN"])
        return r

    def passo(self, dt, T_ar, UR, G_sol, L_ceu, vento, chuva, p_atm):
        """Entradas em SI: T_ar [K], UR [0-1], G_sol e L_ceu [W/m2], vento [m/s],
        chuva [kg/(m2 s)], p_atm [Pa]. Devolve T_sub [K], theta [m3/m3], LE [W/m2, >0 =
        evaporacao], T_folha [K], n_nao_conv (subpassos do FASST, neste passo, em que o Newton
        do perfil saiu sem convergir; ver NewProfileState.saidas_newton) e a data do registro
        (Year, JD, Hr, M)."""
        r = self._registro(dt, T_ar, UR, G_sol, L_ceu, vento, chuva, p_atm)
        if self.m is None:
            p = dataclasses.replace(self.params, timstep=dt / 3600.0)
            self.m = FasstStep(p, r)
            s = self.m.step(None)
        else:
            s = self.m.step(r, dt_hours=dt / 3600.0)
        self.k += 1
        nc = sum(self.m.fm.profile.saidas_newton[1:])
        nc, self.nc = nc - self.nc, nc
        return dict(T_sub=s["Grtemp"], theta=s["Grmoistv"], LE=-s["LHeat"],
                    T_folha=s["LVegTmp"], n_nao_conv=float(nc),
                    Year=s["Year"], JD=s["JD"], Hr=s["Hr"], M=s["M"])
