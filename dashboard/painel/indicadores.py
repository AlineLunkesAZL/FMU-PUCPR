"""Indicadores de um cenario e metricas de comparacao (RMSE, MBE, R²).

Os indicadores usam so colunas que o FASST grava. O "fluxo de calor para o interior"
nao existe no FASST original (nao ha laje: o fundo e fluxo fixo de 0,15 W/m² + lencol
freatico); no lugar entra a conducao na superficie do solo (`flx.CHeat`), rotulada como tal.
"""
import numpy as np
import pandas as pd

TREF = 273.15


def _amplitude_diaria_media(df: pd.DataFrame, col: str) -> float:
    """Media, nos dias completos (24 registros), de max - min de `col`."""
    g = df.groupby(df["instante"].dt.date)[col]
    completos = g.count() == 24
    amp = (g.max() - g.min())[completos]
    return float(amp.mean()) if len(amp) else np.nan


def indicadores(res) -> dict[str, tuple[float, str]]:
    """chave -> (valor, unidade). Chaves ausentes = indisponivel para o backend."""
    out = {}
    if res.backend == "python":
        flx, vgt, fst = res.get("flx"), res.get("vgt"), res.get("fst")
        out["t_sup_max"] = (float(flx["SfTmp"].max() - TREF), "°C")
        out["amp_sup"] = (_amplitude_diaria_media(flx, "SfTmp"), "°C")
        out["t_folha_max"] = (float(vgt["LVegTmp"].max() - TREF), "°C")     # NaN sem vegetacao
        out["cheat_medio"] = (float(flx["CHeat"].mean()), "W/m²")
        out["evap_media"] = (float(-flx["LHeat"].mean()), "W/m²")           # + = evaporacao do solo
        out["umidade_media"] = (float(fst["Grmoistv"].mean()), "m³/m³")
    elif res.backend == "fmu":
        df = res.get("fmu")
        if "T_folha" in df:
            out["t_folha_max"] = (float(df["T_folha"].max() - TREF), "°C")
        if "T_sub" in df:
            out["t_sub_max"] = (float(df["T_sub"].max() - TREF), "°C")
            out["amp_sub"] = (_amplitude_diaria_media(df, "T_sub"), "°C")
        if "q_laje" in df:
            out["q_laje_medio"] = (float(df["q_laje"].mean()), "W/m²")
        if "LE" in df:
            out["evap_media"] = (float(df["LE"].mean()), "W/m²")
        if "theta" in df:
            out["umidade_media"] = (float(df["theta"].mean()), "m³/m³")
    return out


def metricas(ref, sim) -> dict[str, float]:
    """RMSE, MBE (sim - ref) e R² (coeficiente de determinacao 1 - SSres/SStot) nos
    pares sem NaN. `ref` e a referencia (observado), `sim` o modelo."""
    ref, sim = np.asarray(ref, float), np.asarray(sim, float)
    ok = ~(np.isnan(ref) | np.isnan(sim))
    ref, sim = ref[ok], sim[ok]
    if ref.size == 0:
        return {"n": 0, "rmse": np.nan, "mbe": np.nan, "r2": np.nan, "max_abs": np.nan}
    err = sim - ref
    sst = float(np.sum((ref - ref.mean()) ** 2))
    r2 = 1.0 - float(np.sum(err ** 2)) / sst if sst > 0 else (1.0 if np.allclose(err, 0) else np.nan)
    return {"n": int(ref.size), "rmse": float(np.sqrt(np.mean(err ** 2))), "mbe": float(err.mean()),
            "r2": r2, "max_abs": float(np.max(np.abs(err)))}
