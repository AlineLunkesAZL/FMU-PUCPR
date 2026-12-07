"""Comparacao FASST-Python x FASST-Fortran (ref_*.csv do repositorio).

EnergyPlus, DOMUS e medicoes: o repositorio nao tem nenhum desses dados. As funcoes
abaixo so comparam o que existe; a aba de validacao mostra o resto como indisponivel.
"""
import pandas as pd

from .indicadores import metricas
from .parsers import DATA, TEXTO


def casar(sim: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    """Junta simulacao e referencia pelo instante (e pelo no, no perfil)."""
    chave = ["instante"] + (["N"] if "N" in sim.columns else [])
    return sim.merge(ref, on=chave, suffixes=("_sim", "_ref"), how="inner")


def comparar(sim: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    """Uma linha por variavel numerica: n, max |dif|, RMSE, MBE, R². Colunas de texto:
    numero de valores diferentes."""
    j = casar(sim, ref)
    linhas = []
    for c in ref.columns:
        if c in ("instante", "N") or c in DATA or c not in sim.columns:
            continue
        a, b = j[f"{c}_sim"], j[f"{c}_ref"]
        if c in TEXTO:
            linhas.append({"variavel": c, "n": len(j), "max_abs": float((a != b).sum()),
                           "rmse": None, "mbe": None, "r2": None,
                           "nan_divergentes": 0, "texto": True})
            continue
        m = metricas(b.to_numpy(float), a.to_numpy(float))
        m["nan_divergentes"] = int((a.isna() != b.isna()).sum())   # ausente so de um lado
        linhas.append({"variavel": c, **m, "texto": False})
    out = pd.DataFrame(linhas)
    out.attrs["linhas_casadas"] = len(j)
    return out
