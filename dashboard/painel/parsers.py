"""Leitura das saidas do FASST (texto de largura fixa) e dos CSVs de referencia.

Todo leitor devolve um DataFrame com a coluna `instante` (datetime, montada de Year/JD/Hr/M),
9999 convertido em NaN nas colunas numericas e as unidades em `df.attrs["unidades"]`.
Os nomes de coluna sao os dos `ref_*.csv` do Fortran (tests/inputs/grayling/*/ref_*.csv).

Unidades: as do cabecalho que o FASST grava (write_outputs.py, fasst_main.py), com duas
correcoes de rotulo que os proprios valores mostram: Grmoistv/Grmoistm saem como fracao
(~0,117), embora o cabecalho diga "% vol"/"% mass".
"""
from pathlib import Path

import numpy as np
import pandas as pd

AUSENTE = 9999.0
DATA = ["Year", "JD", "Hr", "M"]

COLUNAS = {
    "fst": DATA + ["APres", "ATemp", "RH", "WnSp", "WDir", "Prec", "PT", "Prec2", "PT2",
                   "LCAmt", "LCHt", "LCT", "MCAmt", "MCHt", "MCT", "HCAmt", "HCHt", "HCT",
                   "STot", "SDir", "SDif", "UpSol", "IR", "IRUp", "SZen", "SAz", "Snow", "Ice",
                   "Grtemp", "Grmoistv", "Grmoistm", "RCI6", "RCI12", "CBR", "FrzDp", "ThawDp",
                   "FTU", "Sdens", "Slpry", "FWType", "SOdens", "Emis", "Vis", "TotD"],
    "flx": DATA + ["SDown", "SUp", "IRdown", "IRup", "LHeat", "SHeat", "PHeat", "CHeat",
                   "CHeat1", "Sum", "SnDpth", "MlTmp", "SfTmp"],
    "vgt": DATA + ["LVegTyp", "LVegTmp", "LVegEms", "LVegEvp", "CTyp", "CTopTmp", "CMTmp",
                   "CLTmp", "CAvEms", "CTotEvp", "SurfTmp", "Grtemp", "Grmoistv", "GrEvp",
                   "Snow+Ice", "ATTmp", "ASTmp"],
    "grd": DATA + ["N", "USCS", "Depth_m", "Grtemp_K", "Water", "Ice", "W_plus_I", "Vapor", "FT"],
    # format 91 de snow.py (unidade 55); significado/unidade de cada campo: a confirmar
    "snw": ["Year", "dates", "sdold", "add", "meta", "dwind", "atop", "abot", "sd", "dsd",
            "meltfl", "d", "swe", "wet"],
}
TEXTO = {"FTU", "USCS", "FT", "meltfl"}

_W = "W/m²"
UNIDADES = {
    "fst": {"APres": "mbar", "ATemp": "K", "RH": "%", "WnSp": "m/s", "WDir": "°",
            "Prec": "mm/passo", "Prec2": "mm/passo", "LCHt": "km", "MCHt": "km", "HCHt": "km",
            "STot": _W, "SDir": _W, "SDif": _W, "UpSol": _W, "IR": _W, "IRUp": _W,
            "SZen": "°", "SAz": "°", "Snow": "m", "Ice": "m", "Grtemp": "K",
            "Grmoistv": "m³/m³", "Grmoistm": "kg/kg", "FrzDp": "m", "ThawDp": "m",
            "Sdens": "kg/m³", "SOdens": "kg/m³", "Vis": "km", "TotD": "m"},
    "flx": {**{c: _W for c in ["SDown", "SUp", "IRdown", "IRup", "LHeat", "SHeat", "PHeat",
                               "CHeat", "CHeat1", "Sum"]},
            "SnDpth": "m", "MlTmp": "K", "SfTmp": "K"},
    "vgt": {"LVegTmp": "K", "LVegEvp": "kg/(m²·s)", "CTopTmp": "K", "CMTmp": "K", "CLTmp": "K",
            "CTotEvp": "kg/(m²·s)", "SurfTmp": "K", "Grtemp": "K", "Grmoistv": "m³/m³",
            "GrEvp": "kg/(m²·s)", "Snow+Ice": "m", "ATTmp": "K", "ASTmp": "K"},
    "grd": {"Depth_m": "m", "Grtemp_K": "K", "Water": "m³/m³", "Ice": "m³/m³",
            "W_plus_I": "m³/m³", "Vapor": "m³/m³"},
    "snw": {},
}


def _finalizar(df: pd.DataFrame, tipo: str) -> pd.DataFrame:
    for c in df.columns:
        if c not in TEXTO:
            df[c] = pd.to_numeric(df[c], errors="coerce")   # campo estourado (****) -> NaN
    num = [c for c in df.columns if c not in TEXTO and c not in DATA + ["N"]]
    df[num] = df[num].mask(np.isclose(df[num], AUSENTE))
    if tipo != "snw":
        df.insert(0, "instante",
                  pd.to_datetime(df["Year"].astype(int).astype(str) + df["JD"].astype(int).astype(str).str.zfill(3),
                                 format="%Y%j")
                  + pd.to_timedelta(df["Hr"], unit="h") + pd.to_timedelta(df["M"], unit="min"))
    df.attrs["unidades"] = dict(UNIDADES[tipo])
    df.attrs["tipo"] = tipo
    return df


def ler_saida(caminho: Path, tipo: str) -> pd.DataFrame:
    """Le saida.<tipo> gravada pelo FASST. So entram linhas de dados (1o campo = ano)."""
    cols = COLUNAS[tipo]
    linhas = []
    for ln in Path(caminho).read_text(encoding="latin-1").splitlines():
        t = ln.split()
        if tipo == "snw":
            if t and t[0].isdigit() and len(t[0]) == 4:
                linhas.append(_campos_snw(ln))
            continue
        if not (t and t[0].isdigit() and len(t[0]) == 4):
            continue
        if len(t) != len(cols):
            raise ValueError(f"{caminho}: {len(t)} campos numa linha, esperado {len(cols)}: {ln!r}")
        linhas.append(t)
    return _finalizar(pd.DataFrame(linhas, columns=cols), tipo)


def _campos_snw(ln: str) -> list:
    """format 91: (i10,2x,f10.3,8(f15.8),a5,3(f15.8)) -- largura fixa, porque `meltfl`
    pode sair em branco."""
    larguras = [10, 2, 10] + [15] * 8 + [5] + [15] * 3
    campos, i = [], 0
    for w in larguras:
        campos.append(ln[i:i + w].strip())
        i += w
    del campos[1]                                  # os 2 espacos
    return campos


def ler_csv_referencia(caminho: Path) -> pd.DataFrame:
    """Le um ref_*.csv do Fortran ou um CSV da baseline (com `time_s`, descartada)."""
    df = pd.read_csv(caminho, dtype=str).drop(columns=["time_s"], errors="ignore")
    for tipo, cols in COLUNAS.items():
        if list(df.columns) == cols:
            return _finalizar(df, tipo)
    raise ValueError(f"{caminho}: colunas nao reconhecidas")


def ler_diretorio(d: Path) -> dict[str, pd.DataFrame]:
    """Todas as saidas presentes em `d` (saida.fst, .flx, .vgt, .grd e .snw se nao vazio)."""
    out = {}
    for tipo in COLUNAS:
        p = Path(d) / f"saida.{tipo}"
        if p.exists() and p.stat().st_size > 0:
            out[tipo] = ler_saida(p, tipo)
    return out
