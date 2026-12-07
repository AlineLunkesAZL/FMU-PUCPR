"""Onde estao o repositorio do FASST, o cache e (se houver) a FMU.

O painel nunca importa o pacote `fasst` no proprio processo: cada simulacao roda num
subprocesso com PYTHONPATH apontando para a raiz do repositorio (ver backends.py).
Assim o repositorio nao precisa de pyproject.toml nem de `pip install -e`, e nada
dentro dele e alterado.

Variaveis de ambiente:
  FASST_REPO          raiz do repositorio FMU-PUCPR (padrao: a pasta acima de dashboard/)
  FASST_PAINEL_CACHE  pasta do cache de resultados (padrao: ./cache)
  FASST_FMU           caminho de um .fmu (padrao: <FASST_REPO>/GreenRoofFMU.fmu, se existir;
                      sem nenhum dos dois o backend "fmu" fica desativado)
"""
import os
from pathlib import Path

DIR_PAINEL = Path(__file__).resolve().parent.parent
REPO = Path(os.environ.get("FASST_REPO", DIR_PAINEL.parent)).resolve()
DIR_CACHE = Path(os.environ.get("FASST_PAINEL_CACHE", DIR_PAINEL / "cache")).resolve()
_FMU_REPO = REPO / "GreenRoofFMU.fmu"        # gerada por build.bat no repositorio
FMU = os.environ.get("FASST_FMU") or (str(_FMU_REPO) if _FMU_REPO.is_file() else None)

DIR_ENTRADAS = REPO / "tests" / "inputs" / "grayling"
ARQ_MET = "grayling_1992.met"
TABELAS = ("FASST_defaultlayerprop.inp", "FASST_defaultvegprop.inp",
           "MODIS_IGBP_vegprop.inp", "UMD_LDAS_vegprop.inp", "fasstusersoil.inp")
CASOS_OFICIAIS = {"A": "A_solo_nu", "B": "B_grama"}


def problemas_repo() -> list[str]:
    """Lista o que falta no repositorio para o painel rodar (vazia = tudo certo)."""
    faltando = []
    for p in [REPO / "fasst" / "fasst_driver.py", DIR_ENTRADAS / ARQ_MET,
              *(DIR_ENTRADAS / t for t in TABELAS),
              *(DIR_ENTRADAS / c / "fassti.inp" for c in CASOS_OFICIAIS.values()),
              *(DIR_ENTRADAS / c / f"ref_{s}.csv" for c in CASOS_OFICIAIS.values()
                for s in ("fst", "flx", "vgt", "grd"))]:
        if not p.exists():
            faltando.append(str(p))
    return faltando
