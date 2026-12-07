"""O backend "python" reproduz o FASST-Fortran no caso base.

Compara todas as colunas de fst/flx/vgt/grd das primeiras 168 h com os ref_*.csv do
Fortran (tests/inputs/grayling/*/ref_*.csv do repositorio). Os CSVs do Fortran tem a
precisao impressa (2 a 5 casas); a exigencia aqui e diferenca zero nessa precisao, como
na comparacao oficial registrada em tests/reference/README.md do repositorio.
"""
import pytest

from painel import backends
from painel.parametros import Parametros
from painel.validacao import comparar

from conftest import HORAS_TESTE


def _sem_diferenca(res, caso):
    for tipo in ("fst", "flx", "vgt", "grd"):
        ref = backends.referencia_fortran(caso, tipo)
        ref = ref[ref["instante"] <= res.get(tipo)["instante"].max()]
        tab = comparar(res.get(tipo), ref)
        n = HORAS_TESTE * (12 if tipo == "grd" else 1)
        assert tab.attrs["linhas_casadas"] == n, tipo
        ruins = tab[(tab["max_abs"] > 0) | (tab["nan_divergentes"] > 0)]
        assert ruins.empty, f"{caso}/{tipo}:\n{ruins}"


def test_cenario_base_gerado_pelo_painel_igual_ao_fortran_caso_B(resultado_base):
    assert resultado_base.meta["validado"]
    _sem_diferenca(resultado_base, "B")


@pytest.mark.parametrize("caso", ["A", "B"])
def test_caso_oficial_igual_ao_fortran(cache_temporario, caso):
    _sem_diferenca(backends.rodar_caso_oficial(caso, HORAS_TESTE), caso)


def test_cache_devolve_o_mesmo_resultado(resultado_base):
    de_novo = backends.run_simulation(Parametros(), "semana", "python")
    assert backends.em_cache(Parametros(), "semana")
    for tipo, df in resultado_base.tabelas.items():
        assert df.equals(de_novo.get(tipo))


def test_parametro_alterado_muda_o_resultado_e_perde_a_validacao(cache_temporario):
    # LAI foi o parametro de maior efeito no teste de 48 h da Fase 1
    res = backends.run_simulation(Parametros(lai_max=4.0), "semana", "python")
    base = backends.run_simulation(Parametros(), "semana", "python")
    assert not res.meta["validado"]
    assert not res.get("vgt")["LVegTmp"].equals(base.get("vgt")["LVegTmp"])
