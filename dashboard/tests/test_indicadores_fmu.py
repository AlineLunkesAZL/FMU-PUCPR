import numpy as np
import pandas as pd
import pytest

from painel import backends, configuracao as cfg
from painel.indicadores import _amplitude_diaria_media, indicadores, metricas


def test_metricas_valores_conhecidos():
    ref = np.array([1.0, 2.0, 3.0, 4.0])
    m = metricas(ref, ref + 1.0)
    assert m["rmse"] == pytest.approx(1.0) and m["mbe"] == pytest.approx(1.0)
    assert m["r2"] == pytest.approx(1 - 4 / 5) and m["n"] == 4
    assert metricas(ref, ref)["r2"] == 1.0
    assert metricas([1.0, np.nan], [np.nan, 2.0])["n"] == 0


def test_amplitude_so_dias_completos():
    t = pd.date_range("1992-09-15", periods=30, freq="h")
    df = pd.DataFrame({"instante": t, "x": np.r_[np.arange(24.0), [100.0] * 6]})
    assert _amplitude_diaria_media(df, "x") == 23.0


def test_indicadores_do_caso_base(resultado_base):
    ind = indicadores(resultado_base)
    flx = resultado_base.get("flx")
    assert ind["t_sup_max"][0] == pytest.approx(flx["SfTmp"].max() - 273.15)
    assert ind["cheat_medio"][1] == "W/m²"
    assert not np.isnan(ind["t_folha_max"][0])


def test_fmu_desativada_sem_arquivo(monkeypatch):
    monkeypatch.setattr(cfg, "FMU", None)
    assert backends.fmu_disponivel() == (False, "sem_fmu")
    monkeypatch.setattr(cfg, "FMU", "nao_existe.fmu")
    assert backends.fmu_disponivel() == (False, "arquivo_inexistente")


def test_met_para_fmu_conversoes_do_anexo_a():
    m = backends.met_para_fmu(2)
    # 1a linha do grayling_1992.met: tmp 18,3 C, rh 98 %, ws 3,3, prec 0, tsol 0, ir 413,8
    # (o mesmo valor que o .fst grava em IR)
    assert m["T_ar"].iloc[0] == pytest.approx(291.45)
    assert m["UR"].iloc[0] == pytest.approx(0.98)
    assert m["vento"].iloc[0] == pytest.approx(3.3) and m["L_ceu"].iloc[0] == pytest.approx(413.8)
    assert m["chuva"].iloc[0] == 0.0


@pytest.mark.skipif(not backends.fmu_disponivel()[0], reason="sem GreenRoofFMU.fmu")
def test_fmu_igual_ao_fasst_python(resultado_base):
    """A FMU padrao = caso B do Grayling: tem que reproduzir o FASST-Python hora a hora
    (pega erro de convencao de tempo e de entrada esquecida, como p_atm)."""
    from painel.parametros import Parametros
    fmu = backends.run_simulation(Parametros(), "semana", "fmu").get("fmu")
    flx, vgt = resultado_base.get("flx"), resultado_base.get("vgt")
    assert list(fmu["instante"]) == list(flx["instante"])
    assert np.abs(fmu["T_sub"].values - flx["SfTmp"].values).max() <= 0.0051   # .flx/.vgt gravam 2 casas
    assert np.abs(fmu["T_folha"].values - vgt["LVegTmp"].values).max() <= 0.0051   # .flx/.vgt gravam 2 casas
