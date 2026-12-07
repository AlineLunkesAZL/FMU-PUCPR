import numpy as np
import pandas as pd
import pytest

from painel import configuracao as cfg, parsers


@pytest.mark.parametrize("caso", ["A", "B"])
@pytest.mark.parametrize("tipo", ["fst", "flx", "vgt", "grd"])
def test_ler_csv_fortran(caso, tipo):
    df = parsers.ler_csv_referencia(cfg.DIR_ENTRADAS / cfg.CASOS_OFICIAIS[caso] / f"ref_{tipo}.csv")
    assert list(df.columns) == ["instante"] + parsers.COLUNAS[tipo]
    assert df["instante"].iloc[0] == pd.Timestamp("1992-09-15 00:00")
    assert df["instante"].iloc[-1] == pd.Timestamp("1992-10-11 23:00")
    assert len(df) == (648 * 12 if tipo == "grd" else 648)
    assert df.attrs["tipo"] == tipo and df.attrs["unidades"]


def test_9999_vira_nan():
    fst = parsers.ler_csv_referencia(cfg.DIR_ENTRADAS / "B_grama" / "ref_fst.csv")
    assert fst["LCHt"].isna().all()                      # altura das nuvens: ausente no .met
    vgt = parsers.ler_csv_referencia(cfg.DIR_ENTRADAS / "A_solo_nu" / "ref_vgt.csv")
    assert vgt["LVegTmp"].isna().all()                   # caso A: sem vegetacao
    assert fst["Grtemp"].notna().all()


def test_csv_da_baseline_python_e_lido_igual_ao_do_fortran():
    a = parsers.ler_csv_referencia(cfg.REPO / "tests" / "reference" / "2026-11-12-grayling-B-flx.csv")
    b = parsers.ler_csv_referencia(cfg.DIR_ENTRADAS / "B_grama" / "ref_flx.csv")
    pd.testing.assert_frame_equal(a, b)


def test_ler_saidas_brutas(resultado_base):
    t = resultado_base.tabelas
    assert set(t) == {"fst", "flx", "vgt", "grd"}         # .snw nao e gravado (sprint = 0)
    for tipo in ("fst", "flx", "vgt"):
        assert len(t[tipo]) == 168 and t[tipo]["instante"].is_monotonic_increasing
    g = t["grd"]
    assert len(g) == 168 * 12 and g.groupby("instante")["N"].count().eq(12).all()
    assert g["USCS"].eq("SP").all() and set(g["FT"]) <= {"u", "f"}
    assert g.attrs["unidades"]["Grtemp_K"] == "K"
    assert t["fst"]["Grmoistv"].between(0, 1).all()       # fracao, apesar do rotulo "% vol"


def test_campos_a_mais_falham(tmp_path):
    p = tmp_path / "saida.flx"
    p.write_text("1992  259    0    0  1.0  2.0\n")
    with pytest.raises(ValueError):
        parsers.ler_saida(p, "flx")


def test_ler_snw_formato_91(tmp_path):
    # linha montada no format 91 de snow.py: (i10,2x,f10.3,8(f15.8),a5,3(f15.8)),
    # com `meltfl` em branco -- so para testar o leitor de largura fixa
    num = lambda x: f"{x:15.8f}"
    ln = (f"{1992:10d}  {286.5:10.3f}" + "".join(num(v) for v in range(1, 9)) + " " * 5
          + "".join(num(v) for v in (9, 10, 11)))
    p = tmp_path / "saida.snw"
    p.write_text("cabecalho\n" + ln + "\n")
    df = parsers.ler_saida(p, "snw")
    assert list(df.columns) == parsers.COLUNAS["snw"]
    assert df["dates"].iloc[0] == 286.5 and df["sd"].iloc[0] == 7.0
    assert df["meltfl"].iloc[0] == "" and df["wet"].iloc[0] == 11.0
    assert np.isnan(pd.to_numeric(pd.Series(["*****"]), errors="coerce")[0])
