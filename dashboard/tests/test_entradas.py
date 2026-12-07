import re

import pytest

from painel import configuracao as cfg
from painel.entradas import (VEG_LINHAS_CABECALHO, editar_tabela_veg, montar_fassti,
                             preparar_cenario, truncar_met)
from painel.parametros import Parametros


def _itens(linha):
    """Mesmo corte de module_lowveg._list_items (virgula/branco, expoente d)."""
    corpo = linha.replace("d", "e").replace("D", "e")
    return [t for t in re.split(r"[\s,]+", corpo) if t]


def test_truncar_met():
    met = (cfg.DIR_ENTRADAS / cfg.ARQ_MET).read_text(encoding="latin-1")
    t = truncar_met(met, 168).splitlines()
    assert t[0].split()[0] == "168"
    assert t[0].split()[1:] == met.splitlines()[0].split()[1:]
    assert t[1:3] == met.splitlines()[1:3]
    assert len(t) == 3 + 168 and t[-1] == met.splitlines()[3 + 167]
    with pytest.raises(ValueError):
        truncar_met(met, 5000)


def test_fassti_padrao_usa_sentinelas_e_todo_registro_tem_comentario():
    linhas = montar_fassti(Parametros()).splitlines()
    assert all("!" in ln for ln in linhas)           # sem `!` o leitor do FASST zera a linha
    valores = [ln.split("!")[0].strip() for ln in linhas]
    assert valores[14:19] == ["2", "999", "999", "999", "999"]
    assert valores[20:] == ["1", "6 2.0", "n", "n"]


def test_fassti_com_parametros():
    p = Parametros(altura_cm=30, albedo_folhagem=0.25, saturacao_inicial=0.4,
                   camada_material="SM", camada_espessura_m=0.12)
    v = [ln.split("!")[0].strip() for ln in montar_fassti(p).splitlines()]
    assert v[17] == "0.7500" and v[18] == "30.00"
    assert v[20:23] == ["2", "7 0.120", "6 1.880"]
    assert v[23:] == ["n", "y", "2", "0.0 0.4000", "2.0 0.4000"]


def test_editar_tabela_veg_muda_so_a_grama():
    original = (cfg.DIR_ENTRADAS / "FASST_defaultvegprop.inp").read_text(encoding="latin-1")
    novo = editar_tabela_veg(original, {6: 3.5, 14: 75.0, 15: 75.0})
    a, b = original.splitlines(), novo.splitlines()
    assert len(a) == len(b)
    dif = [i for i, (x, y) in enumerate(zip(a, b)) if x != y]
    assert len(dif) == 1 and dif[0] >= VEG_LINHAS_CABECALHO
    itens_a, itens_b = _itens(a[dif[0]].split("!")[0]), _itens(b[dif[0]].split("!")[0])
    assert itens_b[0] == "2" and float(itens_b[6]) == 3.5 and float(itens_b[14]) == 75.0
    assert [float(x) for i, x in enumerate(itens_a[:18]) if i not in (6, 14, 15)] == \
           [float(x) for i, x in enumerate(itens_b[:18]) if i not in (6, 14, 15)]


def test_preparar_cenario_nao_toca_no_repositorio(tmp_path):
    antes = {p: p.stat().st_mtime_ns for p in cfg.DIR_ENTRADAS.rglob("*") if p.is_file()}
    preparar_cenario(tmp_path, Parametros(lai_max=3.0), 24)
    assert {p.name for p in tmp_path.iterdir()} == {"fassti.inp", cfg.ARQ_MET, *cfg.TABELAS}
    assert antes == {p: p.stat().st_mtime_ns for p in cfg.DIR_ENTRADAS.rglob("*") if p.is_file()}


@pytest.mark.parametrize("kw", [dict(lai_max=9.0), dict(saturacao_inicial=1.2),
                                dict(camada_material="SM"), dict(camada_material="XX", camada_espessura_m=0.1)])
def test_parametros_invalidos(kw):
    with pytest.raises(ValueError):
        Parametros(**kw)
