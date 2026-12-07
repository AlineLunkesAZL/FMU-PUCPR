"""Painel de demonstracao do FASST-Python (cobertura verde).

    streamlit run app.py

Textos: painel/textos.py. Dados: painel/backends.py (run_simulation).
"""
import numpy as np
import pandas as pd
import streamlit as st

from painel import backends, configuracao as cfg, graficos as gr
from painel.indicadores import indicadores
from painel.parametros import FAIXAS, MATERIAIS, PERIODO_PADRAO, PERIODOS, Parametros
from painel.textos import t
from painel.validacao import casar, comparar

TREF = 273.15
S_POR_HORA = 0.28            # medido na Fase 0: 46 s para 168 h no caso base
FATOR_CAMADA = 5.0           # camada fina: ~5x mais lento (Fase 0)
MAX_CENARIOS = 3

st.set_page_config(page_title=t("titulo_app"), layout="wide")


# ====================================================================== dados

@st.cache_data(show_spinner=False, max_entries=24)
def _carregar(params: dict, periodo: str, backend: str, t_laje_k):
    """Resultado de (backend, parametros, periodo). Para o FASST-Python a simulacao em si ja
    passou pelo cache em disco; aqui so se le e se guarda em memoria."""
    return backends.run_simulation(Parametros(**params), periodo, backend, t_laje_k=t_laje_k)


@st.cache_data(show_spinner=False)
def _caso_oficial(caso: str):
    return backends.rodar_caso_oficial(caso, PERIODOS["janela"])


@st.cache_data(show_spinner=False)
def _ref_fortran(caso: str, tipo: str):
    return backends.referencia_fortran(caso, tipo)


def obter(chave: tuple):
    params, periodo, backend, t_laje_k = chave
    p = Parametros(**dict(params))
    if backend == "python" and not backends.em_cache(p, periodo):
        barra = st.progress(0.0, text=t("rodando", horas=PERIODOS[periodo]))
        backends.run_simulation(p, periodo, "python",
                                progresso=lambda f: barra.progress(min(f, 1.0), text=t("rodando", horas=PERIODOS[periodo])))
        barra.empty()
    elif backend == "fmu":
        with st.spinner(t("rodando_fmu", horas=PERIODOS[periodo])):
            return _carregar(dict(params), periodo, backend, t_laje_k)
    return _carregar(dict(params), periodo, backend, t_laje_k)


def chave_de(p: Parametros, periodo: str, backend: str, t_laje_k=None) -> tuple:
    return (tuple(sorted(p.como_dict().items())), periodo, backend, t_laje_k)


def em_c(s):
    return s - TREF


# ====================================================================== exibicao

def num(v: float, casas: int = 1) -> str:
    return f"{v:.{casas}f}".replace(".", t("sep_decimal"))


def formatar(fig, eixo_data: bool = True):
    fig.update_layout(separators=t("plotly_separadores"))
    if eixo_data:
        fig.update_xaxes(tickformat=t("formato_data_eixo"), hoverformat=t("formato_data_hover"))
    return fig


def mostrar(fig, dados: pd.DataFrame, nome: str, eixo_data: bool = True):
    formatar(fig, eixo_data)
    st.plotly_chart(fig, width="stretch", theme=None, config=gr.config_plotly(nome), key=f"fig_{nome}")
    c1, c2 = st.columns([1, 3])
    c1.download_button(t("exportar_csv"), dados.to_csv(index=False).encode("utf-8"),
                       file_name=f"{nome}.csv", mime="text/csv", key=f"csv_{nome}")
    c2.caption(t("exportar_png"))
    with st.expander(t("ver_tabela")):
        st.dataframe(dados, hide_index=True, width="stretch")


def aviso_validacao(res):
    if res.meta.get("parametros_ignorados"):
        st.warning(t("fmu_params_ignorados", lista=", ".join(res.meta["parametros_ignorados"])), icon="⚠️")
    elif res.meta.get("validado"):
        st.success(t("cenario_validado"), icon="✅")
    else:
        st.warning(t("cenario_nao_validado"), icon="⚠️")


def ref_disponivel(res) -> bool:
    return res.backend == "python" and res.meta.get("validado") and res.horas <= PERIODOS["janela"]


def ref_recortada(res, tipo):
    ref = _ref_fortran("B", tipo)
    return ref[ref["instante"] <= res.get(tipo)["instante"].max()]


# ====================================================================== barra lateral

def barra_lateral():
    sb = st.sidebar
    sb.header(t("lateral_backend"))
    fmu_ok, motivo = backends.fmu_disponivel()
    backend = sb.radio(t("lateral_backend"), ["python", "fmu"], label_visibility="collapsed",
                       format_func=lambda b: t(f"backend_{b}"), disabled=not fmu_ok, key="backend")
    if not fmu_ok:
        backend = "python"
        sb.info(t("fmu_indisponivel"), icon="ℹ️")
        if motivo != "sem_fmu":
            sb.caption(t("fmu_motivo", motivo=motivo))
    t_laje_k = None
    if backend == "fmu":
        sb.warning(t("fmu_aviso", fmu=cfg.FMU), icon="⚠️")
        if backends.fmu_tem("T_laje"):          # a GreenRoofFMU atual ainda nao tem laje
            t_laje_k = sb.number_input(t("fmu_t_laje"), 250.0, 330.0, 295.15, 0.5)

    sb.header(t("lateral_periodo"))
    periodo = sb.selectbox(t("lateral_periodo"), list(PERIODOS), label_visibility="collapsed",
                           index=list(PERIODOS).index(PERIODO_PADRAO),
                           format_func=lambda k: t(f"periodo_{k}"), key="periodo")
    sb.caption(t("periodo_clima"))
    sb.caption(t("periodo_ano"))

    sb.header(t("lateral_parametros"))
    sb.caption(t("param_padrao_ajuda"))
    valores = {}
    for nome in ("lai_max", "altura_cm", "albedo_folhagem", "saturacao_inicial"):
        lo, hi, v0, passo = FAIXAS[nome]
        alterar = sb.checkbox(t(f"param_{nome}"), key=f"chk_{nome}", help=t(f"param_{nome}_ajuda"))
        v = sb.slider(t(f"param_{nome}"), lo, hi, v0, passo, key=f"sl_{nome}", disabled=not alterar,
                      label_visibility="collapsed")
        valores[nome] = float(v) if alterar else None
    with sb.expander(t("lateral_avancado")):
        camada = st.checkbox(t("param_camada"), key="chk_camada")
        mat = st.selectbox(t("param_camada_material"), list(MATERIAIS), disabled=not camada,
                           format_func=lambda m: t("materiais")[m], key="sel_material")
        lo, hi, v0, passo = FAIXAS["camada_espessura_m"]
        esp = st.slider(t("param_camada_espessura_m"), lo, hi, v0, passo, disabled=not camada, key="sl_esp")
        st.caption(t("param_camada_aviso"))
    if camada:
        valores["camada_material"], valores["camada_espessura_m"] = mat, float(esp)

    p = Parametros(**valores)
    if backend == "python":
        s = PERIODOS[periodo] * S_POR_HORA * (FATOR_CAMADA if camada else 1.0)
        sb.caption(t("periodo_tempo", min=s / 60) if s >= 120 else t("periodo_tempo_s", s=s))
    if sb.button(t("botao_rodar"), type="primary", width="stretch"):
        st.session_state.chave = chave_de(p, periodo, backend, t_laje_k)


# ====================================================================== abas

def aba_visao_geral(res):
    c1, c2 = st.columns([3, 2])
    c1.markdown(t("vg_texto"))
    with c2:
        st.markdown(f"**{t('vg_diagrama_titulo')}**")
        q = lambda k: t(k).replace("\n", "\\n")
        st.graphviz_chart(f"""digraph {{
            rankdir=LR; bgcolor="transparent";
            node [shape=box, style="rounded,filled", fillcolor="#ffffff", color="#c2c2c2",
                  fontname="Segoe UI", fontsize=11, fontcolor="#191919"];
            edge [fontname="Segoe UI", fontsize=9, color="#666666", fontcolor="#666666"];
            domus [label="{q('vg_diag_domus')}"];
            fmu [label="{q('vg_diag_fmu')}", style="rounded,dashed,filled"];
            fasst [label="{q('vg_diag_fasst')}", color="#257de0", penwidth=2];
            painel [label="{q('vg_diag_painel')}", fillcolor="#cce3fd", color="#257de0"];
            domus -> fmu [label="{q('vg_diag_ida')}"];
            fmu -> domus [label="{q('vg_diag_volta')}"];
            fmu -> fasst [dir=both, style=dashed];
            painel -> fasst;
        }}""")

    st.subheader(t("vg_indicadores"))
    rotulo = t("rotulo_base") if res.meta.get("validado") else t("rotulo_alterado")
    st.caption(t("vg_cenario", rotulo=rotulo, origem=res.origem, horas=res.horas,
                 commit=res.meta.get("commit", "–")))
    ind = indicadores(res)
    cols = st.columns(3)
    for i, (k, (v, u)) in enumerate(ind.items()):
        txt = t("ind_indisponivel") if v is None or np.isnan(v) else f"{num(v, 3 if u == 'm³/m³' else 1)} {u}"
        cols[i % 3].metric(t(f"ind_{k}"), txt, help=t(f"ind_{k}_ajuda"), border=True)

    c1, c2 = st.columns(2)
    with c1:
        st.markdown(f"**{t('vg_parametros')}**")
        nomes = {k: t(f"param_{k}") for k in FAIXAS} | {"camada_material": t("param_camada_material_curto")}
        st.dataframe(pd.DataFrame({t("vg_col_parametro"): [nomes.get(k, k) for k in res.params],
                                   t("vg_col_valor"): [t("vg_param_padrao") if v is None else str(v)
                                                       for v in res.params.values()]}),
                     hide_index=True, width="stretch")
    with c2:
        st.markdown(f"**{t('vg_proveniencia')}**")
        st.caption(t("vg_proveniencia_texto", repo=cfg.REPO, commit=res.meta.get("commit", "–"),
                     codigo=res.meta.get("codigo", "–")))


def aba_temperaturas(res):
    if res.backend == "fmu":
        df = res.get("fmu")
        fig = gr.figura(t("temp_titulo"), t("eixo_tempo"), t("temp_eixo"))
        dados = pd.DataFrame({"instante": df["instante"]})
        for i, (col, nome) in enumerate([("T_folha", "temp_folha_fmu"), ("T_sub", "temp_sub_fmu")]):
            if col in df:
                gr.linha(fig, df["instante"], em_c(df[col]), t(nome), gr.CATEGORICA[i], res.origem, "°C")
                dados[f"{res.origem}: {t(nome)} [°C]"] = em_c(df[col]).values
        mostrar(fig, dados, "temperaturas_fmu")
        st.info(t("ref_energyplus"), icon="ℹ️")
        return

    vgt, flx, fst = res.get("vgt"), res.get("flx"), res.get("fst")
    series = [("temp_folha", vgt, "LVegTmp", 0), ("temp_sup", flx, "SfTmp", 1), ("temp_ar", fst, "ATemp", 2)]
    usar_ref = ref_disponivel(res)
    fig = gr.figura(t("temp_titulo"), t("eixo_tempo"), t("temp_eixo"))
    dados = pd.DataFrame({"instante": vgt["instante"]})
    for nome, df, col, i in series:
        gr.linha(fig, df["instante"], em_c(df[col]), t(nome), gr.CATEGORICA[i], res.origem, "°C",
                 largura=1.5 if col == "ATemp" else 2.0)
        dados[f"{res.origem}: {t(nome)} [°C]"] = em_c(df[col]).values
    if usar_ref:
        for nome, tipo, col, i in [("temp_folha", "vgt", "LVegTmp", 0), ("temp_sup", "flx", "SfTmp", 1)]:
            ref = ref_recortada(res, tipo)
            gr.linha(fig, ref["instante"], em_c(ref[col]), t(nome), gr.CATEGORICA[i], t("origem_fortran"), "°C")
            dados[f"{t('origem_fortran')}: {t(nome)} [°C]"] = em_c(ref[col]).values
    mostrar(fig, dados, "temperaturas_periodo")
    st.caption(t("ref_fortran_ok") if usar_ref else t("ref_fortran_nao"))

    # dia em destaque: padrao = dia de maior radiacao solar total
    sol = fst.groupby(fst["instante"].dt.date)["STot"].sum()
    dias = list(sol.index)
    dia = st.selectbox(t("temp_dia"), dias, index=dias.index(sol.idxmax()), help=t("temp_dia_ajuda"),
                       format_func=lambda d: d.strftime("%d/%m/%Y"))
    noDia = dados[dados["instante"].dt.date == dia].copy()
    fig = gr.figura(t("temp_dia_titulo", dia=dia.strftime("%d/%m/%Y")), t("eixo_hora"), t("temp_eixo"), altura=380)
    for c in noDia.columns[1:]:
        origem, nome = c.split(": ", 1)
        nome = nome.removesuffix(" [°C]")
        i = [t(s[0]) for s in series].index(nome)
        gr.linha(fig, noDia["instante"].dt.hour, noDia[c], nome, gr.CATEGORICA[i], origem, "°C",
                 largura=1.5 if i == 2 else 2.0)
    fig.update_xaxes(dtick=3)
    mostrar(fig, noDia, f"temperaturas_{dia:%Y%m%d}", eixo_data=False)
    st.info(t("ref_energyplus"), icon="ℹ️")


def aba_balanco(res):
    if res.backend == "fmu":
        df = res.get("fmu")
        fig = gr.figura(t("bal_fmu"), t("eixo_tempo"), "W/m²")
        dados = pd.DataFrame({"instante": df["instante"]})
        for i, (col, nome) in enumerate([("LE", "bal_fmu_le"), ("q_laje", "bal_fmu_q")]):
            if col in df:
                gr.linha(fig, df["instante"], df[col], t(nome), gr.CATEGORICA[i], res.origem, "W/m²")
                dados[f"{res.origem}: {t(nome)} [W/m²]"] = df[col].values
        mostrar(fig, dados, "fluxos_fmu")
        return
    flx = res.get("flx")
    st.caption(t("bal_nota"))
    comp = {"bal_rn": flx["SDown"] + flx["SUp"] + flx["IRdown"] + flx["IRup"], "bal_sheat": flx["SHeat"],
            "bal_lheat": flx["LHeat"], "bal_cheat": flx["CHeat"], "bal_pheat": flx["PHeat"], "bal_sum": flx["Sum"]}
    fig = gr.figura(t("bal_titulo"), t("eixo_tempo"), t("bal_eixo"), altura=480)
    fig.add_hline(y=0, line_color=gr.EIXO, line_width=1)
    lim = 300.0
    recortar = st.checkbox(t("bal_recortar", lim=lim), value=True)
    dados = pd.DataFrame({"instante": flx["instante"]})
    for i, (k, s) in enumerate(comp.items()):
        gr.linha(fig, flx["instante"], s, t(k), gr.CATEGORICA[i], res.origem, "W/m²",
                 largura=1.5 if k == "bal_sum" else 2.0)
        dados[f"{res.origem}: {t(k)} [W/m²]"] = s.values
    if recortar:
        fig.update_yaxes(range=[-lim, lim])
        fora = [(t(k), i, v) for k, srs in comp.items() for i, v in zip(flx["instante"], srs) if abs(v) > lim]
        if fora:
            lista = "; ".join(f"{n} = {num(v)} W/m² em {i:%d/%m/%Y %H}h" for n, i, v in fora)
            st.caption(t("bal_fora", lista=lista))
            if ref_disponivel(res):
                ref = ref_recortada(res, "flx")
                if ref.set_index("instante")[["LHeat", "Sum"]].reindex(flx["instante"]).reset_index(drop=True).equals(
                        flx[["LHeat", "Sum"]].reset_index(drop=True)):
                    st.caption(t("bal_fora_fortran"))
    mostrar(fig, dados, "balanco_energia")
    st.markdown(f"**{t('bal_medias')}**")
    st.dataframe(pd.DataFrame({"": [t(k) for k in comp], "W/m²": [round(float(s.mean()), 2) for s in comp.values()]}),
                 hide_index=True)


def aba_perfil(res):
    if res.backend == "fmu":
        st.info(t("perfil_indisponivel"), icon="ℹ️")
        return
    g = res.get("grd")
    prof = g.groupby("N")["Depth_m"].first()
    zmax_opcoes = [z for z in prof.values if z > 0]
    zmax = st.select_slider(t("perfil_zmax"), options=zmax_opcoes,
                            value=min(zmax_opcoes, key=lambda z: abs(z - 0.5)), format_func=lambda z: f"{z:.3f}")
    st.caption(t("perfil_nos", n=len(prof), zmax=prof.max()))
    sel = g[g["Depth_m"] <= zmax + 1e-9]
    for col, titulo, unid, escala, conv, nome in [
            ("Grtemp_K", "perfil_titulo_t", "perfil_cor_t", gr.LARANJA_SEQ, em_c, "perfil_temperatura"),
            ("Water", "perfil_titulo_u", "perfil_cor_u", gr.AZUL_SEQ, lambda s: s, "perfil_umidade")]:
        piv = sel.pivot_table(index="Depth_m", columns="instante", values=col)
        z = conv(piv)
        fig = gr.mapa_calor(piv.columns, piv.index, z.values, f"{res.origem} · {t(titulo)}",
                            t("eixo_tempo"), t("perfil_eixo_z"), t(unid), escala)
        dados = sel[["instante", "N", "Depth_m", col]].copy()
        if col == "Grtemp_K":
            dados["Grtemp_C"] = em_c(dados[col])
        mostrar(fig, dados, nome)


# variaveis comparaveis: conceito -> (rotulo, unidade, {backend: (tabela, coluna, conversao)})
VARIAVEIS_CMP = {
    "t_folha": ("temp_folha", "°C", {"python": ("vgt", "LVegTmp", em_c), "fmu": ("fmu", "T_folha", em_c)}),
    "t_sup": ("temp_sup", "°C", {"python": ("flx", "SfTmp", em_c)}),
    "t_sub": ("temp_sub_fmu", "°C", {"fmu": ("fmu", "T_sub", em_c)}),
    "lheat": ("bal_lheat", "W/m²", {"python": ("flx", "LHeat", lambda s: s)}),
    "cheat": ("bal_cheat", "W/m²", {"python": ("flx", "CHeat", lambda s: s)}),
    "umidade": ("ind_umidade_media", "m³/m³", {"python": ("fst", "Grmoistv", lambda s: s),
                                                "fmu": ("fmu", "theta", lambda s: s)}),
}


def aba_comparacao(res):
    st.caption(t("cmp_ajuda"))
    cen = st.session_state.setdefault("cenarios", [])
    c1, c2 = st.columns([3, 1])
    nome = c1.text_input(t("cmp_nome"), value=t("cmp_nome_padrao", n=len(cen) + 1), key=f"nome_cenario_{len(cen)}")
    if c2.button(t("cmp_salvar"), width="stretch"):
        if len(cen) >= MAX_CENARIOS:
            st.warning(t("cmp_cheio"))
        elif any(c["nome"] == nome for c in cen):
            st.warning(t("cmp_duplicado"))
        else:
            livres = [i for i in range(MAX_CENARIOS) if i not in {c["cor"] for c in cen}]
            cen.append({"nome": nome, "chave": st.session_state.chave, "cor": livres[0]})
            st.rerun()
    if not cen:
        st.info(t("cmp_vazio"))
        return
    resultados = [(c, obter(c["chave"])) for c in cen]
    for c, r in resultados:
        a, b = st.columns([5, 1])
        mud = {k: v for k, v in r.params.items() if v is not None}
        a.markdown(f"<span style='color:{gr.CATEGORICA[c['cor']]}'>■</span> **{c['nome']}**: {r.origem}, "
                   f"{r.horas} h, {mud or t('vg_param_padrao')}", unsafe_allow_html=True)
        if b.button(t("cmp_remover"), key=f"rm_{c['nome']}"):
            cen.remove(c)
            st.rerun()

    if len({r.backend for _, r in resultados}) > 1:
        st.caption(t("cmp_backends"))
    if len({r.horas for _, r in resultados}) > 1:
        st.caption(t("cmp_periodos"))
    opcoes = [k for k, (_, _, por) in VARIAVEIS_CMP.items() if all(r.backend in por for _, r in resultados)]
    var = st.selectbox(t("cmp_variavel"), opcoes, format_func=lambda k: t(VARIAVEIS_CMP[k][0]))
    rot, unid, por = VARIAVEIS_CMP[var]
    fim = min(r.tabelas[por[r.backend][0]]["instante"].max() for _, r in resultados)
    fig = gr.figura(f"{t(rot)} [{unid}]", t("eixo_tempo"), unid)
    dados = None
    for c, r in resultados:
        tab, col, conv = por[r.backend]
        df = r.tabelas[tab]
        df = df[df["instante"] <= fim]
        gr.linha(fig, df["instante"], conv(df[col]), c["nome"], gr.CATEGORICA[c["cor"]], r.origem, unid)
        serie = pd.DataFrame({"instante": df["instante"], f"{r.origem}: {c['nome']} [{unid}]": conv(df[col]).values})
        dados = serie if dados is None else dados.merge(serie, on="instante", how="outer")
    mostrar(fig, dados, f"comparacao_{var}")

    ref_nome = resultados[0][0]["nome"]
    st.markdown(f"**{t('cmp_tabela', ref=ref_nome)}**")
    inds = [indicadores(r) for _, r in resultados]
    linhas = []
    for k in inds[0]:
        if not all(k in i for i in inds):
            continue
        lin = {t("cmp_col_indicador"): t(f"ind_{k}"), t("cmp_col_unidade"): inds[0][k][1]}
        for (c, _), i in zip(resultados, inds):
            lin[c["nome"]] = round(i[k][0], 3)
        for (c, _), i in list(zip(resultados, inds))[1:]:
            lin[t("cmp_dif", nome=c["nome"])] = round(i[k][0] - inds[0][k][0], 3)
        linhas.append(lin)
    tabela = pd.DataFrame(linhas)
    st.dataframe(tabela, hide_index=True, width="stretch")
    st.download_button(t("exportar_csv"), tabela.to_csv(index=False).encode("utf-8"),
                       file_name="comparacao_indicadores.csv", mime="text/csv", key="csv_cmp_ind")


def aba_validacao():
    st.subheader(t("val_titulo"))
    st.caption(t("val_texto"))
    resultados = {}
    for caso in ("A", "B"):
        st.markdown(f"**{t(f'val_caso_{caso}')}**")
        if not backends.caso_oficial_em_cache(caso):
            st.info(t("val_nao_calculado", caso=caso))
            if st.button(t("val_rodar", caso=caso, min=PERIODOS["janela"] * S_POR_HORA / 60), key=f"val_{caso}"):
                barra = st.progress(0.0)
                backends.rodar_caso_oficial(caso, PERIODOS["janela"], progresso=lambda f: barra.progress(min(f, 1.0)))
                st.rerun()
            continue
        res = _caso_oficial(caso)
        resultados[caso] = res
        for tipo in ("fst", "flx", "vgt", "grd"):
            tab = comparar(res.get(tipo), _ref_fortran(caso, tipo))
            num, txt = tab[~tab["texto"]], tab[tab["texto"]]
            st.caption(t("val_resumo", arquivo=f".{tipo}", n=len(num), linhas=tab.attrs["linhas_casadas"],
                         maxdif=float(num["max_abs"].max()), texto=len(txt), ndif=float(txt["max_abs"].sum())))
            with st.expander(f".{tipo}"):
                uni = res.get(tipo).attrs["unidades"]
                mostra = pd.DataFrame({
                    t("val_col_variavel"): num["variavel"], t("val_col_unidade"): num["variavel"].map(lambda v: uni.get(v, "–")),
                    t("val_col_n"): num["n"], t("val_col_max"): num["max_abs"], t("val_col_rmse"): num["rmse"],
                    t("val_col_mbe"): num["mbe"], t("val_col_r2"): num["r2"], t("val_col_nan"): num["nan_divergentes"]})
                st.dataframe(mostra, hide_index=True, width="stretch")
                st.download_button(t("exportar_csv"), mostra.to_csv(index=False).encode("utf-8"),
                                   file_name=f"validacao_{caso}_{tipo}.csv", mime="text/csv", key=f"csv_val_{caso}_{tipo}")

    if resultados:
        st.markdown(f"**{t('val_grafico')}**")
        c1, c2, c3, c4 = st.columns(4)
        caso = c1.selectbox(t("val_caso"), list(resultados), format_func=lambda c: t(f"val_caso_{c}"))
        tipo = c2.selectbox(t("val_arquivo"), ["vgt", "flx", "fst", "grd"], format_func=lambda s: f".{s}")
        res = resultados[caso]
        sim, ref = res.get(tipo), _ref_fortran(caso, tipo)
        numericas = [c for c in ref.columns if c not in ("instante", "Year", "JD", "Hr", "M", "N")
                     and ref[c].dtype.kind == "f" and ref[c].notna().any()]
        padrao = {"vgt": "LVegTmp", "flx": "SfTmp", "fst": "Grtemp", "grd": "Grtemp_K"}[tipo]
        if caso == "A" and padrao == "LVegTmp":
            padrao = "SurfTmp"
        col = c3.selectbox(t("val_col_variavel"), numericas, index=numericas.index(padrao) if padrao in numericas else 0)
        if tipo == "grd":
            n = c4.selectbox(t("val_no"), sorted(sim["N"].unique()))
            sim, ref = sim[sim["N"] == n], ref[ref["N"] == n]
        j = casar(sim, ref)
        uni = sim.attrs["unidades"].get(col, "")
        fig = gr.figura(f"{t(f'val_caso_{caso}')}: {col} [{uni}]", t("eixo_tempo"), f"{col} [{uni}]")
        gr.linha(fig, j["instante"], j[f"{col}_sim"], col, gr.CATEGORICA[0], t("origem_python"), uni)
        gr.linha(fig, j["instante"], j[f"{col}_ref"], col, gr.CATEGORICA[1], t("origem_fortran"), uni)
        dados = pd.DataFrame({"instante": j["instante"], f"{t('origem_python')}: {col}": j[f"{col}_sim"],
                              f"{t('origem_fortran')}: {col}": j[f"{col}_ref"],
                              t("val_dif"): j[f"{col}_sim"] - j[f"{col}_ref"]})
        mostrar(fig, dados, f"validacao_{caso}_{tipo}_{col}")
        fig = gr.figura(t("val_dif"), t("eixo_tempo"), f"Δ {col} [{uni}]", altura=240)
        gr.linha(fig, j["instante"], dados[t("val_dif")], t("val_dif"), gr.CATEGORICA[2], t("origem_python"), uni)
        st.plotly_chart(formatar(fig), width="stretch", theme=None, config=gr.config_plotly("diferenca"), key="fig_dif")

    st.subheader(t("val_outros_titulo"))
    st.info(t("val_energyplus"), icon="ℹ️")
    st.info(t("val_domus"), icon="ℹ️")


# ====================================================================== pagina

def main():
    st.title(t("titulo_app"))
    st.caption(t("subtitulo_app"))
    faltando = cfg.problemas_repo()
    if faltando:
        st.error(t("repo_incompleto", repo=cfg.REPO))
        st.code("\n".join(faltando))
        st.stop()

    barra_lateral()
    st.session_state.setdefault("chave", chave_de(Parametros(), PERIODO_PADRAO, "python"))
    try:
        res = obter(st.session_state.chave)
    except (RuntimeError, ValueError) as e:
        st.error(t("erro_simulacao"))
        st.code(str(e))
        st.session_state.chave = chave_de(Parametros(), PERIODO_PADRAO, "python")
        st.stop()
    aviso_validacao(res)

    # abas com estado: a aba aberta sobrevive aos reruns (salvar cenario, Rodar) e so o
    # conteudo dela e executado
    abas = st.tabs(t("abas"), key="aba", on_change="rerun")
    conteudo = [lambda: aba_visao_geral(res), lambda: aba_temperaturas(res), lambda: aba_balanco(res),
                lambda: aba_perfil(res), lambda: aba_comparacao(res), aba_validacao]
    for aba, desenhar in zip(abas, conteudo):
        if aba.open:
            with aba:
                desenhar()


main()
