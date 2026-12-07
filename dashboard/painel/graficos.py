"""Figuras Plotly com um visual unico.

Cores: paleta categorica de referencia (ordem fixa, validada para daltonismo nos pares
adjacentes; os 3 primeiros valem para todos os pares). A cor segue a VARIAVEL; a ORIGEM
do dado (FASST-Python, FASST-Fortran, FMU) vai no tracejado e no nome da legenda, entao
a identidade nunca depende so da cor. Mapas de calor: uma matiz, do claro ao escuro.
"""
import plotly.graph_objects as go

CATEGORICA = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
TINTA = "#191919"
TINTA_2 = "#666666"
GRADE = "#e7e7e7"
EIXO = "#c2c2c2"
AZUL_SEQ = [[0.0, "#cce3fd"], [0.25, "#84b9f3"], [0.5, "#338ced"], [0.75, "#1b64be"], [1.0, "#0e3d7e"]]
LARANJA_SEQ = "Oranges"
TRACO = {"FASST-Python": "solid", "FMU": "solid", "EnergyPlus": "dot"}
# referencias (Fortran) como marcadores vazados: coincidem com a curva do Python e uma
# linha tracejada ficaria escondida embaixo dela
REFERENCIAS = {"FASST-Fortran"}
FONTE = 'system-ui, -apple-system, "Segoe UI", sans-serif'


def config_plotly(nome_arquivo: str) -> dict:
    """Barra do Plotly com o botao de PNG (camera) em 2x."""
    return {"displaylogo": False, "toImageButtonOptions": {"format": "png", "filename": nome_arquivo,
                                                             "scale": 2},
            "modeBarButtonsToRemove": ["lasso2d", "select2d"]}


def figura(titulo: str, eixo_x: str, eixo_y: str, altura: int = 420) -> go.Figure:
    fig = go.Figure()
    fig.update_layout(
        title={"text": titulo, "font": {"size": 15, "color": TINTA}, "x": 0, "xanchor": "left"},
        height=altura, margin={"l": 60, "r": 20, "t": 50, "b": 110},
        paper_bgcolor="#ffffff", plot_bgcolor="#ffffff", font={"family": FONTE, "color": TINTA_2, "size": 12},
        hovermode="x unified", legend={"orientation": "h", "yanchor": "top", "y": -0.2, "x": 0,
                                       "font": {"color": TINTA}},
        hoverlabel={"font": {"family": FONTE}})
    eixos = {"gridcolor": GRADE, "linecolor": EIXO, "zeroline": False, "ticks": "outside",
             "tickcolor": EIXO, "title_font": {"color": TINTA_2}}
    fig.update_xaxes(title_text=eixo_x, **eixos)
    fig.update_yaxes(title_text=eixo_y, **eixos)
    return fig


def linha(fig: go.Figure, x, y, nome: str, cor: str, origem: str, unidade: str = "",
          largura: float = 2.0):
    estilo = ({"mode": "markers", "marker": {"symbol": "circle-open", "size": 8, "color": cor,
                                             "line": {"width": 1.5, "color": cor}}}
              if origem in REFERENCIAS else
              {"mode": "lines", "line": {"color": cor, "width": largura, "dash": TRACO.get(origem, "solid")}})
    fig.add_trace(go.Scatter(x=x, y=y, name=f"{origem} · {nome}", **estilo,
                             hovertemplate=f"%{{y:.2f}} {unidade}<extra>{origem} · {nome}</extra>"))
    return fig


def mapa_calor(x, y, z, titulo: str, eixo_x: str, eixo_y: str, unidade: str, escala) -> go.Figure:
    fig = figura(titulo, eixo_x, eixo_y, altura=380)
    fig.add_trace(go.Heatmap(x=x, y=y, z=z, colorscale=escala, colorbar={"title": {"text": unidade}},
                             hovertemplate=f"%{{x}}<br>z = %{{y:.3f}} m<br>%{{z:.3f}} {unidade}<extra></extra>"))
    fig.update_yaxes(autorange="reversed")         # profundidade cresce para baixo
    fig.update_layout(hovermode="closest", margin={"l": 60, "r": 20, "t": 50, "b": 60})
    return fig
