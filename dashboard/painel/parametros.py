"""Parametros expostos no painel e periodos de simulacao.

Cada parametro vale None = "padrao do FASST": o painel grava o sentinela do proprio
FASST (999, `n`, tabela sem edicao). Com todos em None o cenario e o caso B do
Grayling (grama curta sobre 2 m de areia SP), validado contra o Fortran.

Onde cada parametro age no FASST (fasst/ do repositorio):
  lai_max          FASST_defaultvegprop.inp, tipo 2 (grama curta), coluna 6 (LAI maximo).
                   Para a grama, module_lowveg.py:533 calcula o LAI entre o minimo (col. 7,
                   0,5) e o maximo, e a cobertura sai dele: sigfl = 1 - exp(-0,75 LAI).
  altura_cm        `ihfol` do fassti.inp (fasst_driver.py:1266, module_lowveg.py:578).
  albedo_folhagem  colunas 14-15 da tabela (absortividade %, = 100(1 - albedo)) e `ifola`
                   do fassti.inp. So `ifola` valeria apenas no 1o passo (module_lowveg.py:657).
  saturacao_inicial perfil inicial de umidade do fassti.inp ("y"), uniforme em 0-2 m
                   (fasst_driver.py:1529). O FASST le esse valor como fracao do teor maximo
                   de agua da camada (theta/theta_max): initprofile.py:704 multiplica pelo
                   teor maximo. Com SP (theta_max 0,375), 0,30 vira theta = 0,1125.
  camada_material  camada superficial de outro material (USCS) com espessura
  camada_espessura_m  `camada_espessura_m`, sobre areia SP ate completar 2 m. O FASST impoe
                   coluna minima de 2 m (initprofile.py:105, MINDEPTH).
"""
from dataclasses import asdict, dataclass

# nome: (minimo, maximo, valor inicial do controle, passo)
FAIXAS = {
    "lai_max": (0.5, 5.0, 2.0, 0.1),
    "altura_cm": (5.0, 50.0, 15.0, 1.0),
    "albedo_folhagem": (0.10, 0.35, 0.22, 0.01),
    "saturacao_inicial": (0.10, 0.95, 0.50, 0.01),
    "camada_espessura_m": (0.05, 0.30, 0.15, 0.01),
}
# USCS da FASST_defaultlayerprop.inp (id) oferecidos para a camada superficial
MATERIAIS = {"SM": 7, "SP": 6, "ML": 9, "OL": 11, "PT": 15}
MATERIAL_BASE = ("SP", 6)          # o do caso B
PROFUNDIDADE_TOTAL_M = 2.0         # a do caso B (= MINDEPTH do FASST)

# Periodos: sempre a partir do 1o registro do .met (1992, dia 259, 0 h). Comecar no meio
# da janela quebraria a correspondencia com a referencia do Fortran. A janela validada
# vai ate o dia 285 (648 h); depois cai neve e Python e Fortran divergem.
PERIODOS = {"semana": 168, "duas_semanas": 336, "janela": 648}
PERIODO_PADRAO = "semana"


@dataclass(frozen=True)
class Parametros:
    lai_max: float | None = None
    altura_cm: float | None = None
    albedo_folhagem: float | None = None
    saturacao_inicial: float | None = None
    camada_material: str | None = None
    camada_espessura_m: float | None = None

    def __post_init__(self):
        for nome, (lo, hi, _, _) in FAIXAS.items():
            v = getattr(self, nome)
            if v is not None and not lo <= v <= hi:
                raise ValueError(f"{nome} = {v} fora da faixa [{lo}, {hi}]")
        if (self.camada_material is None) != (self.camada_espessura_m is None):
            raise ValueError("camada_material e camada_espessura_m vao juntos")
        if self.camada_material is not None and self.camada_material not in MATERIAIS:
            raise ValueError(f"material desconhecido: {self.camada_material}")

    def eh_padrao(self) -> bool:
        return all(v is None for v in asdict(self).values())

    def como_dict(self) -> dict:
        return asdict(self)
