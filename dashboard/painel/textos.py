"""Todos os textos da interface. Para traduzir: copiar PT para EN, traduzir os valores e
trocar IDIOMA. Nenhum outro modulo tem texto de interface.

Uso: t("chave", **valores) -> texto com str.format(**valores).
"""
IDIOMA = "pt"

PT = {
    # ------------------------------------------------------------------ geral
    "titulo_app": "Cobertura verde: modelo FASST",
    "subtitulo_app": "Demonstração do FASST (Frankenstein & Koenig, 2004) transcrito para Python, "
                     "LST/PUCPR",
    "repo_incompleto": "O repositório do FASST não foi encontrado ou está incompleto em `{repo}`. "
                       "Defina a variável de ambiente FASST_REPO. Arquivos que faltam:",
    "erro_simulacao": "A simulação falhou. Mensagem do FASST:",
    "carregando_base": "Carregando o cenário base…",
    "rodando": "Rodando o FASST-Python ({horas} h de clima)…",
    "rodando_fmu": "Rodando a FMU ({horas} passos de 1 h)…",
    "concluido": "Simulação concluída em {tempo:.0f} s.",
    "do_cache": "Resultado reaproveitado do cache (mesmos parâmetros, período e código).",

    # ------------------------------------------------------------------ origem dos dados
    "origem_python": "FASST-Python",
    "origem_fortran": "FASST-Fortran",
    "origem_fmu": "FMU",
    "origem_energyplus": "EnergyPlus",

    # ------------------------------------------------------------------ barra lateral
    "lateral_backend": "Backend de simulação",
    "backend_python": "FASST-Python (direto)",
    "backend_fmu": "FMU de co-simulação (FMPy)",
    "fmu_indisponivel": "Backend FMU indisponível: não achei `GreenRoofFMU.fmu` na raiz do "
                        "repositório. Gere com `build.bat` no FMU-PUCPR ou aponte FASST_FMU para "
                        "um `.fmu`. O painel segue só com o FASST-Python.",
    "fmu_motivo": "Detalhe: {motivo}",
    "fmu_aviso": "Os números deste backend vêm da FMU indicada em FASST_FMU ({fmu}). O painel não "
                 "verifica qual modelo está dentro dela. Com os parâmetros padrão ela reproduz "
                 "o FASST-Python no caso B.",
    "fmu_t_laje": "T_laje constante (hipótese, K)",
    "lateral_periodo": "Período",
    "periodo_semana": "1 semana: 15–21/09/1992",
    "periodo_duas_semanas": "2 semanas: 15–28/09/1992",
    "periodo_janela": "Janela validada: 15/09–11/10/1992 (27 dias)",
    "periodo_tempo": "Tempo estimado de simulação: ~{min:.0f} min (cenário novo; com cache é imediato).",
    "periodo_tempo_s": "Tempo estimado de simulação: ~{s:.0f} s (cenário novo; com cache é imediato).",
    "periodo_clima": "Clima: Grayling, Michigan (EUA), outono de 1992. É o único arquivo "
                     "meteorológico do repositório. Não há semana de verão nem ano completo.",
    "periodo_ano": "Ano inteiro: indisponível. O repositório não tem clima anual; a referência "
                   "do Fortran cobre só os dias 259–285 de 1992 (depois cai neve e Python e "
                   "Fortran divergem).",
    "lateral_parametros": "Parâmetros",
    "param_padrao_ajuda": "Desmarcado = valor do próprio FASST (tabela), como no caso validado.",
    "param_alterar": "Alterar: {nome}",
    "param_lai_max": "LAI máximo da grama [–]",
    "param_lai_max_ajuda": "Índice de área foliar máximo da grama curta (tabela de vegetação do "
                           "FASST, tipo 2; padrão 2,0). O FASST calcula o LAI entre 0,5 e esse "
                           "máximo, e a fração de cobertura vem dele: 1 − e^(−0,75·LAI).",
    "param_altura_cm": "Altura da vegetação [cm]",
    "param_altura_cm_ajuda": "Altura da folhagem (`ihfol` do fassti.inp). Padrão: regra da tabela "
                             "para grama curta (5–50 cm).",
    "param_albedo_folhagem": "Albedo da folhagem [–]",
    "param_albedo_folhagem_ajuda": "Fração da radiação solar refletida pela folhagem (tabela: "
                                   "0,15–0,30). Neste clima o efeito observado é pequeno: no "
                                   "FASST esse albedo só entra no balanço da vegetação quando falta "
                                   "a radiação refletida medida.",
    "param_saturacao_inicial": "Saturação inicial do solo θ/θmáx [–]",
    "param_saturacao_inicial_ajuda": "Umidade inicial uniforme em 0–2 m, como fração do teor máximo "
                                     "de água de cada camada (é assim que o FASST lê esse dado). "
                                     "Padrão: o FASST calcula (≈ 0,32 no caso base, θ ≈ 0,12 m³/m³).",
    "lateral_avancado": "Avançado: camada superficial",
    "param_camada": "Usar camada superficial de outro material",
    "param_camada_material": "Material (USCS)",
    "param_camada_espessura_m": "Espessura da camada superficial [m]",
    "param_camada_aviso": "A camada fica sobre areia SP até 2 m: o FASST exige coluna mínima de "
                          "2 m e não representa laje. Camadas finas deixam a simulação até ~5× "
                          "mais lenta.",
    "materiais": {"SM": "SM: areia siltosa", "SP": "SP: areia mal graduada", "ML": "ML: silte",
                  "OL": "OL: silte orgânico", "PT": "PT: turfa"},
    "botao_rodar": "Rodar simulação",
    "cenario_validado": "Cenário com referência: igual ao caso B, validado contra o Fortran até "
                        "o 1º gelo do solo (23/09/1992 6h).",
    "fmu_params_ignorados": "A FMU ainda não expõe estes parâmetros, que foram ignorados: {lista}. "
                            "O resultado mostrado é o do caso B padrão.",
    "cenario_nao_validado": "Cenário alterado: não há referência do Fortran para estes parâmetros.",

    # ------------------------------------------------------------------ abas
    "abas": ["Visão geral", "Temperaturas", "Balanço de energia", "Perfil no solo",
             "Comparação de cenários", "Validação"],

    # visão geral
    "vg_texto": (
        "O FASST (*Fast All-season Soil STrength*, Frankenstein & Koenig, 2004) calcula, passo "
        "a passo, a temperatura e a umidade do solo e da vegetação a partir do clima, resolvendo "
        "o balanço de energia e de água na superfície e a condução no perfil. Este repositório "
        "traz o FASST transcrito do Fortran para Python, com saídas idênticas às do programa "
        "compilado nos casos de referência. O objetivo do projeto é empacotá-lo como FMU de "
        "co-simulação (FMI 2.0) para que o DOMUS, que simula a edificação, troque dados com ele "
        "a cada passo: o DOMUS envia o clima e a temperatura da laje e recebe o fluxo de calor "
        "que a cobertura verde manda para a laje. A FMU (`GreenRoofFMU.fmu`) já roda o FASST "
        "passo a passo, mas ainda sem a laje; a origem de cada resultado aparece abaixo."),
    "vg_diagrama_titulo": "Fluxo pretendido do acoplamento",
    "vg_diag_domus": "DOMUS\n(edificação)",
    "vg_diag_fmu": "FMU FMI 2.0\n(GreenRoofFMU)",
    "vg_diag_fasst": "FASST-Python\n(vegetação + solo)",
    "vg_diag_ida": "clima, T_laje",
    "vg_diag_volta": "q_laje, T_folha…",
    "vg_diag_painel": "este painel\n(roda o FASST direto)",
    "vg_indicadores": "Indicadores do cenário atual",
    "vg_cenario": "Cenário: {rotulo} · origem: {origem} · {horas} h · commit {commit}",
    "ind_t_sup_max": "T máx. da superfície do solo",
    "ind_t_sup_max_ajuda": "Máximo de `SfTmp` (.flx), convertido de K para °C.",
    "ind_amp_sup": "Amplitude diária média da superfície",
    "ind_amp_sup_ajuda": "Média, nos dias completos, de máx − mín de `SfTmp`.",
    "ind_t_folha_max": "T máx. da folhagem",
    "ind_t_folha_max_ajuda": "Máximo de `LVegTmp` (.vgt). Sem vegetação não existe.",
    "ind_cheat_medio": "Condução média na superfície do solo",
    "ind_cheat_medio_ajuda": "Média de `CHeat` (.flx); positivo = calor para a superfície. NÃO é "
                             "o fluxo para o interior: o FASST original não tem laje nem "
                             "ambiente interno (o fundo é fluxo fixo de 0,15 W/m²).",
    "ind_evap_media": "Calor latente médio (evaporação)",
    "ind_evap_media_ajuda": "Média de −`LHeat` (.flx); positivo = evaporação do solo. A "
                            "transpiração da folhagem não entra no .flx.",
    "ind_umidade_media": "Umidade média dos 5 cm superficiais",
    "ind_umidade_media_ajuda": "Média de `Grmoistv` (.fst), fração volumétrica.",
    "ind_t_sub_max": "T máx. do substrato (FMU)",
    "ind_t_sub_max_ajuda": "Máximo de `T_sub` da FMU.",
    "ind_amp_sub": "Amplitude diária média do substrato (FMU)",
    "ind_amp_sub_ajuda": "Média, nos dias completos, de máx − mín de `T_sub`.",
    "ind_q_laje_medio": "Fluxo médio para a laje (FMU)",
    "ind_q_laje_medio_ajuda": "Média de `q_laje` da FMU; positivo = calor entrando na laje.",
    "ind_indisponivel": "indisponível",
    "vg_parametros": "Parâmetros deste cenário",
    "vg_col_parametro": "parâmetro",
    "vg_col_valor": "valor",
    "rotulo_base": "base (caso B validado)",
    "rotulo_alterado": "parâmetros alterados",
    "param_camada_material_curto": "Material da camada superficial",
    "vg_param_padrao": "padrão do FASST",
    "vg_proveniencia": "Proveniência",
    "vg_proveniencia_texto": (
        "Código: repositório `{repo}`, commit `{commit}`, impressão digital do código `{codigo}`. "
        "Clima: `grayling_1992.met` (único do repositório). Entradas: `tests/inputs/grayling/`, "
        "copiadas para um diretório temporário; o repositório não é alterado."),

    # temperaturas
    "temp_titulo": "Temperaturas ao longo do período",
    "temp_folha": "folhagem (LVegTmp)",
    "temp_sup": "superfície do solo (SfTmp)",
    "temp_ar": "ar (ATemp, entrada)",
    "temp_sub_fmu": "substrato (T_sub)",
    "temp_folha_fmu": "folhagem (T_folha)",
    "temp_eixo": "Temperatura [°C]",
    "eixo_tempo": "Data e hora (1992)",
    "temp_dia": "Dia em destaque",
    "temp_dia_ajuda": "Padrão: o dia de maior radiação solar total do período. Não há dia de "
                      "verão neste clima.",
    "temp_dia_titulo": "Dia em destaque: {dia}",
    "eixo_hora": "Hora do dia",
    "ref_fortran_ok": "Círculos vazados: FASST-Fortran (ref_*.csv do repositório), disponível "
                      "porque este é o cenário validado. Eles caem sobre as curvas do Python e "
                      "param em 23/09/1992 6h: dali em diante o solo congela e o Python corrige o "
                      "sinal do calor latente de congelamento, que o Fortran tem trocado.",
    "ref_fortran_nao": "Sem referência do Fortran para este cenário (parâmetros alterados).",
    "ref_energyplus": "Comparação com EnergyPlus: indisponível. O repositório não tem simulação "
                      "do EnergyPlus. Seria necessário rodar o modelo de cobertura verde do "
                      "EnergyPlus (EcoRoof) com o mesmo clima de Grayling e a mesma vegetação, e "
                      "exportar em CSV horário a temperatura da folhagem e da superfície do solo.",

    # balanço
    "bal_titulo": "Balanço de energia na superfície do solo",
    "bal_nota": "Fonte: `.flx` do FASST, que descreve a superfície do SOLO sob a vegetação (o "
                "próprio arquivo diz que não inclui a componente da vegetação). Convenção do "
                "FASST: positivo = fluxo PARA a superfície. A radiação líquida é derivada aqui: "
                "SDown + SUp + IRdown + IRup.",
    "bal_rn": "radiação líquida (derivada)",
    "bal_sheat": "calor sensível (SHeat)",
    "bal_lheat": "calor latente (LHeat)",
    "bal_cheat": "condução no solo (CHeat)",
    "bal_pheat": "calor da precipitação (PHeat)",
    "bal_sum": "saldo (Sum)",
    "bal_eixo": "Fluxo [W/m²] (+ = para a superfície)",
    "bal_medias": "Médias no período [W/m²]",
    "bal_recortar": "Recortar o eixo em ±{lim:.0f} W/m²",
    "bal_fora": "Fora do eixo recortado (valores do FASST, mantidos nos dados): {lista}.",
    "bal_fora_fortran": "Os mesmos valores estão no ref_flx.csv do FASST-Fortran: o pico é do "
                        "modelo, não do painel.",
    "bal_fmu": "Fluxos disponíveis na FMU",
    "bal_fmu_le": "calor latente (LE, + = evaporação)",
    "bal_fmu_q": "fluxo para a laje (q_laje, + = entrando na laje)",

    # perfil
    "perfil_titulo_t": "Temperatura no perfil do solo",
    "perfil_titulo_u": "Umidade no perfil do solo",
    "perfil_eixo_z": "Profundidade [m]",
    "perfil_cor_t": "°C",
    "perfil_cor_u": "m³/m³",
    "perfil_zmax": "Profundidade máxima exibida [m]",
    "perfil_nos": "Nós do FASST neste cenário: {n} (de 0 a {zmax:.2f} m). O FASST espaça os nós "
                  "de forma desigual; cada faixa do mapa é um nó.",
    "perfil_indisponivel": "Perfil indisponível neste backend: a FMU não expõe o perfil por nó.",

    # comparação
    "cmp_titulo": "Comparação de cenários",
    "cmp_ajuda": "Salve até 3 cenários (cada um com os parâmetros da barra lateral no momento em "
                 "que foi rodado) e compare no mesmo gráfico.",
    "cmp_nome": "Nome do cenário",
    "cmp_nome_padrao": "Cenário {n}",
    "cmp_salvar": "Salvar cenário atual",
    "cmp_cheio": "Já há 3 cenários salvos. Remova um para salvar outro.",
    "cmp_duplicado": "Já existe um cenário com esse nome.",
    "cmp_vazio": "Nenhum cenário salvo ainda.",
    "cmp_remover": "Remover",
    "cmp_variavel": "Variável",
    "cmp_tabela": "Indicadores e diferença em relação ao 1º cenário ({ref})",
    "cmp_periodos": "Os cenários têm períodos diferentes; o gráfico mostra o trecho em comum.",
    "cmp_backends": "Há cenários de backends diferentes; só aparecem variáveis comuns.",
    "cmp_col_indicador": "indicador",
    "cmp_col_unidade": "unidade",
    "cmp_dif": "Δ {nome}",
    "cmp_parametros": "Parâmetros dos cenários salvos",

    # validação
    "val_titulo": "Validação: FASST-Python × FASST-Fortran",
    "val_texto": "Casos oficiais do repositório (fassti.inp sem edição), janela de 648 h (15/09 a "
                 "11/10/1992), comparados com os `ref_*.csv` do Fortran compilado. Os CSVs do "
                 "Fortran têm 2 a 5 casas decimais; diferença 0 significa igual nessa precisão. "
                 "A comparação vai até o 1º gelo do solo: no caso B, 199 h (até 23/09/1992 6h); "
                 "o caso A não congela na janela. Depois dele o Python corrige o sinal do calor "
                 "latente de congelamento (fasst/soil_tmp.py) e diverge do Fortran de propósito.",
    "val_caso_A": "Caso A: solo nu (2 m de areia SP)",
    "val_caso_B": "Caso B: grama curta sobre 2 m de areia SP",
    "val_rodar": "Rodar caso {caso} (~{min:.0f} min)",
    "val_nao_calculado": "O caso {caso} ainda não foi calculado. Rode `python scripts/precomputar.py` "
                         "antes da demonstração ou use o botão.",
    "val_resumo": "{arquivo}: {n} variáveis numéricas, {linhas} linhas casadas, maior diferença "
                  "absoluta = {maxdif:g}. Colunas de texto: {texto}, com {ndif:.0f} valores diferentes.",
    "val_col_variavel": "variável",
    "val_col_n": "n",
    "val_col_max": "máx |Python − Fortran|",
    "val_col_rmse": "RMSE",
    "val_col_mbe": "MBE",
    "val_col_r2": "R²",
    "val_col_unidade": "unidade",
    "val_col_nan": "ausente só de um lado",
    "val_grafico": "Sobreposição de uma variável",
    "val_arquivo": "Arquivo",
    "val_caso": "Caso",
    "val_no": "Nó (N)",
    "val_dif": "diferença (Python − Fortran)",
    "val_outros_titulo": "Outras referências",
    "val_energyplus": "EnergyPlus: indisponível. Não há simulação do EnergyPlus no repositório. Para "
                      "esta comparação (RMSE, MBE, R²) seria preciso: o mesmo clima de Grayling "
                      "(ou outro clima usado nos dois modelos), a cobertura verde modelada no "
                      "EnergyPlus (objeto Material:RoofVegetation) com LAI, altura e substrato "
                      "equivalentes, e as séries horárias de temperatura da folhagem e da "
                      "superfície do solo exportadas em CSV.",
    "val_domus": "DOMUS e medições: indisponíveis. O repositório não tem saídas do DOMUS nem "
                 "dados medidos (a coluna `tsoil` do .met está toda ausente).",

    # formatação (dependem do idioma)
    "sep_decimal": ",",
    "plotly_separadores": ",.",
    "formato_data_eixo": "%d/%m",
    "formato_data_hover": "%d/%m/%Y %H:%M",

    # exportação
    "exportar_csv": "Baixar dados (CSV)",
    "exportar_png": "PNG: use o ícone de câmera no canto do gráfico.",
    "ver_tabela": "Ver os dados em tabela",
}

_TEXTOS = {"pt": PT}


def t(chave: str, **valores):
    v = _TEXTOS[IDIOMA][chave]
    return v.format(**valores) if valores and isinstance(v, str) else v
