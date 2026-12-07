"""Monta o diretorio de entrada de uma execucao do FASST-Python.

Tudo e copiado do repositorio (somente leitura) para um diretorio temporario e so ali
e editado: fassti.inp gerado a partir dos parametros, .met cortado no periodo, e uma
copia da tabela de vegetacao quando o LAI ou o albedo da folhagem mudam.
"""
import re
import shutil
from pathlib import Path

from . import configuracao as cfg
from .parametros import MATERIAIS, MATERIAL_BASE, PROFUNDIDADE_TOTAL_M, Parametros

SENTINELA = "999"
VEG_LINHAS_CABECALHO = 36          # module_lowveg.py le a tabela a partir da linha 37
VEG_TIPO_GRAMA = 2


def truncar_met(texto: str, horas: int) -> str:
    """Primeiras `horas` linhas de dados do .met (3 linhas de cabecalho; a 1a traz o
    numero de registros). O corte no fim reproduz exatamente o inicio da execucao
    completa (conferido na Fase 0)."""
    linhas = texto.splitlines()
    dados = linhas[3:]
    if horas > len(dados):
        raise ValueError(f"o .met tem {len(dados)} registros; pedidos {horas}")
    cab = linhas[0].split()
    cab[0] = str(horas)
    return "\n".join([" ".join(cab), *linhas[1:3], *dados[:horas]]) + "\n"


def editar_tabela_veg(texto: str, colunas: dict[int, float], tipo: int = VEG_TIPO_GRAMA) -> str:
    """Troca valores (coluna da tabela -> valor) na linha do tipo de vegetacao `tipo`,
    sem mudar o numero de linhas do arquivo."""
    linhas = texto.splitlines()
    for i in range(VEG_LINHAS_CABECALHO, len(linhas)):
        corpo, _, comentario = linhas[i].partition("!")
        itens = [t for t in re.split(r"[\s,]+", corpo) if t]
        if itens and itens[0] == str(tipo):
            for col, v in colunas.items():
                itens[col] = f"{v:.4f}d0"
            linhas[i] = itens[0] + "  " + ", ".join(itens[1:]) + ("  !" + comentario if comentario else "")
            return "\n".join(linhas) + "\n"
    raise ValueError(f"tipo de vegetacao {tipo} nao encontrado na tabela")


def montar_fassti(p: Parametros) -> str:
    """fassti.inp do caso B (grama curta, 2 m de SP) com os parametros aplicados.

    Toda linha leva um comentario `!`: o leitor do FASST (`_strip_comment`, ponto de
    atencao 13 do fasst_driver.py) devolve texto vazio numa linha sem `!`."""
    ifola = SENTINELA if p.albedo_folhagem is None else f"{1 - p.albedo_folhagem:.4f}"
    ihfol = SENTINELA if p.altura_cm is None else f"{p.altura_cm:.2f}"
    if p.camada_material is None:
        camadas = ["1                            ! 1 camada",
                   f"{MATERIAL_BASE[1]} {PROFUNDIDADE_TOTAL_M}                      ! SP, 2 m"]
    else:
        resto = PROFUNDIDADE_TOTAL_M - p.camada_espessura_m
        camadas = ["2                            ! 2 camadas",
                   f"{MATERIAIS[p.camada_material]} {p.camada_espessura_m:.3f}    ! camada superficial",
                   f"{MATERIAL_BASE[1]} {resto:.3f}    ! SP ate 2 m"]
    if p.saturacao_inicial is None:
        umidade = ["n                            ! sem umidades iniciais"]
    else:
        u = f"{p.saturacao_inicial:.4f}"
        umidade = ["y                            ! umidades iniciais", "2    ! pontos",
                   f"0.0 {u}    ! z [m], theta/theta_max", f"{PROFUNDIDADE_TOTAL_M} {u}    ! z [m], theta/theta_max"]
    linhas = [
        f"{cfg.ARQ_MET}            ! clima",
        "0 0 2 -1                     ! infer_test single_multi_flag mgap keep",
        "-1 60 1 1 0 100 1            ! gwl vegint nprint flprint sprint frozen mstflag",
        "1                            ! vitd_index",
        "saida.fst                    ! superficie",
        "saida.grd                    ! perfil por no",
        "saida.flx                    ! fluxos",
        "saida.vgt                    ! vegetacao",
        "saida.snw                    ! neve",
        "0 0                          ! declividade orientacao",
        "0                            ! rugosidade (0 = automatica)",
        "0                            ! water_flag (terra)",
        "0 0                          ! neve inicial, SWE",
        "0                            ! gelo inicial",
        f"{VEG_TIPO_GRAMA}                            ! vegl_type: grama curta",
        f"{SENTINELA}                          ! isigfl (tabela: cobertura vem do LAI)",
        f"{SENTINELA}                          ! iepf (tabela)",
        f"{ifola}                          ! ifola = 1 - albedo",
        f"{ihfol}                          ! ihfol [cm]",
        "0                            ! vegh_type: sem dossel",
        *camadas,
        "n                            ! sem temperaturas iniciais",
        *umidade,
    ]
    return "\n".join(linhas) + "\n"


def _copiar_comuns(destino: Path, horas: int):
    destino.mkdir(parents=True, exist_ok=True)
    for t in cfg.TABELAS:
        shutil.copy(cfg.DIR_ENTRADAS / t, destino / t)
    met = (cfg.DIR_ENTRADAS / cfg.ARQ_MET).read_text(encoding="latin-1")
    (destino / cfg.ARQ_MET).write_text(truncar_met(met, horas), encoding="latin-1")


def preparar_cenario(destino: Path, p: Parametros, horas: int) -> None:
    _copiar_comuns(destino, horas)
    (destino / "fassti.inp").write_text(montar_fassti(p))
    colunas = {}
    if p.lai_max is not None:
        colunas[6] = p.lai_max
    if p.albedo_folhagem is not None:
        colunas[14] = colunas[15] = 100.0 * (1 - p.albedo_folhagem)
    if colunas:
        veg = destino / "FASST_defaultvegprop.inp"
        veg.write_text(editar_tabela_veg(veg.read_text(encoding="latin-1"), colunas),
                       encoding="latin-1")


def preparar_caso_oficial(destino: Path, caso: str, horas: int) -> None:
    """Caso A ou B com o fassti.inp do repositorio, sem nenhuma edicao."""
    _copiar_comuns(destino, horas)
    shutil.copy(cfg.DIR_ENTRADAS / cfg.CASOS_OFICIAIS[caso] / "fassti.inp", destino / "fassti.inp")
