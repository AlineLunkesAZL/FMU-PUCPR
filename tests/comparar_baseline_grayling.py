"""Testes contra a baseline do Grayling (casos A e B, 648 h; ate a 1a hora com gelo, ver abaixo).

    python -B tests/comparar_baseline_grayling.py              # adaptador da FMU x baseline
    python -B tests/comparar_baseline_grayling.py --passo      # FasstStep x baseline (dividido = inteiro)
    python -B tests/comparar_baseline_grayling.py --controle   # baseline x baseline (deve passar)

A baseline (`tests/reference/`) e a saida do `fasst_driver.main`, o FASST inteiro.

- `--passo`: a `FasstStep` (FASST dividido em `__init__` + `step()`) recebe o `.met` completo,
  registro a registro. Compara todas as colunas que ela devolve com o mesmo nome da baseline,
  na precisao impressa (meia unidade da ultima casa gravada).
- padrao: `FasstAdaptador.passo` recebe so as entradas da FMU, em SI (o adaptador calcula a
  data e o zenite). Compara as colunas do `MAPA`, tambem na precisao impressa.

Sai com codigo 1 se algum caso diverge, apontando o primeiro instante e a primeira coluna.

Convencoes:
- passo k usa a linha k do .met (meteorologia do FIM do passo, como o FASST); nao ha
  deslocamento de serie, que so existe nos testes com fmpy.
- contorno="fasst_original": fundo com 0,15 W/m2 + lencol freatico.
- saidas gravadas em tests/saida/ (fora do git).
- so compara ate a 1a hora com gelo na baseline (`antes_do_gelo`): dali em diante o calor
  latente de congelamento tem o sinal corrigido em fasst/soil_tmp.py e o FASST-Python difere do
  Fortran de proposito. Caso A: sem gelo, 648 h. Caso B: sem gelo desde a Fase 3, 648 h.
"""
import csv
import datetime
import os
import sys

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ)

from fasst.fasst_step import FasstParameters, FasstStep, LowVegetation, SoilLayer  # noqa: E402
from fasst_adaptador import FasstAdaptador  # noqa: E402

DT = 3600.0
ENTRADAS = os.path.join(RAIZ, "tests", "inputs", "grayling")
MET = os.path.join(ENTRADAS, "grayling_1992.met")
REF = os.path.join(RAIZ, "tests", "reference")
SAIDA = os.path.join(RAIZ, "tests", "saida")
TEMPO = ["time_s", "Year", "JD", "Hr", "M"]
INICIO = datetime.datetime(1992, 1, 1) + datetime.timedelta(days=259 - 1)  # 1o registro do .met

# saida do adaptador -> coluna da baseline, por arquivo (docs/anexos-variaveis.md).
# Sinal do flx: positivo = para a superficie, logo LHeat = -LE (LE > 0 = evaporacao).
MAPA = {
    "fst": {"Grtemp": lambda s: s["T_sub"], "Grmoistv": lambda s: s["theta"]},
    "flx": {"LHeat": lambda s: -s["LE"]},
    "vgt": {"LVegTmp": lambda s: s["T_folha"]},
}
CASOS = {"A": dict(vegl_type=0, arquivos=["fst", "flx"]),
         "B": dict(vegl_type=2, arquivos=["fst", "flx", "vgt"])}


def parametros(caso):
    """fassti.inp do caso + cabecalho do .met, como o driver le."""
    return FasstParameters(
        lat=44.7, lon=-84.64, elev=351.8, timeoffset=-4.0, timstep=1.0, iheight=2.0,
        mflag=9999.0,                                    # cabecalho do .met
        mgap=2, gwl=-1.0, frozen=100, mstflag=1, vitd_index=1,
        layers=[SoilLayer(6, 2.0)],                      # SP, 2 m
        low_veg=LowVegetation(CASOS[caso]["vegl_type"]),  # 999 no fassti.inp = None aqui
        tables_dir=ENTRADAS,
        max_steps=979, open_ended=False)                 # iend do driver = registros do .met


def ler_csv(caminho):
    with open(caminho, newline="") as f:
        linhas = list(csv.reader(f))
    return linhas[0], linhas[1:]


def ler_met(caminho):
    """Linha 1 = cabecalho numerico, linha 2 = nomes, linha 3 = unidades, depois dados."""
    with open(caminho) as f:
        f.readline()
        nomes = f.readline().split()
        f.readline()
        return [dict(zip(nomes, map(float, l.split()))) for l in f if l.strip()]


def antes_do_gelo(caso):
    """Numero de horas da baseline antes da 1a com gelo em algum no do .grd (todas, se nao houver)."""
    cab, linhas = ler_csv(os.path.join(REF, f"2026-11-12-grayling-{caso}-grd.csv"))
    it, ig = cab.index("time_s"), cab.index("Ice")
    t_gelo = min((float(l[it]) for l in linhas if float(l[ig]) > 0), default=float("inf"))
    return len({l[it] for l in linhas if float(l[it]) < t_gelo})


def registro(m):
    """Linha do .met -> registro da FasstStep (as 32 colunas que o driver le)."""
    return {k.upper(): v for k, v in list(m.items())[:32]}


def entradas(m):
    """Linha do .met -> argumentos do adaptador em SI."""
    for k in ("ap", "tmp", "rh", "ws", "prec", "tsol", "ir"):
        if m[k] == 9999.0:
            raise ValueError(f"{k} ausente (9999) em JD {m['doy']:.0f} {m['hr']:.0f}h")
    return dict(T_ar=m["tmp"] + 273.15, UR=m["rh"] / 100.0, G_sol=m["tsol"], L_ceu=m["ir"],
                vento=m["ws"], chuva=m["prec"] / DT,      # chuva: mm/passo -> kg/m2s
                p_atm=m["ap"] * 100.0)                    # mbar -> Pa


def rodar(caso, tempos, modo):
    """Devolve {arquivo: (cabecalho, linhas)} com as colunas de tempo + as comparadas."""
    met = ler_met(MET)
    refs = {arq: ler_csv(os.path.join(REF, f"2026-11-12-grayling-{caso}-{arq}.csv"))[0]
            for arq in CASOS[caso]["arquivos"]}
    if modo == "passo":
        m = FasstStep(parametros(caso), registro(met[0]))
        cols = {arq: [c for c in cab if c in FasstStep.OUTPUTS] for arq, cab in refs.items()}
        extrai = {arq: [lambda s, c=c: s[c] for c in cs] for arq, cs in cols.items()}
    else:
        m = FasstAdaptador(parametros(caso), INICIO, contorno="fasst_original")
        cols = {arq: list(MAPA[arq]) for arq in refs}
        extrai = {arq: list(MAPA[arq].values()) for arq in refs}
    saida = {arq: [] for arq in refs}
    for k, t in enumerate(tempos):
        if (int(met[k]["doy"]), int(met[k]["hr"])) != (int(t[2]), int(t[3])):
            raise AssertionError(f"met e baseline desalinhados na linha {k}")
        if modo == "passo":
            s = m.step(None if k == 0 else registro(met[k]))
        else:
            s = m.passo(DT, **entradas(met[k]))
        if [s["Year"], s["JD"], s["Hr"], s["M"]] != [int(x) for x in t[1:5]]:
            raise AssertionError(f"data errada na linha {k}: {s['Year']} {s['JD']} {s['Hr']} {s['M']}")
        for arq in saida:
            saida[arq].append(list(t) + [f(s) for f in extrai[arq]])
    os.makedirs(SAIDA, exist_ok=True)
    for arq, linhas in saida.items():
        with open(os.path.join(SAIDA, f"grayling-{caso}-{arq}-{modo}.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(TEMPO + cols[arq])
            w.writerows(linhas)
    return {arq: (TEMPO + cols[arq], linhas) for arq, linhas in saida.items()}


def meia_casa(s):
    """Meia unidade da ultima casa impressa: '291.09' -> 0.005, '-0.1280E-03' -> 5e-8."""
    mant, _, exp = s.upper().partition("E")
    casas = len(mant.split(".")[1]) if "." in mant else 0
    return 0.5 * 10.0 ** (int(exp or 0) - casas) * (1 + 1e-9)


def primeira_divergencia(ref, obtido):
    """(linha, coluna, esperado, obtido) da 1a divergencia alem da precisao impressa na
    baseline, por instante e ordem de coluna."""
    cab_r, lin_r = ref
    cab_o, lin_o = obtido
    cols = [c for c in cab_r if c in cab_o and c not in TEMPO]
    ir, io = [cab_r.index(c) for c in cols], [cab_o.index(c) for c in cols]
    if len(lin_r) != len(lin_o):
        return (min(len(lin_r), len(lin_o)), "numero de linhas", len(lin_r), len(lin_o))
    for k, (r, o) in enumerate(zip(lin_r, lin_o)):
        for c, i, j in zip(cols, ir, io):
            try:
                esp, obt = float(r[i]), float(o[j])
            except ValueError:  # colunas de texto (FTU, USCS): igualdade exata
                if r[i] != o[j]:
                    return (k, c, r[i], o[j])
                continue
            if not abs(esp - obt) <= meia_casa(r[i]):  # NaN/inf divergem
                return (k, c, esp, obt)
    return None


def main(modo):
    falhou = False
    for caso in CASOS:
        n = antes_do_gelo(caso)
        refs = {arq: (lambda c: (c[0], c[1][:n]))(ler_csv(os.path.join(REF, f"2026-11-12-grayling-{caso}-{arq}.csv")))
                for arq in CASOS[caso]["arquivos"]}
        tempos = [l[:5] for l in refs["fst"][1]]
        obtidos = refs if modo == "controle" else rodar(caso, tempos, modo)
        divs = {arq: primeira_divergencia(refs[arq], obtidos[arq]) for arq in refs}
        divs = {a: d for a, d in divs.items() if d}
        cols = sum(len([c for c in obtidos[a][0] if c not in TEMPO]) for a in refs)
        if not divs:
            print(f"caso {caso} ({modo}): IGUAL A BASELINE ({cols} colunas em {', '.join(refs)}; "
                  f"na precisao impressa; {n} h, antes do 1o gelo)")
            continue
        falhou = True
        arq, (k, col, esp, obt) = min(divs.items(), key=lambda x: x[1][0])
        t = refs[arq][1][k] if k < len(refs[arq][1]) else ["?"] * 5
        print(f"caso {caso} ({modo}): DIVERGE em {arq}.{col}, linha {k} (time_s {t[0]}, dia {t[2]} "
              f"{t[3]}h): esperado {esp}, obtido {obt}, dif {abs(esp - obt) if isinstance(esp, float) else '-'}")
        for a, (k2, c2, _, _) in divs.items():
            if a != arq:
                print(f"         tambem diverge em {a}.{c2} a partir da linha {k2}")
    return 1 if falhou else 0


if __name__ == "__main__":
    sys.exit(main("controle" if "--controle" in sys.argv else
                  "passo" if "--passo" in sys.argv else "adaptador"))
