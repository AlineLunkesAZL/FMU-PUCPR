"""Testa a FMU sem o DOMUS: fmpy faz o papel do mestre, com o Grayling (caso B).

    python -B tests/rodar_fmu.py GreenRoofFMU.fmu [n_passos]     # padrao: 648

1) valida o modelDescription.xml
2) roda a FMU passo a passo, como o DOMUS faria: antes de doStep(t, dt) seta as entradas do
   FIM do passo (registro de t+dt); antes de exitInitializationMode, as de t0
3) roda o adaptador em Python puro com os mesmos dados e parametros e compara (FMU == Python)
4) compara a FMU com a baseline (FASST inteiro), na precisao impressa

Sai com codigo 1 se a validacao falha ou se a FMU difere do Python ou da baseline.
"""
import dataclasses
import os
import shutil
import sys

from fmpy import extract, read_model_description
from fmpy.fmi2 import FMU2Slave
from fmpy.validation import validate_fmu

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ)
sys.path.insert(0, os.path.join(RAIZ, "tests"))

from comparar_baseline_grayling import (DT, INICIO, MAPA, MET, REF, TEMPO, antes_do_gelo,  # noqa: E402
                                        entradas, ler_csv, ler_met, parametros, primeira_divergencia)
from fasst_adaptador import FasstAdaptador  # noqa: E402
from greenroof_fmu import SAIDAS  # noqa: E402

fmu = sys.argv[1]
n = int(sys.argv[2]) if len(sys.argv) > 2 else 648
met = ler_met(MET)[:n]

problemas = validate_fmu(fmu)
print("1) validacao:", "OK" if not problemas else problemas)

md = read_model_description(fmu)
vr = {v.name: v.valueReference for v in md.modelVariables}
pasta = extract(fmu)
s = FMU2Slave(guid=md.guid, unzipDirectory=pasta,
              modelIdentifier=md.coSimulation.modelIdentifier, instanceName="telhado")
s.instantiate()
s.setupExperiment(startTime=0.0)
s.enterInitializationMode()                  # parametros: os padrao da FMU = caso B do Grayling


def seta(m):
    e = entradas(m)
    s.setReal([vr[k] for k in e], list(e.values()))


def le():
    return s.getReal([vr[k] for k in SAIDAS])


seta(met[0])
s.exitInitializationMode()
res = [le()]
for k in range(1, n):
    seta(met[k])                             # meteorologia do fim do passo
    s.doStep(currentCommunicationPoint=(k - 1) * DT, communicationStepSize=DT)
    res.append(le())
s.terminate()
s.freeInstance()
shutil.rmtree(pasta, ignore_errors=True)
print(f"2) FMU rodou: {len(res)} passos")

# mesmo calculo sem FMU: parametros da FMU (tabelas do pacote, open_ended=True)
p = dataclasses.replace(parametros("B"), max_steps=8784, open_ended=True,
                        tables_dir=os.path.join(RAIZ, "fasst", "tabelas"))
a = FasstAdaptador(p, INICIO)
dif = 0.0
for k in range(n):
    py = a.passo(DT, **entradas(met[k]))
    dif = max(dif, max(abs(f - py[nome]) for f, nome in zip(res[k], SAIDAS)))
print(f"3) max |FMU - Python| em {', '.join(SAIDAS)} = {dif:.3e}", "OK" if dif < 1e-9 else "DIVERGE")

# FMU x baseline (FASST inteiro), na precisao impressa, nas colunas do MAPA, ate o 1o gelo
divs = []
nb = min(n, antes_do_gelo("B"))
for arq, mapa in MAPA.items():
    ref = ler_csv(os.path.join(REF, f"2026-11-12-grayling-B-{arq}.csv"))
    linhas = [l[:5] + [f(dict(zip(SAIDAS, r))) for f in mapa.values()]
              for l, r in zip(ref[1][:nb], res)]
    d = primeira_divergencia((ref[0], ref[1][:nb]), (TEMPO + list(mapa), linhas))
    if d:
        divs.append(f"{arq}.{d[1]} linha {d[0]}: esperado {d[2]}, obtido {d[3]}")
print(f"4) FMU x baseline ({nb} h, antes do 1o gelo):", "IGUAL (precisao impressa)" if not divs else "; ".join(divs))
sys.exit(0 if not problemas and dif < 1e-9 and not divs else 1)
