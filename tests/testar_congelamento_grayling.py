"""Congelamento no Grayling, caso B: as madrugadas de 23 e 24/09/1992.

    python -B tests/testar_congelamento_grayling.py

Roda o adaptador da FMU de 15/09 0h a 24/09 23h (240 h) com o limite de iteracoes do Newton
(`fasst.new_profile._MAXITER`) em 10 (o do Fortran), 20 e 50, e confere:

1. o minimo da superficie (T_sub) em 23/09 e em 24/09 varia no maximo 0,1 C entre os tres:
   uma temperatura fisica nao pode depender do limite de iteracoes;
2. a superficie so fica abaixo de 0 C em hora com o ar abaixo de 0 C;
3. de uma hora para a outra, com a superficie abaixo de 0,5 C em alguma das duas, ela nao muda
   mais que a variacao do ar + 1 C (sem salto que o clima nao explique). Excecao: a hora em que
   ela esfria e para em 0 C, o patamar da agua comecando a congelar;
4. theta fica entre 0 e a porosidade do solo SP (0,375);
5. com maxiter 10, as horas em que o Newton do perfil aceitou algum subpasso sem convergir
   (saida `n_nao_conv` do adaptador > 0) sao exatamente as medidas em NAO_CONVERGE. Se uma
   mudanca no FASST muda essa lista, o teste avisa; confira e atualize a lista.

Com o sinal do calor latente do Fortran (antes da correcao em fasst/soil_tmp.py), 1, 2, 3 e 5
falham: 23/09 vai a -4,19 / -3,24 / -7,40 C e 24/09 a -1,32 C com o ar a +0,8 C, e o Newton
para em maxiter em 23/09 7-9h e 24/09 6h e 8h.
Sai com codigo 1 se algum criterio falha.
"""
import os
import sys

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ)
sys.path.insert(0, os.path.join(RAIZ, "tests"))

import fasst.new_profile as npm  # noqa: E402
from comparar_baseline_grayling import DT, INICIO, MET, entradas, ler_met, parametros  # noqa: E402
from fasst_adaptador import FasstAdaptador  # noqa: E402

HORAS = 240
DIAS = {267: "23/09", 268: "24/09"}
POROSIDADE = 0.375
# (dia juliano, hora) com n_nao_conv > 0, medido com maxiter 10 depois das correcoes da agua (testes 37 a 41):
# 17/09 2h. O Newton sai ali pelo detector de oscilacao, antes do limite, entao o criterio 1 nao mede
# o efeito dessa hora. A superficie nao desce a 0 C em 23 e 24/09 (minimos +7,5 e +8,9 C), entao os
# criterios 2 e 3 passam sem exercitar o gelo.
NAO_CONVERGE = [(261, 2)]


def rodar(maxiter):
    """[(doy, hora, T_sub em C, T_ar em C, theta, n_nao_conv)] das 240 h, com _MAXITER trocado
    so aqui."""
    met = ler_met(MET)[:HORAS]
    original, npm._MAXITER = npm._MAXITER, maxiter
    try:
        a = FasstAdaptador(parametros("B"), INICIO, contorno="fasst_original")
        return [(int(m["doy"]), int(m["hr"]), s["T_sub"] - 273.15, m["tmp"], s["theta"], s["n_nao_conv"])
                for m, s in ((m, a.passo(DT, **entradas(m))) for m in met)]
    finally:
        npm._MAXITER = original


def main():
    serie = {n: rodar(n) for n in (10, 20, 50)}
    falhas = []
    for doy, dia in DIAS.items():
        mins = {n: min(t for d, _, t, *_ in s if d == doy) for n, s in serie.items()}
        txt = " / ".join(f"{v:+.2f}" for v in mins.values())
        print(f"1) minimo da superficie em {dia} (maxiter 10/20/50): {txt} C")
        if max(mins.values()) - min(mins.values()) > 0.1:
            falhas.append(f"1) {dia}: o minimo depende do limite de iteracoes ({txt} C)")
    s = serie[10]
    for d, h, t, ar, *_ in s:
        if t < 0 and ar >= 0:
            falhas.append(f"2) dia {d} {h}h: superficie {t:+.2f} C com o ar a {ar:+.1f} C")
    for (d0, h0, t0, a0, *_), (d1, h1, t1, a1, *_) in zip(s, s[1:]):
        parou_em_zero = t1 < t0 and abs(t1) < 0.01
        if min(t0, t1) < 0.5 and abs(t1 - t0) > abs(a1 - a0) + 1.0 and not parou_em_zero:
            falhas.append(f"3) dia {d1} {h1}h: superficie {t0:+.2f} -> {t1:+.2f} C, ar {a0:+.1f} -> {a1:+.1f} C")
    for d, h, _, _, th, _ in s:
        if not 0.0 <= th <= POROSIDADE:
            falhas.append(f"4) dia {d} {h}h: theta {th:.4f} fora de [0, {POROSIDADE}]")
    nc = sorted((d, h) for d, h, *_, n in s if n > 0)
    print("5) horas com subpasso aceito sem convergir (maxiter 10):", ", ".join(f"{d}/{h}h" for d, h in nc))
    if nc != NAO_CONVERGE:
        falhas.append(f"5) horas sem convergir mudaram: {nc}, esperado {NAO_CONVERGE}")
    for f in falhas:
        print("FALHA", f)
    print("OK: congelamento de 23 e 24/09" if not falhas else f"{len(falhas)} falha(s)")
    return 1 if falhas else 0


if __name__ == "__main__":
    sys.exit(main())
