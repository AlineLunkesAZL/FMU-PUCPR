"""Testes do fasst/ contra soluções conhecidas (pente fino, Etapa 2b). Roda no CI.

Os testes de condução (1 e 2) isolam o núcleo de soil_tmp, trocando em memória, só neste
processo, as funções injetadas na FasstStep:
- `th_param` passa a dar k e ρc constantes nos nós de solo;
- `flow_param` e `soil_moisture` deixam a água parada;
- `surfenergy` passa a dar o fluxo de superfície pedido, com derivada 0;
- o fluxo do fundo (`qb` em soil_tmp) recebe o valor pedido.
O resto (malha, Crank-Nicolson, Newton) é o código de verdade.

Os testes 3 a 5 usam o modelo inteiro, com forçante sintética de solo nu.

1. Degrau semi-infinito (erfc). Fluxo constante q na superfície e fundo isolado:
   T = T0 + (2q/k)·[√(αt/π)·exp(−z²/4αt) − (z/2)·erfc(z/(2√(αt)))].
   Passa desde a correção B1 (o fim de new_profile guarda o estado do fim do último subpasso).
2. Estado estacionário linear. Perfil inicial linear e fluxos iguais em cima e embaixo
   (−k·G na superfície, +k·G no fundo): o perfil não pode mudar.
3. Patamar de Stefan. Solo nu a +2 °C sob ar a −10 °C, sem sol. A frente de congelamento,
   entre o nó congelado mais fundo e o seguinte, tem de conter a posição de Stefan
   X = √(2·k_f·∫(0 − T_sup)dt / (ρ_w·L·θ)), com k_f e θ do próprio modelo e uma folga de 25 %.
   Se o calor latente tiver o sinal errado (congelar esfriar o nó, como antes do PR #7), o teste
   tem de falhar. Rode com --sinal-antigo para ver.
4. Resfriamento só por LW. Sem sol, sem vento e com ar seco: a variação da entalpia da coluna
   tem de seguir o saldo de onda longa (até 11 %), e o sensível mais o latente têm de ser pequenos.
   A entalpia usa os volumes de controle do soil_tmp (delzs, e o espaçamento inteiro no topo).
   Passa desde as correções B1 e B11.
5. Princípio do máximo. No caso 3, nenhum nó pode passar de max(T0, T_ar).
   Passa desde a mudança de fase por entalpia (B2/B4), com o subpasso de 300 s e com o de 42 s (D1).

6. Capacidade térmica da rasteira (caso B). A folhagem é um nó do perfil (`VG`) com Δz = altura
   da folhagem e ρc = sigfl·SPHVEG·ρ_água (th_param.py:430-432). Ela pode guardar no máximo
   2·10⁴ J/m²K, o que já corresponde a 5,7 kg/m² de planta fresca com c = 3500 J/kgK.
   FALHA ESPERADA: guarda 1,2·10⁶ J/m²K, como uma laje de água de ~30 cm. É a causa do atraso
   de ~4 h da folhagem (Etapa 3 do pente fino).
7. Volume do nó de cima do solo sob a rasteira. O Δz do nó deve ser a metade da distância ao nó
   de baixo (0,0075 m). O new_profile usava metade da distância entre os vizinhos, e a metade de
   baixo da folhagem entrava como solo (0,24 m), o que atrasava a superfície do solo (Etapa 3).
   Passa desde a Fase 4 (C4).
   8b. Os volumes térmicos do solo, do fundo ao topo, somam a altura da coluna. O fundo foi
   corrigido na Fase 2 (B8); a soma com rasteira fecha desde a Fase 4 (C4).
   8c. Água que entra num nó de fronteira de uma coluna isotérmica não muda a temperatura dele, com
   e sem rasteira. Passa sem rasteira desde a Fase 2 (B8) e com rasteira desde a Fase 4 (C4).

8. Subpasso interno do caso B. O initprofile calcula o critério de estabilidade de cada nó,
   0,45·Δz²·ρc/k, e o subpasso deve ficar abaixo do menor deles. Passa desde a
   correção D1 (o piso de 300 s saiu).

9. Evaporação do solo (caso A). A água que passa pelo topo (qtopv) tem de ser a do latente do solo,
   LEg/(ρ_água·L), com o mesmo sinal, e tem de sair da coluna. O Fortran a limitava a ~1e-15 m/s
   (qv_max, só com a condutividade do vapor) e trocava o sinal: evaporar punha água no solo.
10. Interceptação da chuva pela rasteira. O Fortran somava à lâmina (m) a taxa de chuva (m/s) e zerava
   o que ficasse abaixo de 1e-6 m. Corrigido (TR-04-25, eqs. 25 a 27): passa. Ver também 37 e 38.

11. Projeção das folhas esféricas. Com a distribuição esférica de ângulos foliares, a projeção
   média vale G(θ) = 0,5 em qualquer direção (Ross, 1981). Dava 0,20, porque
   o núcleo leva um 2/π de "ajuste" (module_canopy.py:621) e a integral em θk usa o passo
   1/n em vez de (π/2)/n (module_canopy.py:681). A espessura óptica do dossel fica 2,5 vezes
   menor (Etapa 6 do pente fino). Corrigido: passa.
12. Conservação da radiação no dossel. Com folhas e solo negros, tudo que vem do céu é
   absorvido pelas folhas ou pelo solo. A matriz Sij sai de fmatrix como [fonte, destino], e
   radiosity, feval e output a leem como [destino, fonte]: o dossel absorvia 1,5 vez o que o céu
   manda (Etapa 6). Corrigido (Sij transposta em smatrix): passa.
13. Ar dentro do dossel. canopy_met fazia tai = ta[°C]·fator do perfil, e o desvio em relação ao
   ar acima dependia da origem da escala: 0 com o ar a 0 °C, −2,1 K a 20 °C, de dia (Etapa 6).
   Passa desde a Fase 5: o ar de cada camada parte do ar acima do dossel (Deardorff).
14. Transmissão difusa do dossel. Sem colisão, a transmissão difusa de um dossel de folhas
   esféricas é a de Beer-Lambert, 2∫exp(−G·ΣΩ(LAI+SAI)/μ)·μ dμ, com G = 0,5. O modelo dava 4 vezes
   mais (0,32 contra 0,076), pelo caso 11 e pelo teto t1 <= 1 da espessura óptica de cada camada
   (gap_prob), que não aparecia porque G estava baixo (Etapa 6). Corrigidos os dois: passa.
15 a 17. Casos-limite do dossel, 24 h, no nó de cima do solo, com folga de 0,5 K. Mudam a tabela
   de vegetação (veg_prp) depois de veg_proph. A mista é empilhada (TR-04-25, seção 3: a rasteira
   por baixo do dossel), então:
   15. a alta com LAI 1e-3 deve tender ao solo sem vegetação;
   16. a mista com fração de alta 0 deve ser igual à rasteira;
   17. a mista com fração de alta 1 é comparada com a alta também com fração 1: numa mistura de
       áreas seriam iguais; na montagem empilhada, a diferença é a rasteira sob o dossel.
   Davam 7,3, 16,7 e 8,5 K (Fase 4): com LAI ou fração 0 o dossel continuava ligado, irradiando
   sem trocar calor (Etapa 6). Os casos 15 e 16 passam desde a Fase 5: o que chega ao solo é ponderado pela
   fração do dossel, e a fração some com as folhas. FALHA ESPERADA no 17, 3,9 K: ele supõe a
   mistura por áreas, e com a rasteira sob o dossel a diferença é o efeito dela no solo. A escolha
   entre as duas montagens é do grupo.

18. Camada-limite das folhas do dossel. A resistência 1/(cf·U) deve ficar em dezenas de s/m. O
   canopy_moist usava cf = 1 + 0,3/U, sem o 0,01 do coeficiente de Deardorff (1978; TR-04-25,
   eq. 10): ficava entre 0,25 e 3 s/m (Etapa 7). Passa desde a Fase 5, junto com a emissão de
   onda longa das camadas (caso 50).
19. Estômatos da rasteira (caso B). A resistência estomática não pode ficar abaixo de
   rsmin/LAI. O lowveg_met comparava a umidade das raízes, ponderada por rk, com a soma do ponto
   de murcha e da capacidade de campo de todos os nós, sem peso; f2 ficava 0, e com f2 = 0 a
   resistência ficava em 0 (estômatos abertos ao máximo), onde o IFS a leva ao infinito (Etapa 7).
   Passa desde a Fase 3; o dossel, desde a Fase 5 (caso 49).
20. Folha seca do dossel mais quente que o ar: sem orvalho possível, ela não pode receber calor
   latente. O canopy_moist calculava o fluxo como (q_af − rpp·q_sat); com rpp = 0 sobrava q_af, e a
   folha recebia condensação do ar sem limite, até 8·10⁴ W/m² (Etapa 7). Passa desde a Fase 5, com
   rpp·(q_af − q_sat) (TR-04-25, eq. 64).
21. Folha da rasteira com estômatos fechados (caso B). O mesmo que o caso 20, no sflux da
   folha (sflux.py:487, lh·(q_af − r1·q_sat) com r1 = rpp): o latente recebido não pode passar
   do que o orvalho permite, lh·(q_af − q_sat). Passava em 94 W/m² nas primeiras 36 h (Etapa 7).
   Passa desde a Fase 3.
22 a 61. Convergência, congelamento, rasteira, água, troca com vento fraco e dossel: a lista está em
   tests/README.md, e o critério de cada um, na docstring da função.

Uma FALHA ESPERADA documenta um erro do código atual sem deixar o CI vermelho. Se o teste
passar a valer (alguém corrigiu o erro), o script acusa, para que a marcação seja retirada.

Saída 0 quando tudo está como esperado.
"""
import contextlib
import copy
import dataclasses
import math
import sys
import types
from pathlib import Path

AQUI = Path(__file__).resolve().parent
sys.path[:0] = [str(AQUI.parent), str(AQUI)]

from comparar_baseline_grayling import MET, ler_met, parametros, registro  # noqa: E402
import fasst.fasst_main as fm  # noqa: E402
import fasst.new_profile as npm  # noqa: E402
import fasst.soil_tmp as stm  # noqa: E402
from fasst.surfenergy import newdrag  # noqa: E402
from fasst.constants import LHFUS, TREF  # noqa: E402
from fasst.functions import Phase, thconds  # noqa: E402
from fasst.indices import MetCol  # noqa: E402
from fasst.fasst_step import FasstStep, LowVegetation, SoilLayer  # noqa: E402

SIGMA = 5.67e-8
RHO_W, RHO_GELO = 1000.0, 917.0
ANCORA_QB = "qb = 2.0 * 7.5e-2"
BASE = ler_met(MET)[0]


def _soil_tmp_modificado(nome, trocas):
    src = Path(stm.__file__).read_text(encoding="utf-8")
    for a, b in trocas:
        assert src.count(a) == 1, a
        src = src.replace(a, b)
    mod = types.ModuleType(nome)
    mod.__package__ = "fasst"
    sys.modules[nome] = mod
    exec(compile(src, stm.__file__, "exec"), mod.__dict__)
    return mod


@contextlib.contextmanager
def trocar(**novos):
    """Troca atributos de fm/npm só dentro do bloco."""
    alvos = {"soil_tmp": fm, "th_param": fm, "flow_param": fm, "soil_moisture": fm, "surfenergy": npm, "_mudar_fase": npm}
    antigos = {k: getattr(alvos[k], k) for k in novos}
    try:
        for k, v in novos.items():
            setattr(alvos[k], k, v)
        yield
    finally:
        for k, v in antigos.items():
            setattr(alvos[k], k, v)


def forcante(k, ta, ws=2.0, rh=80.0, eps_ceu=0.95):
    m = dict(BASE)
    m.update(doy=259 + k // 24, hr=k % 24, tmp=ta, rh=rh, ws=ws, prec=0.0, tsol=0.0, dir=0.0, dif=0.0,
             ir=eps_ceu * SIGMA * (ta + TREF) ** 4, zen=120.0)
    return registro(m)


def modelo(t0_perfil, theta, ta, **kw):
    """t0_perfil: lista de (profundidade m, °C)."""
    p = parametros("B")
    p.low_veg = LowVegetation(0)
    p.initial_temperatures = list(t0_perfil)
    p.initial_moistures = [(0.0, theta), (2.0, theta)]
    return FasstStep(p, forcante(0, ta, **kw))


def prof(st, i):
    return float(st.nz[st.nnodes] - st.nz[i])


def entalpia(st):
    """Entalpia da coluna com os volumes que o soil_tmp usa: delzs, e meio espaçamento no fundo e no topo (B8, C4)."""
    n = st.nnodes
    dz = [float(st.delzs[i]) for i in range(1, n)] + [0.5 * float(st.nz[n] - st.nz[n - 1])]
    dz[0] *= 0.5
    return sum(dz[j] * (float(st.grspheat[j + 1]) * (float(st.stt[j + 1]) - TREF)
                        - RHO_GELO * LHFUS * float(st.ice[j + 1])) for j in range(n))


def nucleo_conducao(K, C, q_sup, q_fundo_para_cima):
    """Funções trocadas para os testes 1 e 2 (ver docstring do módulo)."""
    th0, fp0, se0 = fm.th_param, fm.flow_param, npm.surfenergy
    st_qb = _soil_tmp_modificado("fasst._st_qb", [(ANCORA_QB, f"qb = {-2.0 * q_fundo_para_cima!r}")])

    def th_param(st, *a, **k):
        r = th0(st, *a, **k)
        for i in range(1, st.nnodes + 1):
            st.grthcond[i], st.grspheat[i] = K, C
        return r

    def flow_param(st, *a, **k):
        r = fp0(st, *a, **k)
        for nome in ("flowu", "flowl", "fv1", "vin"):
            getattr(st, nome)[:] = 0.0
        return r

    def surfenergy(*a, **k):
        return dataclasses.replace(se0(*a, **k), isurfg=q_sup, disurfg=0.0)

    return dict(th_param=th_param, flow_param=flow_param, surfenergy=surfenergy,
                soil_moisture=lambda st, *a: (0.0, 0.0, 0.0, 0.0, 0.0), soil_tmp=st_qb.soil_tmp)


def teste_erfc():
    K, C, T0, Q = 1.0, 2.0e6, 10.0, 50.0
    alfa, pior = K / C, 0.0
    with trocar(**nucleo_conducao(K, C, Q, 0.0)):
        m = modelo([(0.0, T0), (2.0, T0)], 0.15, T0)
        for k in range(24):
            m.step(None if k == 0 else forcante(k, T0))
            if k + 1 in (6, 12, 24):
                st, t = m.state, (k + 1) * 3600.0
                sup = 2 * Q / K * math.sqrt(alfa * t / math.pi)
                for i in range(1, st.nnodes + 1):
                    z = prof(st, i)
                    if z <= 0.6:
                        ex = 2 * Q / K * (math.sqrt(alfa * t / math.pi) * math.exp(-z * z / (4 * alfa * t))
                                          - z / 2 * math.erfc(z / (2 * math.sqrt(alfa * t))))
                        pior = max(pior, abs(float(st.stt[i]) - TREF - T0 - ex) / sup)
    ok = pior <= 0.10
    return ok, f"maior erro / subida da superfície = {pior:.3f} (limite 0,10)"


def teste_linear():
    K, C, G = 1.0, 2.0e6, 5.0                     # G = dT/d(profundidade), K/m
    T_sup = 5.0
    perfil = [(0.0, T_sup), (2.0, T_sup + 2.0 * G)]
    with trocar(**nucleo_conducao(K, C, -K * G, K * G)):
        m = modelo(perfil, 0.15, T_sup)
        st = m.state
        ini = {i: (prof(st, i), float(st.stt[i])) for i in range(1, st.nnodes + 1)}
        for k in range(48):
            m.step(None if k == 0 else forcante(k, T_sup))
        st = m.state
        pior = max(abs(float(st.stt[i]) - ini[i][1]) for i in range(1, st.nnodes + 1))
        lin = max(abs(float(st.stt[i]) - TREF - (T_sup + G * prof(st, i))) for i in range(1, st.nnodes + 1))
    ok = pior <= 0.05
    return ok, (f"maior mudança do perfil em 48 h = {pior:.3f} K (limite 0,05); "
                f"afastamento do perfil linear no fim = {lin:.3f} K")


def _latente_invertido():
    """npm._mudar_fase com o calor latente ao contrario: congelar esfria o no em vez de aquece-lo (o erro de
    sinal de antes do PR #7, agora na mudanca de fase por entalpia)."""
    certo = npm._mudar_fase

    def errado(st, *a):
        antes = {i: float(st.stt[i]) for i in range(1, st.nnodes + 1)}
        certo(st, *a)
        for i, t in antes.items():
            st.stt[i] = 2.0 * t - st.stt[i]

    return errado


def _congelar(horas, sinal_antigo=False):
    troca = {"_mudar_fase": _latente_invertido()} if sinal_antigo else {}
    T0, TA, regs = 2.0, -10.0, []
    with trocar(**troca):
        m = modelo([(0.0, T0), (2.0, T0)], 0.3, TA)
        st = m.state
        theta0 = {i: float(st.soil_moist[i]) for i in range(1, st.nnodes + 1)}
        int_dT = 0.0
        for k in range(horas):
            o = m.step(None if k == 0 else forcante(k, TA))
            st = m.state
            int_dT += max(0.0, TREF - o["Grtemp"]) * 3600.0
            regs.append(dict(k=k + 1, int_dT=int_dT, Tmax=max(float(st.stt[i]) - TREF for i in range(1, st.nnodes + 1)),
                             nos=[(prof(st, i), float(st.ice[i]), float(st.grthcond[i]), theta0.get(i, 0.0))
                                  for i in range(1, st.nnodes + 1)]))
    return regs, T0, TA


def teste_stefan(sinal_antigo=False):
    regs, _, _ = _congelar(48, sinal_antigo)
    linhas, ok = [], True
    for r in regs:
        if r["k"] not in (12, 24, 36, 48):
            continue
        nos = sorted(r["nos"])                                   # da superfície para baixo
        cong = [n for n in nos if n[1] > 1e-6]
        livres = [n for n in nos if n[1] <= 1e-6 and n[0] > (cong[-1][0] if cong else -1)]
        if not cong or not livres:
            ok = False
            linhas.append(f"{r['k']} h: sem frente definida")
            continue
        kf = sum(n[2] for n in cong) / len(cong)
        theta = sum(n[3] for n in cong) / len(cong)
        X = math.sqrt(2 * kf * r["int_dT"] / (RHO_W * LHFUS * theta))
        a, b = cong[-1][0], livres[0][0]
        dentro = a - 0.25 * X <= X <= b + 0.25 * X
        ok &= dentro
        linhas.append(f"{r['k']} h: Stefan {X:.3f} m, frente entre {a:.3f} e {b:.3f} m {'ok' if dentro else 'FORA'}")
    return ok, "; ".join(linhas)


def teste_lw():
    T0 = 15.0
    m = modelo([(0.0, T0), (2.0, T0)], 0.15, T0, ws=0.0, rh=5.0, eps_ceu=0.7)
    H0, lw, turb = entalpia(m.state), 0.0, 0.0
    for k in range(24):
        o = m.step(None if k == 0 else forcante(k, T0, ws=0.0, rh=5.0, eps_ceu=0.7))
        lw += (o["IRdown"] + o["IRup"]) * 3600.0
        turb += (o["SHeat"] + o["LHeat"]) * 3600.0
    dH = entalpia(m.state) - H0
    e1 = abs(dH - lw) / abs(lw)
    e2 = abs(turb) / abs(lw)
    ok = e1 <= 0.11 and e2 <= 0.15
    return ok, (f"ΔH = {dH / 1e6:.3f} MJ/m², ∫LW = {lw / 1e6:.3f} MJ/m², ∫(sensível + latente) = {turb / 1e6:.3f} MJ/m²; "
                f"|ΔH − ∫LW|/|∫LW| = {e1:.3f} (limite 0,11), |turb|/|∫LW| = {e2:.2f} (limite 0,15)")


def teste_maximo():
    regs, T0, TA = _congelar(120)
    pior = max(regs, key=lambda r: r["Tmax"])
    ok = pior["Tmax"] <= max(T0, TA) + 0.1
    return ok, f"maior temperatura {pior['Tmax']:.2f} °C na hora {pior['k']}; limite {max(T0, TA) + 0.1:.1f} °C"


def _rasteira_caso_b(horas=8):
    met = ler_met(MET)
    m = FasstStep(parametros("B"), registro(met[0]))
    for k in range(horas):
        m.step(None if k == 0 else registro(met[k]))
    st = m.state
    n = st.nnodes
    assert st.ntemp == n + 1 and st.node_type[n + 1] == "VG", (st.ntemp, st.node_type[n + 1])
    return st, n


def teste_capacidade_folhagem():
    st, n = _rasteira_caso_b()
    hfol = float(st.nz[n + 1] - st.nz[n])
    cap = float(st.grspheat[n + 1]) * hfol
    ok = cap <= 2.0e4
    return ok, f"folhagem: ρc {float(st.grspheat[n + 1]):.3g} J/m³K × {hfol:.3f} m = {cap:.3g} J/m²K (limite 2e4)"


def teste_volume_no_superficie():
    """C4: o volume que o soil_tmp recebe para o nó de cima do solo (delzt) é o da metade de baixo."""
    visto = {}
    original = fm.soil_tmp

    def sonda(st, *a, **k):
        visto["zt"], visto["delzt"] = [float(x) for x in a[12]], [float(x) for x in a[13]]
        return original(st, *a, **k)

    with trocar(soil_tmp=sonda):
        st, n = _rasteira_caso_b(2)
    zt, delzt = visto["zt"], visto["delzt"]
    usado, fisico = delzt[n], 0.5 * (zt[n] - zt[n - 1])
    ok = usado <= fisico + 1e-9
    return ok, (f"nó de cima do solo: Δz usado {usado:.4f} m, metade da distância ao nó de baixo {fisico:.4f} m; "
                f"capacidade {float(st.grspheat[n]) * usado:.3g} contra {float(st.grspheat[n]) * fisico:.3g} J/m²K")


def teste_volumes_do_fundo():
    """B8: fundo e topo do solo sao fronteiras; a soma dos volumes dos nos 1 a nnodes tem de dar a
    profundidade da coluna, com solo nu (caso A, o no de cima e o ntemp) e com rasteira (caso B)."""
    met = ler_met(MET)
    original = fm.soil_tmp
    ok, partes = True, []
    for caso in "AB":
        visto = {}

        def sonda(st, *a, **k):
            visto["zt"], visto["delzt"] = [float(x) for x in a[12]], [float(x) for x in a[13]]
            visto["n"] = int(st.nnodes)
            return original(st, *a, **k)

        with trocar(soil_tmp=sonda):
            m = FasstStep(parametros(caso), registro(met[0]))
            m.step(None)
        zt, delzt, n = visto["zt"], visto["delzt"], visto["n"]
        soma, coluna = sum(delzt[1:n + 1]), zt[n] - zt[1]
        ok = ok and abs(soma - coluna) <= 1e-6
        partes.append(f"caso {caso}: volumes {soma:.4f} m, coluna {coluna:.4f} m")
    return ok, "; ".join(partes)


def teste_agua_nas_fronteiras():
    """B8: com a coluna toda a mesma temperatura, a água que entra num nó de fronteira do solo (fundo e topo, com
    e sem rasteira) não pode mudar a temperatura dele: o fluxo e o armazenamento de calor têm de usar o mesmo volume."""
    resultados = [_agua_nas_fronteiras(caso) for caso in "AB"]
    return all(ok for ok, _ in resultados), (
        "água entrando (+0,0005 m3/m3) em coluna isotérmica muda o nó em " + "; ".join(txt for _, txt in resultados)
        + " (limite 0,003 K; acima de 0,0005 m3/m3 o limitador de 0,25 K esconde o erro)")


def _agua_nas_fronteiras(caso):
    guardado = []
    original = fm.soil_tmp

    def sonda(st, *a):
        if not guardado:
            guardado.append(copy.deepcopy((st, a)))
        return original(st, *a)

    with trocar(soil_tmp=sonda):
        FasstStep(parametros(caso), registro(ler_met(MET)[0])).step(None)

    def rodar(no, dtheta):
        st, a = copy.deepcopy(guardado[0])
        # a[9:] segue a assinatura de soil_tmp depois de airo
        (dmet, grthcondo, grspheato, zt, delzt, told, iceo, wvco, flowuo, flowlo, fv1o, sinko, sourceo,
         ph_old, sm_old) = a[9:24]
        t, n = 293.15, st.nnodes + 1
        st.stt[:] = st.too[:] = t
        told[:] = t
        st.ice[:] = 0.0
        iceo[:] = 0.0
        wvco[1:n] = st.wvc[1:n]
        ph_old[1:n] = st.phead[1:n]
        sm_old[1:n] = st.soil_moist[1:n]
        for v in (st.flowu, st.flowl, st.fv1, st.sink, st.source, flowuo, flowlo, fv1o, sinko, sourceo):
            v[:] = 0.0
        sm_old[no] -= dtheta
        # calor advectado (W/m2/K, positivo para cima) pela água que enche o nó: entra pela face de dentro
        f = 4.19e6 * dtheta * float(st.delzs[no]) / st.deltat_fasst
        if no == 1:
            st.flowu[no] = flowuo[no] = -f
        else:
            st.flowl[no] = flowlo[no] = f
        original(st, *a)
        return float(st.stt[no])

    st = guardado[0][0]
    ok, partes = True, []
    for nome, no in (("fundo", 1), ("topo", st.nnodes)):
        dt = rodar(no, 0.0005) - rodar(no, 0.0)
        ok = ok and abs(dt) <= 0.003
        partes.append(f"{nome}: {dt:+.3f} K")
    return ok, f"caso {caso}, " + ", ".join(partes)


def teste_subpasso_estavel():
    st, n = _rasteira_caso_b(1)
    lim = min(0.45 * float(st.delzs[i]) ** 2 * float(st.grspheat[i]) / float(st.grthcond[i])
              for i in range(1, n + 1) if abs(float(st.grthcond[i])) > 1e-12)
    ok = float(st.deltati) <= lim
    return ok, f"subpasso {float(st.deltati):g} s, critério do próprio initprofile {lim:.1f} s"


def teste_g_esferica():
    import numpy as np
    import fasst.module_canopy as mc
    th, sinr, cosr, thk, fk = mc.kernal(mc.MAX_THETAR, 30, mc.N_THETAR, mc.N_THETAK)
    g = mc.mean_proj(1, 30, mc.MAX_THETAR, mc.N_THETAR, mc.N_THETAK, fk,
                     mc.leaf_slope(1, 30, mc.N_THETAK, np.array([0, 6]), thk))[1, 1:mc.N_THETAR + 2]
    ok = all(abs(x - 0.5) <= 0.01 for x in g)
    return ok, f"folhas esféricas: G(θ) de {min(g):.3f} a {max(g):.3f} (exato: 0,5 em toda direção)"


def teste_conservacao_radiacao_dossel():
    import numpy as np
    import fasst.module_canopy as mc
    nl = 3
    z = lambda v: np.array([0.0] + [v] * nl)  # noqa: E731
    Sij, _ = mc.scalc_2a(nl, mc.MAX_THETAR, mc.N_THETAR, mc.N_THETAK, np.array([0] + [6] * nl),
                         z(2.0), z(0.0), z(1.0))
    psi = np.full(nl + 2, 1e-6)                     # folhas e solo quase negros (com 0 o ludcmp recusa a matriz)
    absorb, aground = mc.radiosity(nl, Sij, psi)
    total = float(sum(absorb[1:nl + 2]))
    ok = abs(total - 1.0) <= 0.01
    return ok, (f"dossel de 3 camadas negras (LAI 2 cada) sobre solo negro: absorvido {total:.3f} do incidente "
                f"(folhas {float(sum(absorb[1:nl + 1])):.3f}, solo {float(absorb[nl + 1]):.3f}); deve ser 1")


def teste_ar_no_dossel():
    """O ar que o dossel entrega ao solo, medido em canopy_met, não pode depender da origem da escala de temperatura."""
    desvio = []
    for ta in (0.0, 20.0):
        f = forcante(0, ta)
        f.update(TSOL=500.0, DIR=400.0, DIF=100.0, ZEN=45.0)
        desvio.append(_dossel_na_hora({}, f, ta)[1][4] - TREF - ta)
    a0, a20 = desvio
    return abs(a20 - a0) <= 0.1, (f"ar na camada de baixo menos o ar acima, de dia: {a0:+.2f} K com o ar a 0 °C e {a20:+.2f} K a "
                                  "20 °C (limite 0,1 K de diferença)")


def teste_beer_lambert_difusa():
    import numpy as np
    import fasst.module_canopy as mc
    nl = 3
    lai, sai, cl = np.array([0, 2.38, 2.98, 0.595]), np.array([0, 0.15, 0.125, 0.225]), np.array([0, 0.5, 0.5, 1.0])
    Sij, _ = mc.scalc_2a(nl, mc.MAX_THETAR, mc.N_THETAR, mc.N_THETAK, np.array([0] + [6] * nl), lai, sai, cl)
    k = 0.5 * float(sum((lai[1:] + sai[1:]) * cl[1:]))              # G = 0,5 (esféricas) × Σ Ω(LAI + SAI)
    n = 4000
    ref = 2.0 * sum(math.exp(-k / mu) * mu for mu in ((i + 0.5) / n for i in range(n))) / n
    tau = float(Sij[nl + 2, 1])
    ok = abs(tau - ref) <= 0.05 * ref
    return ok, f"dossel da alta (LAI 5,95, SAI 0,5): transmissão difusa sem colisão {tau:.4f}, Beer-Lambert {ref:.4f}"


# variantes da tabela de vegetação para os casos-limite (colunas de veg_prp do tipo alto)
_LIMITES = {"lai0": {5: 1e-3, 6: 1e-3}, "f0": {2: 0.0, 3: 0.0}, "f1": {2: 100.0, 3: 100.0}}


def _dossel(cenario, tabela=None, horas=24, umidade=None):
    """Grtemp (°C) do caso B com o dossel da Etapa 1: alta (vegh 3, sem rasteira), mista (vegl 2 +
    vegh 3) ou solonu (sem vegetação); outro nome, só a rasteira. `tabela` altera veg_prp do tipo alto depois
    de veg_proph; `umidade` é a fração de saturação inicial da coluna."""
    import fasst.initsurface as ins
    from fasst.fasst_step import CanopyLayer, HighVegetation
    p = parametros("B")
    if cenario in ("alta", "mista"):
        p.high_veg = HighVegetation(3, canopy_height_m=999.0, density=999.0, layers=[CanopyLayer() for _ in range(3)])
    if cenario in ("alta", "solonu"):
        p.low_veg = LowVegetation(0)
    if umidade is not None:
        p.initial_moistures = [(0.0, umidade), (2.0, umidade)]
    orig = ins.veg_proph

    def vp(state, *a):
        orig(state, *a)
        for col, val in (tabela or {}).items():
            state.veg_prp[state.vegh_type, col] = val

    ins.veg_proph = vp
    try:
        met = ler_met(MET)
        m = FasstStep(p, registro(met[0]))
        return [m.step(None if k == 0 else registro(met[k]))["Grtemp"] - 273.15 for k in range(horas)]
    finally:
        ins.veg_proph = orig


def _compara(a, b, lim=0.5):
    d = max(abs(x - y) for x, y in zip(a, b))
    return d <= lim, d


def teste_limite_lai0():
    ok, d = _compara(_dossel("alta", _LIMITES["lai0"]), _dossel("solonu"))
    return ok, f"alta com LAI 1e-3 contra solo sem vegetação, 24 h: maior diferença no solo {d:.2f} K (limite 0,5)"


def teste_limite_fracao0():
    ok, d = _compara(_dossel("mista", _LIMITES["f0"]), _dossel("rasteira"))
    return ok, f"mista com fração de alta 0 contra a rasteira, 24 h: maior diferença no solo {d:.2f} K (limite 0,5)"


def teste_limite_fracao1():
    ok, d = _compara(_dossel("mista", _LIMITES["f1"]), _dossel("alta", _LIMITES["f1"]))
    return ok, (f"mista com fração de alta 1 contra a alta com fração 1, 24 h: maior diferença no solo {d:.2f} K "
                f"(limite 0,5)")


def _rasteira_sondada(horas, sonda_se=None, sonda_fp=None, sonda_lv=None):
    """Roda o caso B com sondas em surfenergy, flow_param e lowveg_met; restaura no fim."""
    guardado = npm.surfenergy, fm.flow_param, fm.lowveg_met
    se, fp, lv = guardado

    if sonda_se:
        npm.surfenergy = lambda st, ii, *a, **k: sonda_se(st, ii, se(st, ii, *a, **k))
    if sonda_fp:
        fm.flow_param = lambda st, isn, qtop, qtopv, *a, **k: sonda_fp(st, isn, qtopv, fp(st, isn, qtop, qtopv, *a, **k))
    if sonda_lv:
        def _lv(st, *a):
            r = lv(st, *a)
            sonda_lv(st, a[-2])            # a[-2] = dmet (0-based), já com o gotejamento somado
            return r
        fm.lowveg_met = _lv
    try:
        return _rasteira_caso_b(horas)
    finally:
        npm.surfenergy, fm.flow_param, fm.lowveg_met = guardado


def _solo_nu_grayling(ini, fim, sem_evaporar=False):
    """Caso A de 0 a `fim` h. Da hora `ini` em diante soma, em mm: o latente do solo como água (evaporar < 0), a água de
    qtopv e a de qtop. `sem_evaporar` zera qtopv. Devolve (somas, água da coluna no fim, modelo)."""
    met = ler_met(MET)
    m = FasstStep(parametros("A"), registro(met[0]))
    som, sub = {}, [0, 0.0]
    se, fp = npm.surfenergy, fm.flow_param

    def _se(st, ii, *a, **k):
        r = se(st, ii, *a, **k)
        sub[:] = ii, r.lheatg * (r.mixraf - r.rhsurf * r.mixrgrs) / r.lh * st.deltat_fasst          # kg/m² = mm
        return r

    def _fp(st, isn, qtop, qtopv, *a, **k):
        if sem_evaporar:
            qtopv = 0.0
        if isn == 1 and sub[0] >= 1 and k0[0] >= ini:
            som[st.iw, sub[0]] = (sub[1], qtopv * st.deltat_fasst * 1e3, qtop * st.deltat_fasst * 1e3)       # vale a última chamada
        return fp(st, isn, qtop, qtopv, *a, **k)

    k0 = [0]
    npm.surfenergy, fm.flow_param = _se, _fp
    try:
        for k in range(fim):
            k0[0] = k
            m.step(None if k == 0 else registro(met[k]))
    finally:
        npm.surfenergy, fm.flow_param = se, fp
    st = m.state
    agua = sum(float((st.soil_moist[i] + st.ice[i] * 0.917) * st.delzs[i]) for i in range(1, st.nnodes + 1)) * 1e3
    m.pior_subpasso = max(abs(v[1] - v[0]) for v in som.values())                    # |água de qtopv − latente|, mm
    return [sum(v[c] for v in som.values()) for c in range(3)], agua, m


def teste_evaporacao_remove_agua():
    (le, qv, _), com, m = _solo_nu_grayling(0, 24)
    sem = _solo_nu_grayling(0, 24, sem_evaporar=True)[1]
    ok = le < -0.1 and abs(qv - le) <= 0.02 * abs(le) and abs((com - sem) - le) <= 0.1 * abs(le) and m.pior_subpasso <= 1e-5
    return ok, (f"solo nu, 24 h: o latente equivale a {le:+.3f} mm; pelo topo passam {qv:+.3f} mm (qtopv, positivo entra); "
                f"a coluna muda {com - sem:+.3f} mm por causa disso; num subpasso, o topo difere do latente em até "
                f"{m.pior_subpasso:.1e} mm (limite 1e-5)")


def _solo_nu_sintetico(horas, temperaturas, ar, chuva):
    """Solo nu a 40 % da saturação, com ar(k) em °C e chuva(k) em mm/h. Por hora: latente acumulado do solo (mm, evaporar < 0), erro
    do balanço da água (coluna + poça + escoamento − chuva − latente − fundo, mm) e gelo no nó de cima. Conta desde a hora 1."""
    p = parametros("A")
    p.initial_temperatures = temperaturas
    p.initial_moistures = [(0.0, 0.4), (2.0, 0.4)]

    def reg(k):
        r = forcante(k, ar(k))
        if chuva(k) > 0.0:
            r["PREC"], r["PT"] = chuva(k), 2.0
        return r

    m = FasstStep(p, reg(0))
    st, S, sub = m.state, {}, [0]
    se, fp = npm.surfenergy, fm.flow_param

    def _se(state, ii, *a, **k):
        r = se(state, ii, *a, **k)
        sub[0] = ii
        if ii >= 1:
            S["latente", ii] = r.lheatg * (r.mixraf - r.rhsurf * r.mixrgrs) / r.lh * state.deltat_fasst        # kg/m² = mm
        return r

    def _fp(state, isn, *a, **k):
        r = fp(state, isn, *a, **k)
        if isn == 1 and sub[0] >= 1:
            S["fundo", sub[0]] = float(r[0]) * state.deltat_fasst * 1e3
        return r

    def agua():
        return (sum(float((st.soil_moist[i] + st.ice[i] * RHO_GELO / 999.8) * st.delzs[i]) for i in range(1, st.nnodes + 1))
                + float(st.hpond) + getattr(m.fm.profile, "escoamento", 0.0)) * 1e3

    npm.surfenergy, fm.flow_param = _se, _fp
    lat = entra = 0.0
    saida = []
    try:
        for k in range(horas):
            S.clear()
            sub[0] = 0
            m.step(None if k == 0 else reg(k))
            if k == 0:
                antes = agua()
            else:
                lat += sum(v for (c, _), v in S.items() if c == "latente")
                entra += chuva(k) + sum(v for (c, _), v in S.items() if c == "fundo")
            saida.append((lat, agua() - antes - entra - lat, float(st.ice[st.nnodes])))
    finally:
        npm.surfenergy, fm.flow_param = se, fp
    return saida, m


def teste_chuva_com_solo_cheio():
    """Chuva de 11,15 mm na hora 51 do Grayling, com o nó de cima cheio no começo da hora: toda ela tem de entrar no solo, ficar na
    poça ou escorrer. E 3 h de chuva sintética a 30 mm/h, acima da condutividade saturada (11,8 mm/h): tem de escorrer, sem perda.
    Richards numa malha de 1 cm, fora do FASST, dá 23,5 mm de escoamento mais poça; com a média harmônica o modelo dava 58,8."""
    (_, _, entra), _, m = _solo_nu_grayling(48, 56)
    met = ler_met(MET)
    chuva = sum(met[k]["prec"] for k in range(48, 56))
    poca, escorre = m.state.hpond * 1e3, getattr(m.fm.profile, "escoamento", 0.0) * 1e3
    falta = chuva - entra - poca - escorre
    h, forte = _solo_nu_sintetico(6, [(0.0, 15.0), (2.0, 15.0)], lambda k: 15.0, lambda k: 30.0 if 2 <= k < 5 else 0.0)
    erro, corre = h[-1][1], getattr(forte.fm.profile, "escoamento", 0.0) * 1e3
    ok = abs(falta) <= 0.01 * chuva and abs(erro) <= 0.45 and 20.0 <= corre <= 45.0
    return ok, (f"48 a 56 h: chuva {chuva:.2f} = solo {entra:.2f} + poça {poca:.2f} + escoamento {escorre:.2f} mm; falta {falta:+.3f} mm "
                f"(limite 1 %); chuva forte de 90 mm: escorrem {corre:.1f} mm (limite 20 a 45), erro {erro:+.3f} mm (limite 0,5 %)")


def teste_interceptacao():
    obs = {"stll": 0.0, "esperado": 0.0, "chuva": 0.0, "interc": 0.0}

    def lv(st, dmet):
        vt = st.vegl_type
        frac = st.sigfl * (1.0 - math.exp(-min(50.0, 0.5 * (st.lail + st.veg_prp[vt, 8]))))   # TR-04-25, eq. 26
        cap = float(st.veg_prp[vt, 7] * (st.lail + st.veg_prp[vt, 8])) * 1e-3          # max_wetl, m
        p = float(st.met[st.iw, MetCol.PREC]) * 1e-3 / (st.timstep * 3600.0) * st.deltat_fasst   # chuva bruta, m
        obs["stll"] = max(obs["stll"], float(st.stll))
        obs["esperado"] = max(obs["esperado"], min(cap, frac * p))
        obs["chuva"] = max(obs["chuva"], p)
        obs["interc"] = max(obs["interc"], float(getattr(st, "interc", 0.0)) * st.deltat_fasst)

    _rasteira_sondada(48, sonda_lv=lv)
    ok = obs["stll"] >= 10.0 * obs["esperado"] and abs(obs["interc"] - obs["esperado"]) <= 0.01 * obs["esperado"]   # acumula
    return ok, (f"0 h a 48 h: maior lâmina interceptada {obs['stll'] * 1e3:.4f} mm; com a chuva do subpasso "
                f"(até {obs['chuva'] * 1e3:.3f} mm) a eq. 26 dá {obs['esperado'] * 1e3:.4f} mm por subpasso "
                f"e a folha retém {obs['interc'] * 1e3:.4f} mm (limite 1 %)")


def _lamina_na_folha(lamina, horas):
    """Caso B com `lamina` (m) posta na folha antes da hora 1. Devolve, da hora 1 em diante e em mm: chuva bruta,
    água que entra no solo pela infiltração (qtop), água que a lâmina evapora, e as lâminas inicial e final."""
    met = ler_met(MET)
    m = FasstStep(parametros("B"), registro(met[0]))
    m.step(None)
    st = m.state
    st.storll = lamina
    q, ev, sub = {}, {}, [0]
    se, fp = npm.surfenergy, fm.flow_param

    def _se(s, ii, *a, **k):
        r = se(s, ii, *a, **k)
        sub[0] = ii
        ev[(s.iw, ii)] = getattr(s, "evap_lamina", 0.0) * s.deltat_fasst
        return r

    def _fp(s, isn, qtop, *a, **k):
        if isn == 1 and sub[0] >= 1:
            q.setdefault((s.iw, sub[0]), qtop * s.deltat_fasst)   # a 1ª depois do surfenergy do subpasso
        return fp(s, isn, qtop, *a, **k)

    npm.surfenergy, fm.flow_param = _se, _fp
    try:
        for k in range(1, horas + 1):
            m.step(registro(met[k]))
    finally:
        npm.surfenergy, fm.flow_param = se, fp
    chuva = sum(met[k]["prec"] for k in range(1, horas + 1))
    return chuva, sum(q.values()) * 1e3, sum(v for (_, ii), v in ev.items() if ii >= 1) * 1e3, lamina * 1e3, st.storll * 1e3


def teste_balanco_da_lamina():
    """TR-04-25, eqs. 25 e 38: chuva + lâmina inicial = água no solo + evaporação da lâmina + lâmina final. A lâmina
    começa em 5 mm, acima da capacidade: o excesso goteja e tem de chegar inteiro ao solo."""
    chuva, solo, evap, ini, fim = _lamina_na_folha(5e-3, 48)
    erro = chuva + ini - solo - evap - fim
    return abs(erro) <= 0.02 * (chuva + ini), (f"chuva {chuva:.2f} + lâmina inicial {ini:.2f} = solo {solo:.2f} + evaporação "
                                               f"{evap:.2f} + lâmina final {fim:.2f} mm; sobra {erro:+.3f} mm (limite 2 %)")


def teste_lamina_seca():
    """TR-04-25, eq. 26: a parte molhada da folha evapora sem estômato, e com a energia da água que sai. Meia
    capacidade de lâmina, numa hora com sol: o latente da folha é o que a lâmina perde mais o que vem das raízes."""
    met = ler_met(MET)
    ks = max(range(8, 100), key=lambda k: met[k]["tsol"] if met[k]["prec"] == 0 else -1)   # hora de mais sol, sem chuva
    m = FasstStep(parametros("B"), registro(met[0]))
    for k in range(ks):
        m.step(None if k == 0 else registro(met[k]))
    st = m.state
    vt = st.vegl_type
    s0 = 0.5e-3 * float(st.veg_prp[vt, 7] * (st.lail + st.veg_prp[vt, 8]))
    st.storll = s0
    le = {}
    se = npm.surfenergy

    def _se(s, ii, *a, **k):
        r = se(s, ii, *a, **k)
        # kg/m² = mm que a folha evapora, e a parte que vem das raízes
        le[ii] = -r.lhtf * r.rpp * (r.mixraf - r.mixrf) / r.lh * s.deltat_fasst, getattr(s, "etrl", 0.0) * s.deltat_fasst * 1e3
        return r

    npm.surfenergy = _se
    try:
        m.step(registro(met[ks]))
    finally:
        npm.surfenergy = se
    perda = (s0 - st.storll) * 1e3
    energia, raizes = (sum(v[c] for ii, v in le.items() if ii >= 1) for c in (0, 1))
    ok = perda >= 0.1 * s0 * 1e3 and abs(energia - perda - raizes) <= 0.01 * energia
    return ok, (f"hora {ks} (sol {met[ks]['tsol']:.0f} W/m²): lâmina de {s0 * 1e3:.3f} mm perde {perda:.3f} mm; o latente da folha "
                f"equivale a {energia:.3f} mm, com {raizes:.3f} mm das raízes (limite 1 %)")


def _alta_sondada(horas):
    """Roda a alta (dossel da Etapa 1) guardando entradas e saídas de cada chamada de canopy_moist."""
    import fasst.module_canopy as mc
    orig, chamadas = mc.canopy_moist, []

    def cm(state, ncsnow, lai, x, ful, rh_prof, tai):
        r = orig(state, ncsnow, lai, x, ful, rh_prof, tai)
        chamadas.append((x.copy(), tai.copy(), r))
        return r
    mc.canopy_moist = cm
    try:
        _dossel("alta", horas=horas)
    finally:
        mc.canopy_moist = orig
    return chamadas


def teste_camada_limite_folha():
    ra = [float(r[4][i]) for _, _, r in _alta_sondada(24) for i in (1, 2, 3) if r[4][i] > 0]
    ok = min(ra) >= 5.0
    return ok, (f"alta, 24 h: resistência da camada-limite das folhas de {min(ra):.2f} a {max(ra):.2f} s/m "
                f"(Deardorff: 1/(0,01·(U + 0,3)), dezenas de s/m; limite 5)")


def teste_estomatos_rasteira():
    razao = []

    def lv(st, dmet):
        if st.lail > 1e-6 and st.ftemp > TREF:
            razao.append(float(st.rsl) * st.lail / float(st.veg_prp[st.vegl_type, 1]))
    _rasteira_sondada(24, sonda_lv=lv)
    ok = min(razao) >= 0.5
    return ok, (f"rasteira (caso B), 24 h: resistência estomática / (rsmin/LAI) de {min(razao):.3g} a "
                f"{max(razao):.3g} (não pode ficar abaixo de ~1; limite 0,5); {sum(r == 0 for r in razao)} de "
                f"{len(razao)} chamadas com resistência 0")


def teste_estomatos_dossel():
    """TR-04-25, eqs. 19 e 20: rs = (rsmin/LAI)·f1·f2·f3, com fatores >= 1; f2 é 1 com o solo saturado, infinito no ponto de
    murcha e, entre os dois, (capacidade − murcha)/(θ − murcha)."""
    import fasst.module_canopy as mc
    orig, razao, f2 = mc.canopy_moist, {}, {}

    def cm(state, ncsnow, lai, *a):
        r = orig(state, ncsnow, lai, *a)
        razao.setdefault(sat, []).extend(float(r[3][i] * lai[i] / state.veg_prp[state.vegh_type, 1]) for i in (1, 2, 3))
        murcha, cap, umid = float(state.nsoilp[3, 16]), float(state.nsoilp[3, 17]), float(state.soil_moist[3])
        f2.setdefault(sat, (cap - murcha) / max(umid - murcha, 1e-9))
        return r

    mc.canopy_moist = cm
    try:
        for sat in (0.98, 0.4, 0.0272):                               # 0,0272 da porosidade: o ponto de murcha do SP
            _dossel("alta", horas=1, umidade=sat)
    finally:
        mc.canopy_moist = orig
    umido, seco = min(razao[0.98]), min(razao[0.0272])
    meio, certo = min(razao[0.4]) / umido, f2[0.4]
    return umido >= 0.99 and seco >= 100.0 * umido and certo > 1.5 and abs(meio / certo - 1.0) <= 0.02, (
        f"alta: resistência estomática / (rsmin/LAI) de no mínimo {umido:.3g} com o solo saturado (limite 1) e {seco:.3g} no ponto de "
        f"murcha (limite 100 vezes a do saturado); a 40 % da saturação, {meio:.2f} vezes a do saturado (esperado {certo:.2f}, 2 %)")


def _dossel_na_hora(tabela, registro_met, t_solo, camadas=None, altura=999.0, densidade=999.0):
    """Uma chamada de canopy_met na alta: temperatura das camadas (°C), dmet1 do registro (o que chega ao solo) e o estado."""
    import fasst.initsurface as ins
    from fasst.fasst_step import CanopyLayer, HighVegetation
    p = parametros("B")
    p.low_veg = LowVegetation(0)
    p.high_veg = HighVegetation(3, canopy_height_m=altura, density=densidade, layers=camadas or [CanopyLayer() for _ in range(3)])
    p.initial_temperatures = [(0.0, t_solo), (2.0, t_solo)]
    vp0, cm0, saida = ins.veg_proph, fm.canopy_met, []

    def vp(state, *a):
        vp0(state, *a)
        for col, val in tabela.items():
            state.veg_prp[state.vegh_type, col] = val

    def cm(state, *a):
        cm0(state, *a)
        saida.append(([float(state.canopy_temp[i, state.iw]) - TREF for i in (1, 2, 3)],
                      [float(v) for v in state.dmet1[state.iw]], state))

    ins.veg_proph, fm.canopy_met = vp, cm
    try:
        FasstStep(p, registro_met).step(None)
    finally:
        ins.veg_proph, fm.canopy_met = vp0, cm0
    return saida[0]


def teste_onda_longa_dossel():
    """Lei de Kirchhoff e conservação. Céu, ar saturado e solo a 0 °C: as folhas ficam a 0 °C e o solo recebe σT⁴, com qualquer
    LAI. A camada quase sem folha (LAI 0,06) quase não emite: o solo recebe a onda longa do céu frio. E a folha absorve com a
    emissividade dela: uma camada com ε = 0,8 entre corpos negros absorve 0,8 do que absorve a folha negra."""
    import numpy as np
    import fasst.module_canopy as mc
    from fasst.constants import SIGMA as SB
    from fasst.fasst_step import CanopyLayer
    corpo_negro = SB * TREF ** 4
    piores = []
    for lai in (0.06, 1.0, 6.0):
        x, d, _ = _dossel_na_hora({5: lai, 6: lai}, forcante(0, 0.0, rh=100.0, eps_ceu=SB / SIGMA), 0.0)
        piores.append((lai, max(map(abs, x)), d[2] - corpo_negro))
    ralo = {5: 0.06, 6: 0.06, 7: 0.0, 8: 0.0}
    _, d, _ = _dossel_na_hora(ralo, forcante(0, 0.0, rh=100.0, eps_ceu=0.7), 0.0)
    sobra = d[2] - 0.7 * SIGMA * TREF ** 4
    contraste = 0.3 * corpo_negro                             # se a camada fosse opaca, o solo receberia isto a mais
    lai1 = np.array([0.0, 2.0])
    _, L = mc.scalc_2a(1, mc.MAX_THETAR, mc.N_THETAR, mc.N_THETAK, np.array([0, 6]), lai1, np.zeros(2), np.ones(2))
    absorve = [float(mc.onda_longa(L[:4, :4], np.array([0.0, e]))[2, 1]) for e in (0.8, 1.0)]
    razao = absorve[0] / absorve[1]
    ol0, usada = mc.onda_longa, []                            # e é a emissividade informada que o modelo usa
    mc.onda_longa = lambda L, e: (usada.extend(float(v) for v in e[1:4]), ol0(L, e))[1]
    try:
        _dossel_na_hora({}, forcante(0, 0.0), 0.0, camadas=[CanopyLayer(emissivity=0.8) for _ in range(3)])
    finally:
        mc.onda_longa = ol0
    ok = (all(dt <= 0.05 and abs(q) <= 1.0 for _, dt, q in piores) and 0.0 <= sobra <= 0.1 * contraste and abs(razao - 0.8) <= 1e-6
          and all(abs(e - 0.8) <= 1e-9 for e in usada[:3]) and len(usada) >= 3)
    return ok, ("tudo a 0 °C: " + "; ".join(f"LAI {lai:g}: folha a até {dt:.2f} K e solo com {q:+.1f} W/m²" for lai, dt, q in piores)
                + f" (limites 0,05 K e 1 W/m²); LAI 0,06 sob céu frio: o solo recebe {sobra:+.1f} W/m² além do céu "
                f"(limite {0.1 * contraste:.0f}, 10 % do que daria um dossel opaco); absorção com ε = 0,8 / folha negra {razao:.6f} (exato: 0,8); emissividade usada pelo modelo {usada[0]:g} (informada: 0,8)")


def teste_fracao_do_dossel():
    """TR-04-25, eq. 2: sigma_c = max − (1 − F)·(max − min), F = 1 − 0,0016·(298 − Tg)², e o máximo acima de 298 K. Tipo 3: 80 e 70 %."""
    erros = []
    for tg in (2.0, 15.0, 24.85, 45.0):
        _, _, st = _dossel_na_hora({}, forcante(0, tg), tg)
        F = 1.0 if tg + TREF > 298.0 else 1.0 - 1.6e-3 * (298.0 - TREF - tg) ** 2
        erros.append((tg, float(st.sigfh), 0.80 - (1.0 - F) * 0.10))
    return all(abs(a - b) <= 0.002 for _, a, b in erros), "fração do dossel (eq. 2 do TR-04-25): " + "; ".join(
        f"solo a {tg:g} °C {a:.3f}, esperado {b:.3f}" for tg, a, b in erros) + " (limite 0,002)"


def teste_densidade_do_dossel():
    """HighVegetation sem `density`: a fração ficava 0 e o dossel era desligado sem aviso."""
    from fasst.fasst_step import HighVegetation
    p = parametros("B")
    p.high_veg = HighVegetation(3)
    try:
        FasstStep(p, forcante(0, 10.0))
    except ValueError as e:
        return "density" in str(e), f"HighVegetation(3) sem density: ValueError ({e})"
    return False, "HighVegetation(3) sem density: aceito em silêncio, com o dossel desligado"


def teste_camada_sem_espessura():
    """Camada do dossel com espessura 0: fica na temperatura do ar (o Fortran subtraía 273,15 de um valor já em °C)."""
    from fasst.fasst_step import CanopyLayer
    camadas = [CanopyLayer(thickness=6.0), CanopyLayer(thickness=0.0), CanopyLayer(thickness=6.0)]
    x, _, _ = _dossel_na_hora({}, forcante(0, 10.0), 10.0, camadas, altura=12.0)
    return abs(x[1] - 10.0) <= 0.1, f"camada do meio sem espessura, ar a 10 °C: {x[1]:.1f} °C (limite 0,1 K)"


def teste_dossel_sem_media():
    """A temperatura do dossel que sai (e volta como estado) é a que fecha o balanço das camadas, e não a média móvel dos últimos
    registros. Ar alternando entre 5 e 15 °C de hora em hora."""
    import fasst.module_canopy as mc
    from fasst.fasst_step import HighVegetation
    p = parametros("B")
    p.low_veg = LowVegetation(0)
    p.high_veg = HighVegetation(3, canopy_height_m=999.0, density=999.0)
    p.initial_temperatures = [(0.0, 10.0), (2.0, 10.0)]
    f0, x0 = mc.feval, {}

    def feval(n, Eij, x, *a):
        x0["x"] = [float(v) for v in x[1:4]]
        return f0(n, Eij, x, *a)

    mc.feval, pior = feval, 0.0
    try:
        m = FasstStep(p, forcante(0, 5.0))
        for k in range(5):
            m.step(None if k == 0 else forcante(k, 15.0 if k % 2 else 5.0))
            pior = max([pior] + [abs(float(m.state.canopy_temp[i, m.state.iw]) - TREF - x0["x"][i - 1]) for i in (1, 2, 3)])
    finally:
        mc.feval = f0
    return pior <= 0.05, f"ar entre 5 e 15 °C, 5 h: dossel que sai a até {pior:.2f} K da solução do balanço (limite 0,05)"


def teste_feixe_direto_dossel():
    """Beer-Lambert do feixe direto (CLM 4.0, NCAR/TN-478, eq. 3.1 e seção 4.1): exp(−K·LAI), K = G/cos(zênite), G = 0,5 nas folhas
    esféricas. Folhas quase negras, LAI 2, céu sem difusa; e direta + difusa sob o dossel = total."""
    from fasst.fasst_step import CanopyLayer
    lai, saida = 2.0, []
    for zen in (0.0, 45.0, 75.0):
        f = forcante(0, 15.0)
        f.update(TSOL=500.0, DIR=500.0, DIF=0.0, ZEN=zen)
        negras = [CanopyLayer(clump=1.0, reflectance=1e-6, transmittance=1e-6) for _ in range(3)]
        _, d, st = _dossel_na_hora({5: lai, 6: lai}, f, 15.0, negras)
        sig = float(st.sigfh)
        saida.append((zen, (d[1] / 500.0 - (1.0 - sig)) / sig, math.exp(-0.5 * lai / math.cos(math.radians(zen))), d[9] + d[10] - d[1]))
    return all(abs(t - r) <= 0.02 * r + 1e-3 and abs(s) <= 0.01 for _, t, r, s in saida), (
        "transmissão do feixe direto: " + "; ".join(f"zênite {z:g}°: {t:.3f}, Beer-Lambert {r:.3f}" for z, t, r, _ in saida)
        + " (limite 2 %)")


def teste_inclinacao_das_folhas():
    """TR-04-25, eqs. 53 a 55: com o sol a pino, G = ∫ f(θ)·cosθ dθ, que é (2/π)·(4/3, 2/3, 16/15, 14/15, 1) nas distribuições 1 a 5 e
    1/2 na esférica."""
    import numpy as np
    import fasst.module_canopy as mc
    _, _, _, thk, fk = mc.kernal(mc.MAX_THETAR, 30, mc.N_THETAR, mc.N_THETAK)
    exato = [2.0 / math.pi * v for v in (4 / 3, 2 / 3, 16 / 15, 14 / 15, 1.0)] + [0.5]
    g = [float(mc.mean_proj(1, 30, mc.MAX_THETAR, mc.N_THETAR, mc.N_THETAK, fk,
                            mc.leaf_slope(1, 30, mc.N_THETAK, np.array([0, t]), thk))[1, 1]) for t in range(1, 7)]
    return all(abs(a - b) <= 0.02 for a, b in zip(g, exato)), "G a pino, distribuições 1 a 6: " + ", ".join(
        f"{a:.3f} ({b:.3f})" for a, b in zip(g, exato)) + " (exato entre parênteses; limite 0,02)"


def teste_emissao_do_mesmo_registro():
    """A onda longa que o dossel recebe de baixo é a do solo no mesmo registro: a do passo anterior errava pela variação do solo em 1 h.
    Sol e ar que mudam de hora em hora."""
    import fasst.module_canopy as mc
    from fasst.fasst_step import HighVegetation
    p = parametros("B")
    p.low_veg = LowVegetation(0)
    p.high_veg = HighVegetation(3, canopy_height_m=999.0, density=999.0)
    p.initial_temperatures = [(0.0, 10.0), (2.0, 10.0)]
    f0, visto = mc.feval, {}

    def feval(n, Eij, x, bta, btg, *a):
        visto["btg"] = btg * mc.SIGMA
        return f0(n, Eij, x, bta, btg, *a)

    mc.feval, pior = feval, 0.0
    try:
        m = FasstStep(p, forcante(0, 5.0))
        for k in range(5):
            f = forcante(k, 15.0 if k % 2 else 5.0)
            if k % 2:
                f.update(TSOL=700.0, DIR=500.0, DIF=200.0, ZEN=40.0)
            m.step(None if k == 0 else f)
            st = m.state
            certo = (1.0 - st.emis) * f["IR"] + st.emis * mc.SIGMA * float(st.toptemp) ** 4
            pior = max(pior, abs(visto["btg"] - certo))
    finally:
        mc.feval = f0
    return pior <= 1.5, f"emissão do solo vista pelo dossel contra a do solo no fim do registro: até {pior:.1f} W/m² (limite 1,5)"


def teste_dossel_sem_folhas():
    """Com LAI abaixo de 0,05 o dossel some, também com a fração informada (CLM 4.0, seção 2.3); acima, a fração é a da
    tabela (eq. 2 do TR-04-25), sem outro teto."""
    fr = [float(_dossel_na_hora({5: lai, 6: lai}, forcante(0, 24.85), 24.85, densidade=d)[2].sigfh)
          for lai, d in ((1e-3, 999.0), (1e-3, 0.7), (0.5, 999.0), (0.5, 0.7))]
    return max(abs(a - b) for a, b in zip(fr, (0.0, 0.0, 0.8, 0.7))) <= 0.002, (
        "fração do dossel, da tabela e informada (0,7): LAI 0,001: %.3f e %.3f (esperado 0 e 0); LAI 0,5: %.3f e %.3f (esperado 0,8 e 0,7)" % tuple(fr))


def teste_troca_do_dossel_na_calmaria():
    """TR-04-25, eqs. 60 e 61: aos 1,1·LAI·ρ·cp·Cf·W somam-se 2 W/m²K sem vento, e o vento acima do dossel é de no mínimo 2 m/s (W', seção
    1.2.2). Coeficiente que feval recebe: com LAI 0,06, a 2 m/s, e com o LAI da tabela, a 0,2 e a 2 m/s."""
    import fasst.module_canopy as mc
    f0, visto = mc.feval, []

    def feval(*a):
        visto.append([float(v) for v in a[8][1:4]])
        return f0(*a)

    mc.feval, h = feval, []
    try:
        for tab, ws in (({5: 0.06, 6: 0.06}, 2.0), ({}, 0.2), ({}, 2.0)):
            visto.clear()
            _dossel_na_hora(tab, forcante(0, 15.0, ws=ws), 15.0)
            h.append(visto[0])
    finally:
        mc.feval = f0
    ralo, calmo, vento = h
    dif = max(abs(a - b) / b for a, b in zip(calmo, vento))
    return all(2.0 <= v <= 3.0 for v in ralo) and dif <= 0.01, (
        "troca da folha do dossel: LAI 0,06 " + ", ".join(f"{v:.2f}" for v in ralo) + " W/m²K (esperado 2 a 3); a 0,2 m/s contra 2 m/s, "
        f"{100 * dif:.0f} % de diferença (limite 1 %)")


def _agua_do_dossel(densidade, dt, horas, ta, tipo, altura=999.0, neve_m=0.0, mm_h=2.0, junto=0.0, some=False, depois=None):
    """Precipitação de `mm_h` (mais `junto` de neve) sobre a alta: (precipitação, o que chega ao solo, variação da lâmina, evaporação da lâmina), em mm.
    tipo: 2 chuva, 3 neve; na segunda metade, sem precipitação e a +2 °C (ou como em `depois`), e sem folhas se `some`."""
    from fasst.fasst_step import HighVegetation
    p = parametros("B")
    p.low_veg = LowVegetation(0)
    p.high_veg = HighVegetation(3, canopy_height_m=altura, density=densidade)
    p.timstep, p.snow_m = dt, neve_m
    p.initial_temperatures = [(0.0, ta), (2.0, ta)]
    cm0, reg = fm.canopy_met, {}

    def cm(state, *a):
        d, antes = state.dmet1[state.iw], sum(float(v) for v in state.storcl[1:4]) + sum(float(v) for v in state.storcs[1:4])
        entra = float(d[6]) + float(d[7])
        if some and state.iw - state.istart >= n // 2:
            state.veg_prp[state.vegh_type, 5:7] = 1e-3
        cm0(state, *a)
        depois = sum(float(v) for v in state.storcl[1:4]) + sum(float(v) for v in state.storcs[1:4])
        evapora = (-float(state.cevap[state.iw]) / 1000.0 - float(state.etrh)) * dt * 3600.0
        reg[state.iw] = [1e3 * v for v in (entra, float(d[6]) + float(d[7]), depois - antes, evapora)]

    n = round(horas / dt)

    def tempo(k):
        chove = k < n // 2
        f = forcante(0, ta, rh=95.0) if chove else forcante(0, **{"ta": 2.0, "rh": 95.0, **(depois or {})})
        f.update({"PREC": mm_h * dt, "PT": float(tipo)} if chove else {})
        f.update({"PREC2": junto * dt, "PT2": 3.0} if chove and junto else {})
        return f

    fm.canopy_met = cm
    try:
        m = FasstStep(p, tempo(0))
        for k in range(n):
            m.step(None if k == 0 else tempo(k))
    finally:
        fm.canopy_met = cm0
    return [sum(v) for v in zip(*reg.values())]


def teste_ponderacao_do_dossel():
    """O solo recebe (1 − σ)·livre + σ·sob o dossel (TR-04-25, eqs. 1 e 11): com o dobro da fração, 0,8 contra 0,4, o que o dossel muda
    em cada forçante dobra. O vento sob o dossel e a temperatura das folhas dependem um pouco da fração, daí os 5 %."""
    f = forcante(0, 10.0, ws=3.0, rh=50.0, eps_ceu=0.7)
    f.update(TSOL=800.0, DIR=600.0, DIF=200.0, ZEN=30.0)
    livre = {1: 800.0, 9: 600.0, 2: 0.7 * SIGMA * (10.0 + TREF) ** 4, 3: 3.0, 5: 50.0}                 # a própria forçante
    meio, dobro = (_dossel_na_hora({5: 6.0, 6: 6.0}, f, 10.0, densidade=s)[1] for s in (0.4, 0.8))
    nomes = {1: "sol", 9: "sol direto", 2: "onda longa", 3: "vento", 5: "umidade do ar"}
    razao = {n: (dobro[c] - livre[c]) / (meio[c] - livre[c]) if meio[c] != livre[c] else 0.0 for c, n in nomes.items()}
    return all(abs(r - 2.0) <= 0.1 for r in razao.values()), (
        "efeito do dossel no solo, fração 0,8 / fração 0,4: " + ", ".join(f"{n} {r:.2f}" for n, r in razao.items()) + " (esperado 2, 5 %)")


def teste_agua_do_dossel():
    """TR-04-25, p. 29: a chuva da camada de baixo é a de cima menos a interceptada mais a que goteja. O que cai no dossel chega ao
    solo, fica na folha ou evapora dela; e com fração 0,1 pelo menos 90 % passa por fora. A folha não guarda mais que a capacidade (eq. 27), o
    orvalho na folha cheia goteja, e a água das folhas que caem vai ao solo."""
    casos = (("chuva", (999.0, 1.0, 8, 15.0, 2)), ("fração 0,1", (0.1, 1.0, 8, 15.0, 2)), ("registro de 15 min", (0.1, 0.25, 2, 15.0, 2)),
             ("neve e degelo", (999.0, 1.0, 6, -3.0, 3)), ("dossel enterrado", (999.0, 1.0, 2, -3.0, 3, 0.5, 0.6)),
             ("chuva forte e orvalho", (999.0, 1.0, 6, 15.0, 2, 999.0, 0.0, 30.0, 0.0, False, dict(ta=15.0, rh=100.0, eps_ceu=0.6))),
             ("chuva com neve", (999.0, 1.0, 4, 1.0, 2, 999.0, 0.0, 2.0, 2.0)),
             ("folhas que caem molhadas", (999.0, 1.0, 4, 15.0, 2, 999.0, 0.0, 2.0, 0.0, True)))
    saida = [(nome, *_agua_do_dossel(*c)) for nome, c in casos]
    cheia = 0.25 * (6.0 + 3 * 2.0)                         # mm: dmax·(LAI + SAI) das três camadas (eq. 27, tipo 3), a folha cheia
    ok = (all(abs(p - s - g - e) <= 0.02 for _, p, s, g, e in saida) and all(saida[i][2] >= 0.9 * saida[i][1] for i in (1, 2))
          and 0.9 * cheia <= saida[5][3] <= cheia and saida[7][3] == 0.0 and saida[5][4] < -0.1)
    return ok, "; ".join(f"{nome}: {p:.2f} mm = solo {s:.2f} + folha {g:.2f} + evaporação {e:.2f}, falta {p - s - g - e:+.2f}"
                         for nome, p, s, g, e in saida) + f" (limite 0,02 mm; folha cheia {cheia:.1f} mm)"


def teste_newton_do_dossel():
    """Dia quente, calmo e úmido (35 °C, 900 W/m²), com as folhas partindo de 40 K abaixo do ar: o Newton anda devagar no fim, e a
    solução não pode ser trocada pela temperatura do ar por falta de iterações."""
    import fasst.module_canopy as mc
    f = forcante(0, 35.0, ws=0.1, rh=100.0, eps_ceu=0.7)
    f.update(TSOL=900.0, DIR=720.0, DIF=180.0, ZEN=30.0)
    saida, cm0, moist0, longe = [], fm.canopy_met, mc.canopy_moist, []

    def cm(state, canopy, *a):
        longe.append(True)
        cm0(state, canopy, *a)
        saida.append(len(canopy.nao_convergidos))

    def moist(state, n, lai, x, ful, rh, tai):
        if longe:
            x[1:4] = tai[1:4] - 40.0
            longe.clear()
        return moist0(state, n, lai, x, ful, rh, tai)

    fm.canopy_met, mc.canopy_moist = cm, moist
    try:
        x, _, _ = _dossel_na_hora({5: 6.0, 6: 6.0}, f, 35.0)
    finally:
        fm.canopy_met, mc.canopy_moist = cm0, moist0
    return bool(saida) and not any(saida), (f"alta a 35 °C, 900 W/m² e 0,1 m/s: {max(saida)} passo sem convergir (esperado 0), camadas a "
                          + ", ".join(f"{v:.1f}" for v in x) + " °C")


def teste_folha_fechada_dossel():
    # Folha mais quente que o ar (que não passa da saturação) não recebe orvalho, com os estômatos abertos ou fechados.
    le = [float(r[5][i]) * 2.45e6 for x, tai, r in _alta_sondada(56) for i in (1, 2, 3)
          if r[4][i] > 0 and r[11][i] <= 0.0 and x[i] > tai[i]]
    ok = len(le) >= 20 and max(le) <= 5.0
    return ok, (f"alta, 56 h: folha seca e mais quente que o ar ({len(le)} casos, mínimo 20): "
                f"latente recebido até {max(le, default=0.0):.3g} W/m² (sem orvalho possível; limite 5)")


def teste_folha_fechada_rasteira():
    import fasst.surfenergy as sfe
    orig, orig_lv, excesso = sfe.sflux, fm.lowveg_met, []

    def lv(st, *a):
        st.veg_prp[st.vegl_type, 1] = 1e9             # rsmin enorme: estômatos fechados (rpp ~ 0)
        return orig_lv(st, *a)

    def sf(state, vflag, *a):
        r = orig(state, vflag, *a)
        if vflag == 1 and a[18] < 1e-3:                  # folha da rasteira com rpp ~ 0
            orvalho = max(0.0, a[12] * (a[13] - a[14]))  # lh·(q_af − q_sat): o que o orvalho permite
            excesso.append(r.lhw - orvalho)
        return r
    sfe.sflux = npm.sflux = sf
    fm.lowveg_met = lv
    try:
        _rasteira_caso_b(36)
    finally:
        sfe.sflux = npm.sflux = orig
        fm.lowveg_met = orig_lv
    ok = bool(excesso) and max(excesso) <= 5.0       # sem amostra o teste não provou nada
    return ok, (f"rasteira (caso B), 36 h: folha com estômatos fechados ({len(excesso)} chamadas): latente "
                f"recebido acima do orvalho até {max(excesso, default=0.0):.3g} W/m² (limite 5)")


def teste_convergencia_rasteira():
    """A5 (parcial, SEM GELO): 48 h do caso B nao congelam. Criterio proposto: no maximo 1 % dos subpassos sem
    convergir. Com gelo sao 2 a 53 % (B2/B4), o que este teste nao cobre."""
    met = ler_met(MET)
    m = FasstStep(parametros("B"), registro(met[0]))
    horas = 48
    for k in range(horas):
        m.step(None if k == 0 else registro(met[k]))
    nc, tot = len(m.fm.profile.nao_convergidos), horas * int(m.state.stepi)
    return nc <= 0.01 * tot, f"rasteira (caso B), {horas} h: {nc} de {tot} subpassos sem convergir (limite 1 %)"


def teste_entalpia_congelamento():
    """B2/B4: coluna fechada que perde 50 W/m2 pelo topo e congela; a entalpia (sensivel + gelo) tem de cair
    exatamente o que saiu."""
    K, C, Q = 1.0, 2.0e6, -50.0
    with trocar(**nucleo_conducao(K, C, Q, 0.0)):
        m = modelo([(0.0, 1.0), (2.0, 1.0)], 0.3, 1.0)
        for k in range(48):
            m.step(None if k == 0 else forcante(k, 1.0))
            if k == 0:
                H0 = entalpia(m.state)
        st = m.state
        razao = (entalpia(st) - H0) / (Q * 3600.0 * 47)
        gelo = sum(1 for i in range(1, st.nnodes + 1) if st.ice[i] > 1e-6)
    ok = abs(razao - 1.0) <= 0.002 and gelo > 0      # era 3,78, depois 1,026 (heave esticava as camadas)
    return ok, f"47 h: ΔH/∫q = {razao:.3f} (limite 1 ± 0,002); {gelo} nós com gelo"


def teste_agua_no_congelamento():
    """B2/B4: coluna de solo congelando 48 h sem chuva, com o subpasso forçado em 300 s: não pode ganhar água,
    água + gelo não passa da porosidade e o solver de água converge."""
    m = modelo([(0.0, 2.0), (2.0, 2.0)], 0.3, -10.0)

    def massa(st):
        n = st.nnodes
        dz = [float(st.delzs[i]) for i in range(1, n)] + [float(st.nz[n] - st.nz[n - 1])]
        return sum(dz[j] * (1000.0 * float(st.soil_moist[j + 1]) + RHO_GELO * float(st.ice[j + 1])) for j in range(n))

    for k in range(48):
        m.state.deltati, m.state.stepi = 300.0, 12
        m.step(None if k == 0 else forcante(k, -10.0))
        if k == 0:
            m0 = massa(m.state)
    st = m.state
    dm = massa(st) - m0
    cheio = max(float(st.soil_moist[i] + st.ice[i] - st.nsoilp[i, 24]) for i in range(1, st.nnodes + 1))
    nc = len(m.fm.profile.nao_convergidos)
    ok = -5.0 <= dm <= 0.5 and cheio <= 1e-3 and nc <= 0.01 * 48 * 12
    return ok, f"Δágua = {dm:+.1f} kg/m² (limite −5 a +0,5); água+gelo − porosidade = {cheio:+.3f}; não convergidos {nc}/576"


def teste_umidade_do_ar_rasteira():
    """A1: a umidade do ar que o lowveg_met devolve (e usa no ar da folhagem) é a do ar do registro."""
    from fasst.sp_humid import sp_humid
    erro, guardado = [], fm.lowveg_met

    def lv(st, *a):
        r = guardado(st, *a)
        d = a[-2]                                  # dmet 0-based: [3] T do ar, [4] UR %, [10] pressão
        ar = sp_humid(1 if st.hm > 0 else 0, d[10], d[3], d[4] * 1e-2, 0.0).mixr
        erro.append((abs(r[4] - ar), ar))
        return r
    fm.lowveg_met = lv
    try:
        _rasteira_caso_b(24)
    finally:
        fm.lowveg_met = guardado
    pior, ar = max(erro)
    ok = pior <= 1e-9
    return ok, (f"rasteira (caso B), 24 h: razão de mistura do ar devolvida pelo lowveg_met difere da do ar em até "
                f"{pior:.3g} kg/kg (ar {ar:.3g}; limite 1e-9)")


def teste_orvalho_rasteira():
    """F3: com o ar da folhagem acima da saturação da folha (orvalho), rpp = 1."""
    import fasst.surfenergy as sfe
    orig, rpps = sfe.sflux, []

    def sf(state, vflag, *a):
        if vflag == 1 and a[13] > a[14]:
            rpps.append(float(a[18]))
        return orig(state, vflag, *a)
    sfe.sflux = npm.sflux = sf
    try:  # ar saturado sem sol: a folha esfria e há orvalho
        noite = [forcante(k, 15.0, rh=100.0, eps_ceu=0.7) for k in range(12)]
        m = FasstStep(parametros("B"), noite[0])
        for k in range(12):
            m.step(None if k == 0 else noite[k])
    finally:
        sfe.sflux = npm.sflux = orig
    ok = bool(rpps) and min(rpps) >= 1.0
    return ok, (f"rasteira, 12 h de ar saturado sem sol: {len(rpps)} chamadas com orvalho; rpp mínimo "
                f"{min(rpps, default=float('nan')):.3g} (tem de ser 1)")


def teste_energia_coluna_rasteira():
    """Coluna solo + folhagem só com condução e fluxos constantes no topo do solo e na folha: o calor guardado
    em cada subpasso (com o delzt que o soil_tmp recebe; a altura da folhagem muda) é a soma dos dois fluxos,
    cada um uma vez."""
    K, C, QG, QF = 1.0, 2.0e6, 20.0, 30.0
    trocas = nucleo_conducao(K, C, 0.0, 0.0)
    se0, guardado, k = npm.surfenergy, {}, 0

    def surfenergy(*a, **kw):
        return dataclasses.replace(se0(*a, **kw), isurfg=QG, isurff=QF, disurfg=0.0, disurff=0.0,
                                   disurffg=0.0, disurfgf=0.0)
    st_tmp, th = trocas["soil_tmp"], trocas["th_param"]

    def th_param(st, *a, **kw):
        r = th(st, *a, **kw)
        for i in range(st.nnodes + 1, st.ntemp + 1):
            st.grspheat[i] = C                     # ρc constante também na folha: o balanço fica exato
        return r

    def soil_tmp(st, *a):
        r = st_tmp(st, *a)
        dz, told, ii = a[13], a[14], a[-2]
        guardado[(k, ii)] = C * sum(float(dz[i]) * float(st.stt[i] - told[i]) for i in range(1, st.ntemp + 1))
        return r                                   # a última iteração do subpasso é a que fica
    trocas.update(surfenergy=surfenergy, soil_tmp=soil_tmp, th_param=th_param)

    with trocar(**trocas):
        m = FasstStep(parametros("B"), forcante(0, 10.0))
        for k in range(48):
            m.step(None if k == 0 else forcante(k, 10.0))
        assert m.state.ntemp == m.state.nnodes + 1
    razao = sum(v for (h, _), v in guardado.items() if h > 0) / ((QG + QF) * 3600.0 * 47)
    ok = abs(razao - 1.0) <= 0.02
    return ok, (f"47 h: ΔH/∫(fluxo do solo + fluxo da folha) = {razao:.3f} (limite 1 ± 0,02; "
                f"com o fluxo do solo contado duas vezes, {(2 * QG + QF) / (QG + QF):.2f})")


def teste_onda_longa_folha_solo():
    """A onda longa que o solo da rasteira ganha da folhagem a folha perde, e vice-versa."""
    import fasst.surfenergy as sfe
    orig, troca_, pares = sfe.sflux, {}, []

    def sf(state, vflag, *a):
        r = orig(state, vflag, *a)
        sem = list(a)
        sem[8] = 0.0                                             # cc1 = 0: sem a troca folha-solo
        troca_[vflag] = r.radlwu - orig(state, vflag, *sem).radlwu
        if vflag == 1:
            pares.append((troca_[0], troca_[1]))
        return r
    sfe.sflux = npm.sflux = sf
    try:
        _rasteira_caso_b(24)
    finally:
        sfe.sflux = npm.sflux = orig
    solo = max(abs(g) for g, _ in pares)
    sobra = max(abs(g + f) for g, f in pares)
    ok = solo > 1.0 and sobra <= 0.5
    return ok, (f"rasteira (caso B), 24 h: troca no solo até {solo:.3g} W/m², solo + folha até {sobra:.3g} W/m² "
                f"(limite 0,5)")


def teste_jacobiano_folha_leve():
    """Folha leve (2e3 J/m²K) com fluxo linear H·(Tar − T): com o jacobiano certo ela fica no equilíbrio."""
    H, TA = 100.0, 20.0
    trocas = nucleo_conducao(1.0, 2.0e6, 0.0, 0.0)
    se0, th, tf = npm.surfenergy, trocas["th_param"], []

    def surfenergy(st, *a, **k):
        t = float(st.stt[st.nnodes + 1]) if st.ntemp > st.nnodes else TA + TREF
        return dataclasses.replace(se0(st, *a, **k), isurfg=0.0, disurfg=0.0, isurff=H * (TA + TREF - t),
                                   disurff=-H, disurffg=0.0, disurfgf=0.0)

    def th_param(st, *a, **k):
        r = th(st, *a, **k)
        for i in range(st.nnodes + 1, st.ntemp + 1):
            st.grspheat[i] = 2.0e3 / float(st.nz[i] - st.nz[i - 1])
        return r
    trocas.update(surfenergy=surfenergy, th_param=th_param)
    with trocar(**trocas):
        m = FasstStep(parametros("B"), forcante(0, TA))
        for k in range(12):
            m.step(None if k == 0 else forcante(k, TA))
            tf.append(float(m.state.stt[m.state.nnodes + 1]) - TREF)
    pior = max(abs(t - TA) for t in tf[2:])
    ok = pior <= 1.0
    return ok, f"12 h: folha de {min(tf[2:]):.1f} a {max(tf[2:]):.1f} °C com o ar a {TA:.0f} °C (limite ±1)"


def teste_ar_calmo_rasteira():
    """Com vento fraco a folha da rasteira continua trocando: cf·uaf = 0,01·(uaf + 0,3) (Deardorff) e a
    resistência aerodinâmica não é zero, então rpp > 0 com os estômatos abertos. Cobertura no teto (0,98): com o
    vento mínimo de 2 m/s (teste 35), só a folhagem fechada chega abaixo de 0,2 m/s, onde o Fortran zerava a troca."""
    guardado, regs = fm.lowveg_met, []

    def lv(st, *a):
        r = guardado(st, *a)
        regs.append((float(st.uaf), float(r[1]), float(r[3]), float(st.rsl)))
        return r
    fm.lowveg_met = lv
    try:
        calmo = [forcante(k, 15.0, ws=0.1) for k in range(12)]
        p = parametros("B")
        p.low_veg = dataclasses.replace(p.low_veg, density=0.98)
        m = FasstStep(p, calmo[0])
        for k in range(12):
            m.step(None if k == 0 else calmo[k])
    finally:
        fm.lowveg_met = guardado
    erro = max(abs(cf * u - 0.01 * (u + 0.3)) for u, cf, _, _ in regs)
    rpp = min(p for _, _, p, _ in regs)
    uaf = min(u for u, *_ in regs)
    ok = erro <= 1e-6 and rpp > 0.0 and uaf < 0.2
    return ok, (f"rasteira fechada, 12 h com vento de 0,1 m/s: uaf a partir de {uaf:.3f} m/s (tem de ser < 0,2); "
                f"cf·uaf difere de Deardorff em até {erro:.2e} m/s (limite 1e-6); rpp mínimo {rpp:.3g} (tem de ser > 0)")


def _troca_da_folha(ws, horas=8):
    """Uma linha por chamada do lowveg_met no caso B com vento constante ws, para os testes 33 a 36."""
    import fasst.surfenergy as sfe
    from fasst.functions import spheats
    lv0, sf0, nd0, se0, regs, cd = fm.lowveg_met, sfe.sflux, sfe.newdrag, npm.surfenergy, [], {}

    def lv(st, *a):
        r, d, v = lv0(st, *a), a[-2], st.vegl_type           # d = dmet 0-based: [0] sol, [2] vento
        f1 = 1.0 / min(1.0, max(1e-6, (4e-3 * d[0] + 5e-3) / (0.81 * (4e-3 * d[0] + 1.0))))
        agua, murcha, cheio = (sum(float(st.rk[v, i]) * float(x[i]) for i in range(1, st.nnodes + 1))
                               for x in (st.soil_moist, st.nsoilp[:, 16], st.nsoilp[:, 17]))
        f2 = max(min(1.0, (agua - murcha) / (cheio - murcha)), 1e-6)
        w = max(2.0, d[2])
        regs.append(dict(uaf=float(st.uaf), cf=float(r[1]), rsl=float(st.rsl),
                         rsl_doc=float(st.veg_prp[v, 1]) / st.lail * f1 / f2 if st.ftemp > TREF else 0.0,
                         uaf_doc=0.83 * st.sigfl * w * st.sqrt_chnf + (1.0 - st.sigfl) * w,
                         vento=1.1 * st.lail * float(r[1]) * float(spheats(a[-3], Phase.DRY_AIR)) * st.uaf * float(r[0])))
        return r

    def sf(state, vflag, *a):
        regs[-1][("sh_solo", "sh_folha")[vflag]] = float(a[11])
        if vflag == 0:                                        # a[9] = taf; falta a densidade, que sai do surfenergy
            regs[-1]["vento_solo"] = ((1.0 - state.sigfl) * cd[0] + state.sigfl * cd[1]) * float(
                spheats(a[9], Phase.DRY_AIR)) * state.uaf
        return sf0(state, vflag, *a)

    def nd(state, vflag, *a):
        cd[vflag] = nd0(state, vflag, *a)                     # fica a última chamada: a do calor sensível
        return cd[vflag]

    def se(*a, **k):
        r = se0(*a, **k)
        regs[-1]["vento_solo"] *= r.rhoag
        return r
    fm.lowveg_met, sfe.sflux, sfe.newdrag, npm.surfenergy = lv, sf, nd, se      # uma chamada por lowveg_met
    try:
        met = [forcante(k, 15.0, ws=ws, rh=50.0) for k in range(horas)]
        m = FasstStep(parametros("B"), met[0])
        for k in range(horas):
            m.step(None if k == 0 else met[k])
    finally:
        fm.lowveg_met, sfe.sflux, sfe.newdrag, npm.surfenergy = lv0, sf0, nd0, se0
    return regs


def teste_cf_da_folha():
    """TR-04-25, eq. 10: Cf = 0,01·(1 + 0,3/Waf), sem a cobertura sigma_f."""
    pior = max(abs(r["cf"] / (0.01 * (1.0 + 0.3 / r["uaf"])) - 1.0) for r in _troca_da_folha(3.0))
    return pior <= 1e-6, f"rasteira, 8 h: Cf difere da eq. 10 do TR-04-25 em até {100 * pior:.3g} %"


def teste_estomatos_sem_deficit():
    """TR-04-25, eq. 19 e Tabela 2: gD = 0 na vegetação baixa, então rs = rsmin/LAI·f1·f2, sem o déficit de vapor."""
    pior = max(abs(r["rsl"] - r["rsl_doc"]) / max(r["rsl_doc"], 1.0) for r in _troca_da_folha(3.0))
    return pior <= 1e-6, f"rasteira, 8 h, ar a 50 %: rs difere de rsmin/LAI·f1·f2 em até {100 * pior:.3g} %"


def teste_vento_minimo_folhagem():
    """TR-04-25, eq. 11: o vento acima da folhagem é de no mínimo 2 m/s."""
    regs = _troca_da_folha(0.5)
    pior = max(abs(r["uaf"] - r["uaf_doc"]) for r in regs)
    return pior <= 1e-6, (f"rasteira, 8 h com vento de 0,5 m/s: Waf a partir de {min(r['uaf'] for r in regs):.3f} m/s; "
                          f"difere da eq. 11 em até {pior:.3g} m/s")


def teste_troca_sem_vento():
    """TR-04-25, eqs. 7 e 32: 2 W/m²K somados à troca sensível da folha e do solo sob ela."""
    regs = [r for r in _troca_da_folha(0.5) if "sh_folha" in r]
    folha = max(abs(r["sh_folha"] - r["vento"] - 2.0) for r in regs)
    solo = max(abs(r["sh_solo"] - r["vento_solo"] - 2.0) for r in regs)
    return max(folha, solo) <= 1e-3, (f"rasteira, 8 h com vento de 0,5 m/s: a parcela sem vento difere de 2 em até "
                                      f"{folha:.3g} (folha) e {solo:.3g} W/m²K (solo)")


def teste_condutividade_congelado():
    """B3: solo congelado segue Johansen/CLM5 (eqs. 2.6.78 e 2.6.83): Ke = Sr com água + gelo, e os poros do
    ksat divididos entre líquido e gelo. Comparado com o nó saturado sem gelo, sem depender dos sólidos."""
    m = modelo([(0.0, 1.0), (2.0, 1.0)], 0.3, 1.0)
    st = m.state
    i, zeros = st.nnodes - 1, [0.0] * len(st.stt)
    n, seco = float(st.nsoilp[i][2]), float(st.nsoilp[i][6])

    def k(liq, gelo, t):
        st.soil_moist[i], st.ice[i], st.stt[i], st.wvc[i] = liq, gelo, t, 0.0
        fm.th_param(st, i, 0.0, 0.0, zeros, zeros)
        return float(st.grthcond[i])

    agua = k(n, 0.0, TREF + 1e-3)
    cheio = k(0.0, n, TREF - 1e-3)
    meio = k(0.0, 0.5 * n, TREF - 1e-3)
    misto = k(0.5 * n, 0.5 * n, TREF)
    razao = float(thconds(TREF, Phase.ICE)) / float(thconds(TREF, Phase.WATER))
    pior = max(abs(cheio / (agua * razao ** n) - 1.0), abs(meio / (0.5 * (seco + cheio)) - 1.0),
               abs(misto / (agua * razao ** (0.5 * n)) - 1.0))
    return pior <= 1e-2, (f"k seco {seco:.2f}, saturado líquido {agua:.2f}, saturado gelado {cheio:.2f}, meio gelado "
                          f"{meio:.2f} W/mK; maior desvio do CLM5 {pior:.3f} (limite 0,01)")


def teste_troca_vento_fraco():
    """newdrag com a superfície mais quente que o ar (instável). O denominador ln(z/z0h) − ψh(ζ) + ψh(ζ0) é uma
    integral de z0h a z, sempre positiva: o coeficiente não pode zerar nem disparar com vento fraco. E a passagem
    por Rib = −5, onde a fórmula muda, tem de ser contínua."""
    ta, z = 278.0, 2.0

    def cd(u, ts):
        st = types.SimpleNamespace(iheightn=z, hm=0.0, uaf=u, rough=0.01, z0l=0.02)
        return newdrag(st, 1, ta, ts, 2.27e-5)

    ventos = [0.05 + 0.005 * i for i in range(1, 90)]
    cs = [(cd(u, ta + dt), u) for u in ventos for dt in range(1, 31)]
    menor, maior = min(c for c, _ in cs), max(c * u for c, u in cs)

    def em_rib(rib, u=0.3):
        r = rib * u * u / (2.0 * 9.81 * z)
        return cd(u, ta * (1.0 - r) / (1.0 + r))

    salto = abs(em_rib(-5.01) / em_rib(-4.99) - 1.0)
    return menor > 0.0 and maior <= 0.05 and salto <= 0.01, (
        f"superfície 1 a 30 K mais quente, vento 0,055 a 0,5 m/s: menor CD {menor:.3g} (> 0), maior CD·u {maior:.3g} m/s "
        f"(limite 0,05, uns 60 W/m²K); salto em Rib = −5: {100 * salto:.1f} % (limite 1 %)")


def teste_raizes_tiram_a_transpiracao():
    """Caso B, 3 a 40 h, sem chuva até a 41: a água que a coluna perde fora do topo e do fundo tem de ser a que a folha transpira
    (latente da folha menos a evaporação da lâmina). Conta pelo fechamento da coluna, não pelo que o código pede."""
    met = ler_met(MET)
    m = FasstStep(parametros("B"), registro(met[0]))
    st, S, sub = m.state, {}, [0]
    se, fp = npm.surfenergy, fm.flow_param

    def _se(state, ii, *a, **k):
        r = se(state, ii, *a, **k)
        sub[0] = ii
        if ii >= 1:
            S[("folha", ii)] = r.lhtf * r.rpp * (r.mixrf - r.mixraf) / r.lh * state.deltat_fasst - getattr(state, "evap_lamina", 0.0) * state.deltat_fasst * 1e3
        return r

    def _fp(state, isn, qtop, qtopv, *a, **k):
        r = fp(state, isn, qtop, qtopv, *a, **k)
        if isn == 1 and sub[0] >= 1:
            S[("borda", sub[0])] = (qtop + qtopv + float(r[0])) * state.deltat_fasst * 1e3
        return r

    def coluna():
        return sum(float((st.soil_moist[i] + st.ice[i] * 0.917) * st.delzs[i]) for i in range(1, st.nnodes + 1)) * 1e3

    npm.surfenergy, fm.flow_param = _se, _fp
    folha = borda = 0.0
    try:
        for k in range(41):
            S.clear()
            sub[0] = 0
            m.step(None if k == 0 else registro(met[k]))
            if k == 2:
                antes = coluna()
            elif k > 2:
                folha += sum(v for (c, _), v in S.items() if c == "folha")
                borda += sum(v for (c, _), v in S.items() if c == "borda")
    finally:
        npm.surfenergy, fm.flow_param = se, fp
    raizes = antes + borda - coluna()
    return folha > 0.1 and abs(raizes - folha) <= 0.05 * folha, (
        f"rasteira, 3 a 40 h: a folha transpira {folha:.3f} mm; as raízes tiram {raizes:.3f} mm da coluna (limite 5 %)")


def teste_raizes_nao_esfriam_o_solo():
    """Coluna a 10 °C sem fluxo de calor nas pontas, com as raízes tirando 1e-7 m³/m³ por segundo de cada nó por 25 h: a água sai
    com a temperatura do próprio solo, então a coluna continua a 10 °C."""
    TAXA = 1e-7

    def soil_moisture(st, sm_old, *a):
        for i in range(1, st.nnodes + 1):
            st.sink[i] = TAXA * st.delzs[i]
            st.soil_moist[i] = sm_old[i] - TAXA * st.deltat_fasst
        return 0.0, 0.0, 0.0, 0.0, 0.0

    trocas = nucleo_conducao(1.0, 2.0e6, 0.0, 0.0)
    trocas["soil_moisture"] = soil_moisture
    with trocar(**trocas):
        m = modelo([(0.0, 10.0), (2.0, 10.0)], 0.15, 10.0)
        theta0 = float(m.state.soil_moist[m.state.nnodes])
        for k in range(25):
            m.step(None if k == 0 else forcante(k, 10.0))
        st = m.state
        pior = max(abs(float(st.stt[i]) - TREF - 10.0) for i in range(1, st.nnodes + 1))
        theta = float(st.soil_moist[st.nnodes])
    return pior <= 0.02 and theta < theta0 - 0.008, (f"25 h de retirada (umidade de {theta0:.4f} a {theta:.4f}): maior mudança de temperatura "
                                           f"{pior:.3f} K (limite 0,02)")


def teste_agua_no_solo_congelado():
    """Solo nu, úmido, com o ar a −8 °C por 14 h, chuva de 4 mm/h com o ar a −1 °C por 4 h e degelo a +6 °C até 24 h. O gelo não pode
    esconder água: o que evapora sai da coluna, e a chuva fica no solo, na poça ou escorre."""
    h, m = _solo_nu_sintetico(24, [(0.0, 0.5), (2.0, 3.0)], lambda k: -8.0 if k < 14 else -1.0 if k < 18 else 6.0,
                              lambda k: 4.0 if 14 <= k < 18 else 0.0)
    lat, seco, erro, gelo = h[13][0], h[13][1], h[23][1], max(x[2] for x in h)
    ok = gelo > 0.1 and lat < -0.3 and abs(seco) <= 0.1 * abs(lat) and abs(erro) <= 0.16
    return ok, (f"solo nu congelado: até 14 h evaporam {-lat:.3f} mm e a coluna erra {seco:+.3f} mm (limite 10 %); "
                f"com 16 mm de chuva e o degelo, até 24 h, erra {erro:+.3f} mm (limite 0,16)")


def teste_energia_da_sublimacao():
    """Solo nu congelado, ar a −8 °C, 30 h: a entalpia da coluna cai o que o topo perde. Com vento de 0,1 m/s o surfenergy cobra o calor
    de sublimação, que já inclui o de fundir o gelo que sai; com 2 m/s, só o de evaporar. O gelo que sai leva sua entalpia (−L·m)."""
    res = {}
    for ws in (0.1, 2.0):
        m = modelo([(0.0, 0.5), (2.0, 3.0)], 0.4, -8.0, ws=ws, rh=30.0)
        st, F, U = m.state, [0.0, 0.0], [None]
        se, mf = npm.surfenergy, npm._mudar_fase

        def _se(*a, **k):
            U[0] = se(*a, **k)
            return U[0]

        def _mf(s, *a):
            r, dt = U[0], s.deltat_fasst
            F[0] += dt * (0.5 * (r.isurfg + s.isurfoldg) + 0.075)                       # fluxo do topo e do fundo (W/m²)
            if s.meltfl == "s":
                F[1] += r.lheatg * (r.mixraf - r.rhsurf * r.mixrgrs) / r.lh * dt        # kg/m²; sublimar < 0
            return mf(s, *a)

        npm.surfenergy, npm._mudar_fase = _se, _mf
        try:
            for k in range(30):
                m.step(None if k == 0 else forcante(k, -8.0, ws=ws, rh=30.0))
                if k == 3:
                    H0 = entalpia(st)
                    F[:] = 0.0, 0.0
        finally:
            npm.surfenergy, npm._mudar_fase = se, mf
        res[ws] = (entalpia(st) - H0, F[0] - LHFUS * F[1], F[1])
    pior = max(abs(dh / q - 1.0) for dh, q, _ in res.values())
    return res[0.1][2] < -0.5 and res[2.0][2] == 0.0 and pior <= 0.02, "; ".join(
        f"vento {ws} m/s: ΔH {dh / 1e6:.3f}, esperado {q / 1e6:.3f} MJ/m², {-s:.2f} mm com o calor de sublimação" for ws, (dh, q, s)
        in res.items()) + " (limite 2 %)"


def teste_degelo_no_solo_cheio():
    """Solo nu cheio e congelado, com poça; 4 h de neve e degelo a +6 °C: a água do degelo que não cabe no nó de cima empoça ou
    escorre. A água do nó, com o gelo contado como água, não passa da porosidade (o gelo ocupa 9 % a mais, e isso é físico).
    Chegam cerca de 20 mm e cabem 4 (nó e poça)."""
    def registro_neve(k):
        f = forcante(k, -8.0 if k < 4 else -1.0 if k < 6 else -3.0 if k < 10 else 6.0)
        if 4 <= k < 6:
            f["PREC"], f["PT"] = 4.0, 2.0
        elif 6 <= k < 10:
            f["PREC"], f["PT"] = 3.0, 3.0
        return f

    p = parametros("B")
    p.low_veg = LowVegetation(0)
    p.initial_temperatures = [(0.0, -1.0), (2.0, 3.0)]
    p.initial_moistures = [(0.0, 0.37), (2.0, 0.37)]
    m = FasstStep(p, registro_neve(0))
    st, pior, neve = m.state, (-1.0, 0), 0
    for k in range(30):
        m.step(None if k == 0 else registro_neve(k))
        neve += st.hm > 0.0
        if k >= 6:
            n = st.nnodes
            pior = max(pior, (float(st.soil_moist[n] + st.ice[n] * RHO_GELO / 1000.0 - st.nsoilp[n, 24]), k))
    escoa = getattr(m.fm.profile, "escoamento", 0.0) * 1e3
    return neve > 6 and pior[0] <= 0.005 and escoa >= 12.0, (
        f"{neve} h com neve; maior água − porosidade no nó de cima {pior[0]:+.4f}, hora {pior[1]} (limite 0,005); "
        f"escoam {escoa:.1f} mm (mínimo 12)")


def teste_raizes_da_alta():
    """Alta, 17 h: com a folha seca, as raízes cedem a água que o dossel transpira, até o teto da eq. 28 do TR-04-25."""
    import fasst.module_canopy as mc
    orig, razoes = mc.canopy_moist, []

    def cm(state, *a):
        seca = max(float(v) for v in state.storcl) <= 0.0
        r = orig(state, *a)
        # evaporação das três camadas: kg/m²s por área de dossel -> m/s de água por área de solo, como etrh e trmhm
        dossel = -sum(float(v) for v in r[5][1:4]) / 1000.0 * float(state.sigfh)
        if seca and dossel > 1e-9:
            razoes.append(float(getattr(state, "etrh", 0.0)) / min(dossel, float(state.trmhm)))
        return r

    mc.canopy_moist = cm
    try:
        _dossel("alta", horas=17)
    finally:
        mc.canopy_moist = orig
    pior, maior = min(razoes, default=0.0), max(razoes, default=0.0)
    return len(razoes) >= 10 and pior >= 0.95 and maior <= 1.05, (
        f"alta, 17 h: em {len(razoes)} chamadas com a folha seca e transpirando, as raízes cedem de {pior:.2f} a {maior:.2f} do que ela pede, "
        "até o teto (limite 0,95 a 1,05)")


def teste_teto_das_raizes():
    """BATS 1e, eqs. 61 e 62, a fonte da eq. 28 do TR-04-25: o teto da transpiração é máximo (1,5e-7·σf m/s) com o solo saturado e
    zero no ponto de murcha. O TR e o Fortran tinham o peso invertido."""
    import fasst.module_canopy as mc
    guardado = fm.lowveg_met, mc.canopy_moist
    lv, cm = guardado
    tetos = []

    def _lv(state, *a):
        r = lv(state, *a)
        tetos.append(float(state.trmlm) / (1.5e-7 * float(state.sigfl)))
        return r

    def _cm(state, *a):
        r = cm(state, *a)
        tetos.append(float(state.trmhm) / (1.5e-7 * float(state.sigfh)))
        return r

    fm.lowveg_met, mc.canopy_moist = _lv, _cm
    try:
        fr = {}
        for veg in ("rasteira", "alta"):
            for sat in (0.98, 0.0272):                                # 0,0272 da porosidade: o ponto de murcha do SP
                tetos.clear()
                _dossel(veg, horas=1, umidade=sat)
                fr[veg, sat] = tetos[0]
    finally:
        fm.lowveg_met, mc.canopy_moist = guardado
    ok = all((0.9 <= f <= 1.01) if sat > 0.5 else (f <= 0.1) for (_, sat), f in fr.items())
    return ok, "teto / (1,5e-7·σf), saturado (0,9 a 1,01) e no ponto de murcha (máximo 0,1): " + "; ".join(
        f"{veg} {fr[veg, 0.98]:.3f} e {fr[veg, 0.0272]:.3f}" for veg in ("rasteira", "alta"))


def teste_chuva_abaixo_de_ks():
    """Chuva constante mais fraca que a condutividade saturada infiltra toda, por mais seco que esteja o solo embaixo (Rubin e Steinhardt,
    1963): 6 h de 9 mm/h na areia (SP) a 15 °C, onde K saturada = 11,8 · (0,539 + 0,021 · 15) = 10,07 mm/h."""
    h, m = _solo_nu_sintetico(8, [(0.0, 15.0), (2.0, 15.0)], lambda k: 15.0, lambda k: 9.0 if 2 <= k < 8 else 0.0)
    escoa, poca, nc = m.fm.profile.escoamento * 1e3, float(m.state.hpond) * 1e3, len(m.fm.profile.nao_convergidos)
    erro = h[-1][1]
    ok = escoa + poca <= 0.01 and abs(erro) <= 0.1 and nc == 0
    return ok, (f"54 mm em 6 h, a 90 % da condutividade saturada: escoam {escoa:.2f} mm e empoçam {poca:.2f} (limite da soma 0,01); "
                f"erro da água {erro:+.3f} mm (limite 0,1); {nc} subpassos sem convergir (limite 0)")


def teste_camadas_em_serie():
    """Areia (SP) sobre outra camada, tudo saturado e com a mesma carga: entre os nós das duas passa a condutividade em série, a média
    harmônica das saturadas (Freeze e Cherry, 1979). Sobre concreto (tipo 20, Ks = 1e-10 cm/s) não passa quase nada."""
    razoes = []
    for tipo in (12, 20):                                              # argila (CH) e concreto (CO)
        p = parametros("A")
        p.layers = [SoilLayer(6, 0.3), SoilLayer(tipo, 1.7)]
        m = FasstStep(p, forcante(0, 15.0))
        m.step(None)
        st, n = m.state, m.state.nnodes
        j = next(i for i in range(1, n + 1) if st.ntype[i] == 6)       # nó mais fundo da areia
        for i in range(1, n + 1):
            st.soil_moist[i], st.ice[i], st.phead[i], st.stt[i] = float(st.nsoilp[i][9]), 0.0, 0.0, TREF + 15.0
        fm.flow_param(st, 1, 0.0, 0.0, 0.0, st.nz, st.delzs)
        ks, d = [float(st.nsoilp[i][7]) * 1e-2 * (0.53888 + 0.02096 * 15.0) for i in (j - 1, j)], [float(st.delzs[i]) for i in (j - 1, j)]
        serie = sum(d) / (d[0] / ks[0] + d[1] / ks[1])
        razoes.append(float(st.khl[j]) * float(st.nz[j] - st.nz[j - 1]) / serie)
    return all(abs(r - 1.0) <= 0.01 for r in razoes), (
        f"condutividade entre as camadas / em série: areia sobre argila {razoes[0]:.3f}, sobre concreto {razoes[1]:.3f} (limite 1 ± 0,01)")


# (nome, função, deve passar hoje?)
TESTES = [("1 erfc", teste_erfc, True), ("2 linear", teste_linear, True), ("3 Stefan", teste_stefan, True),
          ("4 LW", teste_lw, True), ("5 princípio do máximo", teste_maximo, True),
          ("6 capacidade da folhagem", teste_capacidade_folhagem, False),
          ("7 volume do nó de superfície", teste_volume_no_superficie, True),
          ("8b volumes do fundo", teste_volumes_do_fundo, True),
          ("8c água nas fronteiras", teste_agua_nas_fronteiras, True),
          ("8 subpasso estável", teste_subpasso_estavel, True),
          ("9 evaporação remove água", teste_evaporacao_remove_agua, True),
          ("10 interceptação", teste_interceptacao, True),
          ("11 G das folhas esféricas", teste_g_esferica, True),
          ("12 conservação da radiação no dossel", teste_conservacao_radiacao_dossel, True),
          ("13 ar no dossel", teste_ar_no_dossel, True),
          ("14 Beer-Lambert da difusa", teste_beer_lambert_difusa, True),
          ("15 limite LAI → 0", teste_limite_lai0, True),
          ("16 limite fração de alta 0", teste_limite_fracao0, True),
          ("17 limite fração de alta 1", teste_limite_fracao1, False),
          ("18 camada-limite da folha do dossel", teste_camada_limite_folha, True),
          ("19 estômatos da rasteira", teste_estomatos_rasteira, True),
          ("20 folha fechada do dossel", teste_folha_fechada_dossel, True),
          ("21 folha fechada da rasteira", teste_folha_fechada_rasteira, True),
          ("22 convergência da rasteira sem gelo", teste_convergencia_rasteira, True),
          ("23 entalpia no congelamento", teste_entalpia_congelamento, True),
          ("24 água no congelamento", teste_agua_no_congelamento, True),
          ("25 umidade do ar na rasteira", teste_umidade_do_ar_rasteira, True),
          ("26 orvalho na rasteira", teste_orvalho_rasteira, True),
          ("27 energia da coluna com rasteira", teste_energia_coluna_rasteira, True),
          ("28 onda longa folha-solo", teste_onda_longa_folha_solo, True),
          ("29 jacobiano da folha leve", teste_jacobiano_folha_leve, True),
          ("30 ar calmo na rasteira", teste_ar_calmo_rasteira, True),
          ("31 condutividade do solo congelado", teste_condutividade_congelado, True),
          ("32 troca com vento fraco", teste_troca_vento_fraco, True),
          ("33 Cf da folha", teste_cf_da_folha, True),
          ("34 estômatos sem déficit de vapor", teste_estomatos_sem_deficit, True),
          ("35 vento mínimo na folhagem", teste_vento_minimo_folhagem, True),
          ("36 troca sem vento", teste_troca_sem_vento, True),
          ("37 balanço da lâmina", teste_balanco_da_lamina, True),
          ("38 lâmina seca com energia", teste_lamina_seca, True),
          ("39 chuva com o solo cheio", teste_chuva_com_solo_cheio, True),
          ("40 raízes", teste_raizes_tiram_a_transpiracao, True),
          ("41 calor das raízes", teste_raizes_nao_esfriam_o_solo, True),
          ("42 água no solo congelado", teste_agua_no_solo_congelado, True),
          ("43 raízes da alta", teste_raizes_da_alta, True),
          ("44 teto das raízes", teste_teto_das_raizes, True),
          ("45 energia da sublimação", teste_energia_da_sublimacao, True),
          ("46 degelo no solo cheio", teste_degelo_no_solo_cheio, True),
          ("47 chuva abaixo da condutividade saturada", teste_chuva_abaixo_de_ks, True),
          ("48 camadas em série", teste_camadas_em_serie, True),
          ("49 estômatos do dossel", teste_estomatos_dossel, True),
          ("50 onda longa do dossel", teste_onda_longa_dossel, True),
          ("51 fração do dossel", teste_fracao_do_dossel, True),
          ("52 dossel sem densidade", teste_densidade_do_dossel, True),
          ("53 Newton do dossel", teste_newton_do_dossel, True),
          ("54 camada sem espessura", teste_camada_sem_espessura, True),
          ("55 dossel sem média móvel", teste_dossel_sem_media, True),
          ("56 feixe direto no dossel", teste_feixe_direto_dossel, True),
          ("57 inclinação das folhas", teste_inclinacao_das_folhas, True),
          ("58 emissão do mesmo registro", teste_emissao_do_mesmo_registro, True),
          ("59 dossel sem folhas", teste_dossel_sem_folhas, True),
          ("60 calmaria no dossel", teste_troca_do_dossel_na_calmaria, True),
          ("61 água do dossel", teste_agua_do_dossel, True),
          ("62 ponderação pela fração", teste_ponderacao_do_dossel, True)]

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if "--sinal-antigo" in sys.argv:
        ok, txt = teste_stefan(sinal_antigo=True)
        print(f"3 Stefan com o sinal ANTIGO: {'passou' if ok else 'falhou'}: {txt}")
        sys.exit(0 if not ok else 1)          # o esperado é falhar
    falhas = []
    for nome, f, espera in TESTES:
        ok, txt = f()
        rot = ("OK" if ok else "FALHOU") if espera else ("FALHA ESPERADA" if not ok else "PASSOU (retire a falha esperada)")
        print(f"{nome}: {rot}: {txt}", flush=True)
        if ok != espera:
            falhas.append(nome)
    if falhas:
        print("ERRO em:", ", ".join(falhas))
        sys.exit(1)
    print("OK: solucoes conhecidas")
