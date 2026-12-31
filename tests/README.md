# Testes

Todos rodam da raiz do repositório, com os casos A (solo nu) e B (grama) do Grayling, nas
648 h da baseline (`reference/`, a saída do `fasst_driver.main`: o FASST inteiro).

A comparação vai às 648 h nos dois casos, com ou sem gelo: a baseline é a saída do próprio
FASST-Python. Enquanto ela era a do Fortran, a comparação parava na primeira hora com gelo, porque
o calor latente de congelamento tem o sinal corrigido em `fasst/soil_tmp.py` (o Fortran tinha o
sinal de quem esfria, e o Newton não convergia ao congelar).

```
python -B tests/comparar_baseline_grayling.py --controle   # comparador: baseline x baseline
python -B tests/comparar_baseline_grayling.py --passo      # FASST dividido = FASST inteiro
python -B tests/comparar_baseline_grayling.py              # adaptador da FMU x baseline
python -B tests/testar_congelamento_grayling.py            # congelamento de 23 e 24/09 (caso B)
python -B tests/testar_solucoes_conhecidas.py             # condução e congelamento x solução conhecida
python -B tests/rodar_fmu.py GreenRoofFMU.fmu              # FMU x adaptador em Python
```

Cada caso leva alguns minutos. Se algum caso diverge, o script sai com código 1 e mostra o
primeiro instante e a primeira coluna que divergem. As saídas vão para
`tests/saida/grayling-<caso>-<fst|flx|vgt>-<modo>.csv`, com os nomes de coluna de `reference/`.
O GitHub Actions roda os cinco primeiros e o `testar_solucoes_conhecidas.py --sinal-antigo` a cada push e PR
(`.github/workflows/comparacao-baseline.yml`).

## `testar_congelamento_grayling.py`: 23 e 24/09

Roda o adaptador no caso B por 240 h (15/09 0 h a 24/09 23 h) com o limite de iterações do
Newton (`fasst.new_profile._MAXITER`) em 10, 20 e 50. Os critérios:
- o mínimo da superfície em 23 e em 24/09 varia no máximo 0,1 °C entre os três limites;
- a superfície só fica abaixo de 0 °C com o ar abaixo de 0 °C;
- abaixo de 0,5 °C, ela não muda de uma hora para a outra mais que o ar + 1 °C; a exceção é a hora
  em que ela esfria e para em 0 °C (a água começando a congelar);
- `theta` fica entre 0 e a porosidade (0,375);
- com o limite 10, as horas em que o Newton aceitou algum subpasso sem convergir (saída
  `n_nao_conv` do adaptador e da FMU) são exatamente as medidas: nenhuma. Se uma mudança no FASST mudar essa lista, confira e atualize
  `NAO_CONVERGE`.

Com o sinal antigo do calor latente (no código do PR #15), o teste falha: 23/09 ia a −4,19 / −3,24 /
−7,40 °C e 24/09 a −1,32 °C com o ar a +0,8 °C, e o critério 3 pega os saltos de 23/09 7 h e de
24/09 8 h.

## `testar_solucoes_conhecidas.py`: soluções conhecidas

Cinquenta e cinco casos, cada um com alguns segundos a meio minuto. A docstring do script (casos 1 a 21) e a de cada função (22 a 48, 63 a 65 e 68 a 71) descrevem o caso e seu limite:
1. degrau de fluxo num meio semi-infinito (erfc);
2. estado estacionário linear;
3. avanço da frente de congelamento (Stefan);
4. resfriamento só por onda longa;
5. princípio do máximo;
6. capacidade térmica da folhagem da rasteira (caso B);
7. volume do nó de cima do solo sob a rasteira (C4, corrigido na Fase 4); 8b. volumes do solo somam a coluna (B8, corrigido na Fase 2; com rasteira, C4, na Fase 4); 8c. água entrando nos nós de fronteira, com e sem rasteira, não muda a temperatura de uma coluna isotérmica;
8. subpasso interno dentro do critério de estabilidade do próprio `initprofile`;
9. evaporação do solo nu tirando da coluna a água do latente, com o sinal certo;
10. interceptação da chuva pela rasteira;
11. projeção G das folhas esféricas (0,5);
12. conservação da radiação no dossel;
13. ar dentro do dossel independente da origem da escala de temperatura;
14. transmissão difusa do dossel contra Beer-Lambert;
15 a 17. casos-limite do dossel: LAI → 0, fração de alta 0 e fração de alta 1;
18. resistência da camada-limite das folhas do dossel;
19. resistência estomática da rasteira (caso B) nunca abaixo de rsmin/LAI;
20 e 21. folha seca com estômatos fechados sem receber calor latente além do orvalho (dossel e rasteira);
22. convergência da rasteira sem gelo (no máximo 1 % dos subpassos sem convergir);
23. a entalpia de uma coluna que congela cai o que saiu pelo topo (0,2 %);
24. o congelamento não cria água, com o subpasso de 300 s;
25. a umidade do ar usada pela rasteira é a do ar (A1);
26. com orvalho na rasteira, `rpp = 1` (F3);
27. a coluna com rasteira guarda o fluxo do solo mais o da folha, cada um uma vez;
28. a onda longa trocada entre folha e solo entra com sinais opostos nos dois;
29. a folha leve com fluxo linear fica no equilíbrio (sinal do jacobiano do nó de cima);
30. com vento fraco sob folhagem fechada (Waf < 0,2 m/s) a folha da rasteira continua trocando (Deardorff);
31. o solo congelado conduz como no CLM5 (água e gelo no número de Kersten);
32. com vento fraco e superfície quente, o coeficiente de troca do `newdrag` não zera, não dispara e é contínuo em Rib = −5;
33. coeficiente de troca da folha da rasteira sem sigma_f (TR-04-25, eq. 10);
34. resistência estomática da rasteira sem o déficit de vapor (TR-04-25, Tabela 2: gD = 0);
35. vento de no mínimo 2 m/s acima da folhagem (TR-04-25, eq. 11);
36. 2 W/m²K de troca sem vento, somados, na folha e no solo sob ela (TR-04-25, eqs. 7 e 32);
37. água da lâmina na folha da rasteira: chuva = solo + evaporação + lâmina (TR-04-25, eqs. 25 e 38);
38. a parte molhada da folha evapora sem estômato, e o latente da folha cobre a água que sai;
39. com o nó de cima cheio, e com chuva acima da condutividade saturada, a chuva entra no solo, fica na poça ou escorre: nada some;
40. as raízes tiram da coluna a água que a folha transpira;
41. a água que as raízes tiram não esfria o solo;
42. no solo congelado, a chuva congela, fica na poça ou escorre, e a evaporação sai do gelo: nada some;
43. com a folha do dossel seca, as raízes cedem a água que ele transpira, até o teto da eq. 28;
44. o teto da eq. 28 é máximo no solo saturado e zero no ponto de murcha (BATS 1e, eqs. 61 e 62);
45. a evaporação do solo congelado fecha a energia, com o calor de evaporar (vento normal) ou o de sublimar (vento fraco);
46. o degelo sobre o solo cheio empoça ou escorre, sem passar da porosidade;
47. a chuva mais fraca que a condutividade saturada infiltra toda, mesmo com o solo seco embaixo;
48. entre duas camadas saturadas passa a condutividade em série, e sobre concreto não passa quase nada;
63. o substrato que enche sobre a laje não perde água nem esquenta: o que não cabe empoça ou escorre (os números 49 a 62 são da Fase 5);
64. a água que sobe pelo fundo de um solo cheio transborda para a poça, com o calor dela;
65. a chuva em areia sobre silte não some nem esquenta o solo, mesmo nos subpassos que não convergem;
68. no solo quase seco, a evaporação e o latente param na umidade residual, sem criar água (66 e 67 são do PR da malha);
69. o mesmo com o nó de cima seco e congelado: conta o gelo e o líquido;
70. nesse solo seco e congelado, a entalpia da coluna cai o que o topo perde;
71. o solo sem água não evapora, nu ou sob grama, e com água o fluxo é beta·(q_af − q_sat) (Lee e Pielke, 1992, eqs. 3, 5 e 7; TR-04-25, eqs. 36 e 40).

Os casos 1 e 2 trocam em memória `th_param`, `flow_param`, `soil_moisture`, `surfenergy` e o
fluxo do fundo, para isolar a condução. Os casos 6, 13, 15 a 18 e 20 são FALHAS
ESPERADAS: documentam erros do código atual, achados nas Etapas 2 a 7 do pente fino. O script
sai com 0 enquanto eles falham, e com 1 se um deles passar, para que a marcação seja retirada junto com a correção.
Os casos 1, 3, 4, 5 e 8 passam desde as correções da Fase 1 e da mudança de fase por entalpia, e
os casos 11, 12 e 14 desde as correções do dossel da Etapa 6. Os casos 7, 23, 31 e 32 passam desde a Fase 4, e o 8b e o 8c, com rasteira, também. Os casos 33 a 36 passam desde a D4. Os casos 9, 10 e 37 a 46 passam desde as correções da água, e o 47, desde a média da condutividade entre os nós. O 48 já passava: ele impede trocar essa média por uma aritmética simples.
`--sinal-antigo` roda o caso 3 com o calor latente ao contrário na mudança de fase (congelar esfria o
nó) e sai com 0 se o caso falhar, como deve.

## `--passo`: FASST dividido = FASST inteiro

A `FasstStep` (`fasst/fasst_step.py`: `__init__` + `step()`) recebe o `.met` registro a
registro, com as 32 colunas que o driver lê, e os parâmetros do `fassti.inp` de cada caso
(`parametros()` no script). Compara todas as colunas que ela devolve e que têm o mesmo nome na
baseline, na precisão impressa: a diferença tem que ser no máximo meia unidade da última casa
gravada. Também confere a data (`Year`, `JD`, `Hr`, `M`) de cada linha.

`max_steps=979` (os registros do `.met`) e `open_ended=False` reproduzem o `iend` do driver.

## Padrão: adaptador da FMU x baseline

`FasstAdaptador.passo` (`fasst_adaptador.py`) recebe só as entradas da FMU, em SI, e
calcula a data e o ângulo zenital por conta própria. Também compara na precisão impressa: a
maior diferença nas 648 h é 0,004998 em `Grtemp` (baseline com 2 casas), apesar de o zênite
do `sol_zen` diferir até 0,72° do `.met`.

| saída do adaptador | coluna da baseline | casos |
|---|---|---|
| `T_sub` [K] | `fst.Grtemp` | A, B |
| `theta` [m³/m³] | `fst.Grmoistv` | A, B |
| `-LE` [W/m²] | `flx.LHeat` (positivo = para a superfície) | A, B |
| `T_folha` [K] | `vgt.LVegTmp` | B (em A vale 9999, sem vegetação) |

Entradas (`.met` → adaptador): `tmp` °C → `T_ar` K; `rh` % → `UR` (0 a 1); `tsol` → `G_sol`;
`ir` → `L_ceu`; `ws` → `vento`; `prec` mm/passo ÷ 3600 → `chuva` kg/(m²·s); `ap` mbar × 100 →
`p_atm` Pa. O passo k usa a linha k do `.met`, que é a meteorologia do fim do passo, sem
deslocar a série. Lista completa em `docs/anexos-variaveis.md`.

## `rodar_fmu.py`: FMU x Python e x baseline

Precisa de `pip install pythonfmu fmpy` (testado com pythonfmu 0.7.0 e fmpy 0.3.31) e da FMU
gerada (`build.bat` ou `build.sh` na raiz). O script valida o `modelDescription.xml`, roda a
FMU no caso B com o fmpy fazendo o papel do DOMUS e compara com o adaptador em Python puro:
a diferença tem que ser 0. Depois compara a FMU com a baseline, na precisão impressa.

O mestre seta, antes de `doStep(t, dt)`, as entradas do fim do passo (registro de `t + dt`).
Antes de `exitInitializationMode`, seta as de `t0`. O passo de comunicação tem que ser igual
ao parâmetro `dt_passo`.
