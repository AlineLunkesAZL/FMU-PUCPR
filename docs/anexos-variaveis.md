# Anexos A e B: variáveis da FMU e correspondência com o FASST

Os nomes da FMU são os de `greenroof_fmu.py` (`ENTRADAS`, `PARAMETROS`, `PARAMETROS_INT`,
`SAIDAS`) e os argumentos de `fasst_adaptador.py`. As colunas do FASST são as dos `ref_*.csv`
do Fortran e dos CSVs de `tests/reference/`. É isso que `tests/comparar_baseline_grayling.py`
usa.

**Estado: provisório.** A FMU já chama o FASST (`FasstAdaptador` → `FasstStep`), mas a lista
final de entradas, parâmetros e saídas depende da resposta da orientadora. Os valores
padrão são os do caso B do Grayling, para a FMU padrão reproduzir o teste.

Só existe o contorno inferior original do FASST: fluxo fixo de 0,15 W/m² no fundo e lençol
freático. `T_laje` (entrada), `q_laje` e `escoamento` (saídas) saíram da FMU até o fundo
acoplado à laje ser implementado.

## Anexo A: entradas e parâmetros

### Entradas (a cada passo; no acoplamento vêm do DOMUS)

| FMU | Unidade | FASST (`.met`) | Unidade no `.met` | Conversão |
|---|---|---|---|---|
| `T_ar` | K | `tmp` (col. 6) | °C | `tmp + 273,15` |
| `UR` | 0 a 1 | `rh` (col. 7) | % | `rh / 100` |
| `G_sol` | W/m² | `tsol` (col. 23) | W/m² | nenhuma |
| `L_ceu` | W/m² | `ir` (col. 27) | W/m² | nenhuma |
| `vento` | m/s | `ws` (col. 8) | m/s | nenhuma |
| `chuva` | kg/(m²·s) | `prec` (col. 10), `pt` (col. 11) | mm por passo | `prec = chuva · dt`; `pt = 2` (chuva) quando há precipitação. Neve não é tratada |
| `p_atm` | Pa | `ap` (col. 5) | mbar | `ap = p_atm / 100` |

O passo k usa a linha k do `.met`: a meteorologia do **fim** do passo, como no FASST.

O adaptador também preenche:
- a data (`year`, `doy`, `hr`, `min`), a partir de `ano0`, `dia0` e `hora0` mais o tempo decorrido;
- `zen` e `az`, com o `sol_zen` do FASST. No Grayling ele difere até 0,72° do `zen` do `.met`.

### Parâmetros (fixos na inicialização)

| FMU | Unidade | FASST | Grayling (A / B) |
|---|---|---|---|
| `lat`, `lon`, `elev` | graus, graus, m | cabeçalho do `.met` | 44,7 / −84,64 / 351,8 |
| `fuso` | h | `timeoffset` (cabeçalho do `.met`) | −4 |
| `dt_passo` | s | `timstep` × 3600 (= passo de comunicação) | 3600 |
| `ano0`, `dia0`, `hora0` | — | data do 1º registro do `.met` | 1992, 259, 0 |
| `vegl_type` | — | `vegl_type` do `fassti.inp` (`FASST_defaultvegprop.inp`) | 0 / 2 (grama curta) |
| `soil_type` | — | tipo da camada no `fassti.inp` (USCS) | 6 (SP) |
| `h_sub` | m | espessura da camada no `fassti.inp` | 2,0 |
| `max_steps` | — | capacidade da série (passos que a FMU aceita) | 8784 |

Fixos no código (`FIXOS` em `greenroof_fmu.py`), como no `fassti.inp` do Grayling:
`mgap=2`, `gwl=-1`, `frozen=100`, `mstflag=1`, `vitd_index=1`.

Temperatura e umidade iniciais não são parâmetros: o FASST as calcula, como nos casos A e B.

O perfil tem no mínimo 2 m: o `initprofile` ainda não usa as opções de malha da `FasstStep`
(`min_depth_m`, `mesh_dz0_m`). Um substrato fino é esticado até 2 m.

## Anexo B: saídas

| FMU | Unidade | FASST (coluna da baseline) | Unidade | Correspondência | Casos |
|---|---|---|---|---|---|
| `T_sub` | K | `fst.Grtemp` | K | igual | A, B |
| `theta` | m³/m³ | `fst.Grmoistv` | m³/m³ | igual | A, B |
| `LE` | W/m² | `flx.LHeat` | W/m² | `LHeat = −LE` (no `flx`, positivo = para a superfície; `LE > 0` = evaporação) | A, B |
| `T_folha` | K | `vgt.LVegTmp` | K | igual | B (em A vale 9999, sem vegetação) |
| `n_nao_conv` | – | não está na baseline: contador `NewProfileState.saidas_newton` | – | subpassos do passo aceitos sem o Newton do perfil convergir; > 0 = passo suspeito | A, B |

A `FasstStep` devolve mais saídas (`FasstStep.OUTPUTS`, com os nomes da baseline): todas são
comparadas no teste `--passo`. Para virar saída da FMU, uma delas entra em `SAIDAS` de
`greenroof_fmu.py`, no retorno de `FasstAdaptador.passo` e aqui.

Fonte única no código: `MAPA` e `parametros()` em `tests/comparar_baseline_grayling.py`. Se esta
tabela mudar, eles mudam junto.
