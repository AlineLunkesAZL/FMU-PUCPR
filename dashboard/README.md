# Painel de demonstração do FASST (cobertura verde)

Painel em Streamlit + Plotly para mostrar o FASST-Python (transcrição do FASST, Frankenstein &
Koenig, 2004) a pessoas de fora do projeto: visualizar resultados, alterar alguns parâmetros,
rodar e comparar cenários, e ver a validação contra o Fortran.

O painel **não altera nada** no repositório do FASST. Ele lê o código e as entradas de lá e roda
cada simulação num diretório temporário próprio.

## Instalação

Requer Python 3.14 (a versão da baseline validada do FASST-Python).

```powershell
cd dashboard
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
```

O `numpy` fica fixado em 2.5.2, a versão com que a baseline foi validada contra o Fortran
(`requirements.txt` da raiz do repositório).

## Como apontar para o repositório

O painel fica em `dashboard/`, dentro do repositório, e por padrão usa a pasta acima dele
como raiz. Para apontar para outra cópia do repositório:

```powershell
$env:FASST_REPO = "C:\caminho\para\FMU-PUCPR"
```

**Por que `PYTHONPATH` em vez de `pip install -e`:** o repositório não tem `pyproject.toml`, e
instalá-lo em modo editável exigiria acrescentar arquivos lá. O painel nem importa o pacote
`fasst` no próprio processo: cada simulação roda num processo novo (`python -c "from
fasst.fasst_driver import main; ..."`) com `PYTHONPATH` na raiz do repositório e o diretório
temporário como diretório corrente. O repositório faz o mesmo na sua baseline
(`tests/2026-11-12-gerar_baseline_grayling.py`). O processo separado também evita que as
threads do Streamlit disputem o diretório corrente e que sobre estado de módulo de uma
execução para outra.

Outras variáveis de ambiente:

| variável | uso |
|---|---|
| `FASST_PAINEL_CACHE` | pasta do cache de resultados (padrão: `./cache`) |
| `FASST_FMU` | caminho de um `.fmu` (padrão: `GreenRoofFMU.fmu` na raiz do repositório, se existir) |

## Como rodar

Antes da demonstração, pré-compute o cenário base e os casos da validação, para o painel abrir
na hora. Leva cerca de 7 min, com 3 simulações em paralelo:

```powershell
.venv\Scripts\python scripts\precomputar.py
```

Depois:

```powershell
.venv\Scripts\python -m streamlit run app.py
```

Abra http://localhost:8501. O servidor escuta só em `localhost`
(`.streamlit/config.toml`). Para mostrar em outra máquina da rede, troque `address`.

Testes (cerca de 4 min, porque rodam o FASST de verdade com cache vazio):

```powershell
.venv\Scripts\python -m pytest
```

## O que o painel mostra

| aba | conteúdo |
|---|---|
| Visão geral | o modelo e o fluxo DOMUS → FMU → FASST; indicadores do cenário; parâmetros; proveniência (commit e impressão digital do código) |
| Temperaturas | folhagem (`LVegTmp`), superfície do solo (`SfTmp`) e ar; dia em destaque; FASST-Fortran sobreposto no cenário validado |
| Balanço de energia | radiação líquida (derivada), `SHeat`, `LHeat`, `CHeat`, `PHeat` e `Sum` do `.flx` |
| Perfil no solo | mapas profundidade × tempo de temperatura e umidade (`.grd`) |
| Comparação de cenários | até 3 cenários no mesmo gráfico e tabela com a diferença dos indicadores |
| Validação | FASST-Python × FASST-Fortran nos casos oficiais A e B até o 1º gelo do solo (A: 648 h; B: 199 h): máx. \|dif\|, RMSE, MBE, R² por variável |

Todo gráfico traz a origem dos dados na legenda (FASST-Python, FASST-Fortran, FMU), tem
download do CSV e exporta PNG pelo ícone de câmera.

**Parâmetros** (desmarcado = valor do próprio FASST, como no caso validado):

| parâmetro | onde age no FASST | faixa |
|---|---|---|
| LAI máximo da grama | `FASST_defaultvegprop.inp`, tipo 2, col. 6 (cópia editada no diretório temporário) | 0,5–5 |
| altura da vegetação [cm] | `ihfol` do `fassti.inp` | 5–50 |
| albedo da folhagem | tabela, cols. 14–15 (absortividade) e `ifola` | 0,10–0,35 |
| saturação inicial θ/θmáx | perfil inicial de umidade do `fassti.inp` (o FASST lê como fração do teor máximo) | 0,10–0,95 |
| camada superficial (avançado) | 1ª camada de outro material USCS sobre areia SP até 2 m | 0,05–0,30 m |

## Organização

```
app.py                 interface (barra lateral e abas)
painel/textos.py       TODOS os textos da interface (traduzir aqui)
painel/configuracao.py caminhos (repositório, cache, FMU)
painel/parametros.py   parâmetros, faixas e períodos
painel/entradas.py     monta fassti.inp, corta o .met e edita a cópia da tabela de vegetação
painel/backends.py     run_simulation(params, periodo, backend) e o cache em disco
painel/parsers.py      leitura das saídas do FASST e dos ref_*.csv, com instante e unidades
painel/indicadores.py  indicadores e métricas (RMSE, MBE, R²)
painel/validacao.py    comparação com o Fortran
painel/graficos.py     estilo e paleta dos gráficos
scripts/precomputar.py pré-cômputo do cache
tests/                 pytest
```

Cache: `cache/<chave>/` guarda as saídas brutas e um `meta.json`. A chave inclui backend,
parâmetros, período e uma impressão digital do código `fasst/`, das entradas do repositório e
do gerador de entradas do painel. Se algum deles mudar, o cache antigo deixa de ser usado. Pode
apagar a pasta à vontade.

## Limitações conhecidas

- **Um único clima.** O repositório só tem `grayling_1992.met` (Grayling, Michigan, EUA,
  15/09 a 26/10/1992, outono). Não há semana de verão nem ano completo. Os períodos começam
  sempre no 1º registro: cortar o fim do `.met` reproduz exatamente o início da execução
  completa, mas começar no meio perderia a correspondência com o Fortran.
- **Validação só no caso base.** A referência do Fortran existe para os casos A (solo nu) e
  B (grama), dias 259–285. Qualquer parâmetro alterado gera um cenário sem referência, e o
  painel avisa. Depois do dia 285 cai neve e o Python diverge do Fortran, por isso o painel não
  oferece esse trecho.
- **Não há fluxo de calor para o interior.** O FASST original não tem laje nem ambiente
  interno: o fundo é um fluxo fixo de 0,15 W/m² mais o lençol freático, e a coluna tem no
  mínimo 2 m (`MINDEPTH`). O indicador mostrado no lugar é a condução na superfície do solo
  (`CHeat`), rotulada como tal. `q_laje` só existirá com a FMU acoplada à laje.
- **O `.flx` é da superfície do solo**, sob a vegetação: não inclui a componente da folhagem
  (o próprio arquivo diz isso). A radiação líquida é derivada (SDown + SUp + IRdown + IRup).
- **Pico de `LHeat`** de cerca de −2413 W/m² em 19/09/1992 às 22h, presente também no
  `ref_flx.csv` do Fortran. É do modelo; o eixo do balanço é recortado em ±300 W/m² por padrão,
  com o valor citado abaixo do gráfico.
- **Albedo da folhagem tem efeito pequeno neste clima.** No FASST ele só entra no balanço da
  vegetação baixa quando falta a radiação solar refletida medida.
- **Backend FMU.** Usa `GreenRoofFMU.fmu` da raiz do repositório (gerada por `build.bat`) ou
  o `.fmu` de `FASST_FMU`. Roda num processo novo, ~30 s por semana, sem cache em disco. Com os
  parâmetros padrão reproduz o FASST-Python no caso B (`tests/test_indicadores_fmu.py`). Os
  parâmetros do painel ainda não chegam à FMU (são ignorados, com aviso), a FMU não tem laje
  (`T_laje`/`q_laje`) nem perfil por nó, e as variáveis dela ainda são provisórias.
- **EnergyPlus, DOMUS e medições: indisponíveis.** Não há esses dados no repositório. A aba de
  validação diz o que seria necessário.
- **Tempo de simulação.** ~1 min por semana de clima no caso base; camadas superficiais finas
  deixam até ~5× mais lento. O resultado de cada combinação fica no cache.
- `CHeat1` e `MlTmp` do `.flx` e os campos do `.snw` (não gravado nestes casos) têm significado
  a confirmar; o painel não os interpreta.
