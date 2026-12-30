# Baseline de referência: FASST Python, caso Grayling (MI, 1992)

Gerado pelo Python. **Esta versão não é mais igual ao Fortran:** inclui as correções da Fase 1 do plano de
correção (B1, B11, D1), a mudança de fase por entalpia (B2/B4), a Fase 2 (B8, volume dos nós de fronteira), a Fase 3
(calor latente da água na rasteira), a Fase 4 (gelo: heave desligado e B3; C4, volume do nó de cima do solo sob a
rasteira; coeficiente de troca do `newdrag` com vento fraco), a D4 (troca de calor da folha da rasteira conforme o
TR-04-25), as correções da água (PR #21: interceptação e lâmina na folha, infiltração e poça, evaporação do solo e
água das raízes), a média da condutividade hidráulica entre os nós (a chuva abaixo da condutividade saturada não escorre
mais) e o limite do nó cheio, com a umidade do solo tirada do balanço dos fluxos em todo subpasso (PR #24). Com a água fechando, o solo do caso B não congela mais.
A primeira, igual ao Fortran, está no histórico (tag `v0.1-baseline-grayling`; antes da Fase 1,
`baseline-antes-fase1`; antes da Fase 2, `baseline-antes-fase2`; antes da Fase 3, `baseline-antes-fase3`;
antes da Fase 4, `baseline-antes-fase4`; antes da D4, `baseline-antes-d4`;
antes das correções da água, `baseline-antes-agua`; antes da média da condutividade, `baseline-antes-media-k`;
antes do balanço da umidade, `baseline-antes-balanco-agua`).

Esta é a "resposta certa" para os testes de regressão da FMU. Os CSVs são a saída do FASST
em Python nos dois casos do pacote `referencia_fortran_grayling` (enviado pela orientadora).
## Ambiente

| item | valor |
|---|---|
| código | `main` após o PR #22 (`5dd88d7`) + nó cheio e balanço da umidade (PR #24, `c4ef117`) |
| Python | 3.14.10 |
| NumPy | 2.5.2 |
| sistema | Windows-10-10.0.19045-SP0 |
| pacotes | `2026-11-12-requirements-baseline.txt` (`pip freeze`) |

## Comando exato

Executado da raiz do repositório, só com arquivos versionados:

```
python -B tests/2026-11-12-gerar_baseline_grayling.py tests/inputs/grayling tests/inputs/grayling tests/reference
```

Os CSVs foram gerados originalmente a partir do pacote `referencia_fortran_grayling` e das
tabelas de `exemplo/`. Rodar o comando acima, com as cópias em `tests/inputs/grayling/`,
reproduz os 8 CSVs byte a byte.

O script copia as entradas de cada caso para um diretório temporário e roda
`fasst.fasst_driver.main(['fasst_driver', 'fassti.inp'])` num processo novo. Depois
converte `saida.fst/.flx/.vgt/.grd` em CSV. Cada execução completa (A e B) leva cerca de 8 min.

## Arquivos de entrada

Todos versionados em `tests/inputs/grayling/`, com os nomes originais (o FASST os abre pelo
nome, por isso não seguem o padrão de data).

| arquivo | origem | sha256 |
|---|---|---|
| `grayling_1992.met` | pacote da orientadora | `31feeacd50a1356628e08e1890a86ead847b2c1da2b71791fbf03958c8d5f10c` |
| `FASST_defaultlayerprop.inp` | pacote | `0fee8545c1d53863ca849a998667dc3f71644a08d790e18291c5998531195d88` |
| `FASST_defaultvegprop.inp` | pacote | `e2e9f1b32c28eeb4faedd60675f084b6a8fe7712a1110322d16747366e3a34e5` |
| `A_solo_nu/fassti.inp` | pacote | `7d82b4fbdc04f87ca2c9cefae5ee2679a9763e86f90b5e8ba017c33b8ff077be` |
| `B_grama/fassti.inp` | pacote | `1b52bee75a219367ba33e646f74f0c750d519044a0672d767130b63383ad0477` |
| `MODIS_IGBP_vegprop.inp` | tabela padrão do FASST (cópia de `exemplo/`) | `d3331b5a207f24434ffdee5cd08d9964c3dd645373007edf7f35e1ba0312eb5d` |
| `UMD_LDAS_vegprop.inp` | tabela padrão do FASST (cópia de `exemplo/`) | `8aa4bd0c2293558c8e97b04d677b785b6238e07c5dc4218b6e2b368c2d1a2002` |
| `fasstusersoil.inp` | vazio (cópia de `exemplo/`) | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |

Os três últimos não vêm no pacote, mas o driver Python exige que existam. No caso A, o
resultado é idêntico com essas tabelas e com arquivos vazios.

Também estão em `A_solo_nu/` e `B_grama/` os `ref_*.csv` do pacote: a resposta do FASST Fortran
nas mesmas 648 h. O script usa o cabeçalho deles como nomes de coluna dos CSVs, e eles servem
para a comparação com o Fortran (`comparar_com_fortran.py`).

## Saídas

Período: dias 259 a 285 de 1992 (15/09 a 11/10), 648 horas, sem neve. É o mesmo período da
referência Fortran. A partir do dia 286 cai neve e o Python e o Fortran divergem.

Colunas: `time_s` (segundos desde o primeiro registro do met, 1992-259 00:00), seguida dos mesmos
nomes de coluna dos `ref_*.csv`. Assim os arquivos servem direto no `comparar_com_fortran.py`.
Os valores são os números impressos pelo FASST, sem reformatar.

| arquivo | linhas (sem cabeçalho) | colunas | sha256 |
|---|---|---|---|
| `2026-11-12-grayling-A-fst.csv` | 648 | 49 | `b9a46b6bc9e26f0c599d0f4b50870e0d2c0ff33b24bbed2db166523bafd8fa6f` |
| `2026-11-12-grayling-A-flx.csv` | 648 | 18 | `b2837db4f14800eefc8160f89b2a8378b177c5d4f5f1994d9dd7038c309c3b1d` |
| `2026-11-12-grayling-A-vgt.csv` | 648 | 22 | `564ca7c41d600bc7bd32f9f889b491f9791cc68fe8235db4c5d9c10e4de1f068` |
| `2026-11-12-grayling-A-grd.csv` | 7776 | 14 | `12cce310d3ff20cb44eccf46a4db93ebe4e0f47c160da0c5a10ef4b79c5b8e11` |
| `2026-11-12-grayling-B-fst.csv` | 648 | 49 | `c3d6db77343cc9c63ba88a21b2ad98102222134b7cdbfb3201c3069be7959cb1` |
| `2026-11-12-grayling-B-flx.csv` | 648 | 18 | `d2294ee65d7e7069777778d3cde94734ea674f174f3e26a94320cf2a4c30207a` |
| `2026-11-12-grayling-B-vgt.csv` | 648 | 22 | `0b982b44c652f556c75f25c894d12c36b35bd57002880c8eb1d759e84475eb0a` |
| `2026-11-12-grayling-B-grd.csv` | 7776 | 14 | `8a8e9a37d035ba71991c7d016b384b7f879a2565b825275ecf0748ddd12bcd14` |

`fst` = superfície, `flx` = fluxos de energia, `vgt` = vegetação, `grd` = perfil do solo
(12 nós por hora, chave `N`).

## Comparação com o Fortran (só a baseline `v0.1-baseline-grayling`)

Feita com o `comparar_com_fortran.py` do pacote da orientadora (sha256
`b5ba88ccc6a0a117…`, tolerância padrão 0,01), num ambiente virtual separado com pandas 3.1.1
(o pandas não faz parte do ambiente da baseline). Para cada caso e saída:

```
python comparar_com_fortran.py tests/inputs/grayling/A_solo_nu/ref_fst.csv tests/reference/2026-11-12-grayling-A-fst.csv
```

| caso | fst | flx | vgt | grd |
|---|---|---|---|---|
| A (solo nu) | IGUAL AO FORTRAN | IGUAL AO FORTRAN | IGUAL AO FORTRAN | IGUAL AO FORTRAN |
| B (grama) | IGUAL AO FORTRAN | IGUAL AO FORTRAN | IGUAL AO FORTRAN | IGUAL AO FORTRAN |

Todas as linhas casadas (648 por arquivo, 7 776 no perfil). Nas 158 colunas numéricas a
diferença máxima é 0; as 6 colunas de texto (`FTU`, `USCS`, `FT`) são iguais.

## Determinismo

Na `v0.1-baseline-grayling` o comando foi rodado duas vezes e os 8 CSVs saíram idênticos byte a byte. Nesta
versão também: duas gerações, 8 CSVs idênticos.

## Limite de precisão

Os CSVs têm a precisão impressa pelo FASST: 2 a 5 casas decimais, conforme a coluna. Servem
para regressão com tolerância da ordem de 0,01 (a do `comparar_com_fortran.py`). Não servem
para conferir diferenças de ~1e-10.
