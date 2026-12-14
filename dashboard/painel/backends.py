"""Interface unica `run_simulation(params, periodo, backend) -> Resultado`.

Backends:
  "python"  FASST-Python do repositorio, rodado como o repositorio roda a baseline
            (tests/2026-11-12-gerar_baseline_grayling.py): diretorio temporario proprio
            e processo novo, com PYTHONPATH na raiz do repositorio. O processo novo evita
            disputa de diretorio corrente entre as threads do Streamlit e qualquer estado
            de modulo que sobre de uma execucao para outra.
  "fmu"     a FMU de co-simulacao (FMI 2.0) GreenRoofFMU.fmu, via FMPy. Roda num processo
            novo, pelo mesmo motivo do "python" (a FMU traz o pacote fasst embutido).

Cache em disco: cache/<chave>/ guarda as saidas brutas (saida.*) e meta.json. A chave
inclui o backend, os parametros, o periodo e uma impressao digital do codigo fasst/ e
das entradas do repositorio: se o repositorio mudar, o cache antigo deixa de valer.
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd

from . import configuracao as cfg
from . import entradas, parsers
from .parametros import PERIODOS, Parametros

ORIGEM = {"python": "FASST-Python", "fmu": "FMU", "fortran": "FASST-Fortran"}


@dataclass
class Resultado:
    backend: str
    origem: str
    rotulo: str                     # cenario (ex.: "Base", "Caso oficial B")
    horas: int
    params: dict
    tabelas: dict[str, pd.DataFrame]
    meta: dict = field(default_factory=dict)

    def get(self, tipo):
        return self.tabelas.get(tipo)


@lru_cache(maxsize=1)
def impressao_digital() -> str:
    h = hashlib.sha256()
    arquivos = sorted((cfg.REPO / "fasst").glob("*.py")) + sorted(cfg.DIR_ENTRADAS.rglob("*.inp")) \
        + [cfg.DIR_ENTRADAS / cfg.ARQ_MET]
    proprios = [Path(__file__).with_name(n) for n in ("entradas.py", "parametros.py")]
    for p in arquivos + proprios:                  # o gerador de entradas tambem muda o resultado
        h.update(p.name.encode())
        h.update(p.read_bytes())
    return h.hexdigest()[:16]


def commit_repo() -> str:
    try:
        return subprocess.run(["git", "-C", str(cfg.REPO), "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True, timeout=10).stdout.strip() or "?"
    except OSError:
        return "?"


def _chave(**partes) -> str:
    partes["codigo"] = impressao_digital()
    return hashlib.sha256(json.dumps(partes, sort_keys=True).encode()).hexdigest()[:20]


# --------------------------------------------------------------------- FASST-Python

def _rodar_fasst(preparar: Callable[[Path], None], chave: str, horas: int,
                 progresso: Callable[[float], None] | None) -> tuple[Path, dict]:
    destino = cfg.DIR_CACHE / chave
    if (destino / "meta.json").exists():
        return destino, json.loads((destino / "meta.json").read_text(encoding="utf-8"))
    cfg.DIR_CACHE.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="fasst_painel_") as tmp:
        tmp = Path(tmp)
        preparar(tmp)
        env = dict(os.environ, PYTHONPATH=str(cfg.REPO), PYTHONDONTWRITEBYTECODE="1")
        t0 = time.perf_counter()
        proc = subprocess.Popen(
            [sys.executable, "-B", "-u", "-c",
             "from fasst.fasst_driver import main; main(['fasst_driver', 'fassti.inp'])"],
            cwd=tmp, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        log = []
        for ln in proc.stdout:                 # "Start of run 100 of 168 runs"
            log.append(ln)
            t = ln.split()
            if progresso and len(t) >= 6 and t[0] == "Start" and t[3].isdigit() and t[5].isdigit():
                progresso(int(t[3]) / int(t[5]))
        proc.wait()
        if proc.returncode != 0 or not (tmp / "saida.fst").exists():
            raise RuntimeError("o FASST-Python falhou:\n" + "".join(log[-30:]))
        meta = {"tempo_s": round(time.perf_counter() - t0, 1), "horas": horas,
                "commit": commit_repo(), "codigo": impressao_digital(),
                "inferred": (tmp / "inferred.out").read_text(encoding="latin-1")
                if (tmp / "inferred.out").exists() else "",
                "fassti": (tmp / "fassti.inp").read_text(encoding="latin-1")}
        parcial = cfg.DIR_CACHE / (chave + ".parcial")
        shutil.rmtree(parcial, ignore_errors=True)
        parcial.mkdir()
        for p in tmp.glob("saida.*"):
            shutil.copy(p, parcial / p.name)
        (parcial / "meta.json").write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding="utf-8")
        if destino.exists():                   # outra execucao terminou antes
            shutil.rmtree(parcial, ignore_errors=True)
        else:
            parcial.rename(destino)
    return destino, json.loads((destino / "meta.json").read_text(encoding="utf-8"))


def em_cache(params: Parametros, periodo: str, backend: str = "python") -> bool:
    chave = _chave(tipo="cenario", backend=backend, params=params.como_dict(), horas=PERIODOS[periodo])
    return (cfg.DIR_CACHE / chave / "meta.json").exists()


def run_simulation(params: Parametros, periodo: str, backend: str = "python",
                   progresso: Callable[[float], None] | None = None,
                   rotulo: str = "", t_laje_k: float | None = None) -> Resultado:
    horas = PERIODOS[periodo]
    if backend == "python":
        chave = _chave(tipo="cenario", backend=backend, params=params.como_dict(), horas=horas)
        d, meta = _rodar_fasst(lambda tmp: entradas.preparar_cenario(tmp, params, horas),
                               chave, horas, progresso)
        meta["validado"] = params.eh_padrao()      # = caso B do Grayling, com referencia Fortran
        return Resultado("python", ORIGEM["python"], rotulo, horas, params.como_dict(),
                         parsers.ler_diretorio(d), meta)
    if backend == "fmu":
        return _rodar_fmu(params, horas, rotulo, t_laje_k)
    raise ValueError(f"backend desconhecido: {backend}")


def rodar_caso_oficial(caso: str, horas: int = PERIODOS["janela"],
                       progresso: Callable[[float], None] | None = None) -> Resultado:
    """Caso A ou B com o fassti.inp do repositorio sem edicao (aba Validacao)."""
    chave = _chave(tipo="oficial", caso=caso, horas=horas)
    d, meta = _rodar_fasst(lambda tmp: entradas.preparar_caso_oficial(tmp, caso, horas),
                           chave, horas, progresso)
    meta["validado"] = True
    return Resultado("python", ORIGEM["python"], f"caso {caso}", horas, {"caso": caso},
                     parsers.ler_diretorio(d), meta)


def caso_oficial_em_cache(caso: str, horas: int = PERIODOS["janela"]) -> bool:
    return (cfg.DIR_CACHE / _chave(tipo="oficial", caso=caso, horas=horas) / "meta.json").exists()


def _ler_ref(caso: str, tipo: str) -> pd.DataFrame:
    return parsers.ler_csv_referencia(cfg.DIR_ENTRADAS / cfg.CASOS_OFICIAIS[caso] / f"ref_{tipo}.csv")


@lru_cache(maxsize=None)
def primeiro_gelo(caso: str):
    """Instante do 1o gelo em algum no do ref_grd.csv (None se o caso nao congela, como o A).
    Dali em diante o Fortran diverge do Python de proposito: tem o sinal trocado do calor
    latente de congelamento, corrigido em fasst/soil_tmp.py. Mesmo corte de
    tests/comparar_baseline_grayling.py."""
    grd = _ler_ref(caso, "grd")
    gelo = grd.loc[grd["Ice"] > 0, "instante"]
    return gelo.min() if len(gelo) else None


def referencia_fortran(caso: str, tipo: str) -> pd.DataFrame:
    """ref_*.csv do Fortran, so com os instantes antes do 1o gelo do caso."""
    ref, gelo = _ler_ref(caso, tipo), primeiro_gelo(caso)
    return ref if gelo is None else ref[ref["instante"] < gelo]


# --------------------------------------------------------------------- FMU (FMPy)

FMU_ENTRADAS = ("T_ar", "UR", "G_sol", "L_ceu", "vento", "chuva", "p_atm")
# parametro do painel -> parametro da FMU (nomes de docs/anexos-variaveis.md, provisorios)
FMU_PARAMETROS = {"lai_max": "LAI"}


def fmu_disponivel() -> tuple[bool, str]:
    """(disponivel, motivo). So fica disponivel com FASST_FMU apontando para um .fmu
    legivel que tenha as entradas meteorologicas da FMU."""
    if not cfg.FMU:
        return False, "sem_fmu"
    if not Path(cfg.FMU).is_file():
        return False, "arquivo_inexistente"
    try:
        from fmpy import read_model_description
        md = read_model_description(cfg.FMU)
    except Exception as e:                          # noqa: BLE001 - qualquer falha de leitura
        return False, f"leitura: {e}"
    nomes = {v.name for v in md.modelVariables}
    falta = [n for n in FMU_ENTRADAS if n not in nomes]
    if falta or md.coSimulation is None:
        return False, "interface: faltam " + ", ".join(falta or ["coSimulation"])
    return True, "ok"


def met_para_fmu(horas: int) -> pd.DataFrame:
    """Entradas da FMU a partir do .met (conversoes do Anexo A, docs/anexos-variaveis.md).
    A linha k e a meteorologia do FIM do passo k, como no FASST."""
    linhas = (cfg.DIR_ENTRADAS / cfg.ARQ_MET).read_text(encoding="latin-1").splitlines()
    nomes = linhas[1].split()
    dados = np.array([l.split() for l in linhas[3:3 + horas]], dtype=float)
    m = pd.DataFrame(dados, columns=nomes)
    dt = 3600.0
    return pd.DataFrame({"T_ar": m["tmp"] + 273.15, "UR": m["rh"] / 100, "G_sol": m["tsol"],
                         "L_ceu": m["ir"], "vento": m["ws"], "chuva": m["prec"] / dt,
                         "p_atm": m["ap"] * 100,
                         "Year": m["year"], "JD": m["doy"], "Hr": m["hr"], "M": m["min"]})


def _passos_fmu(fmu: str, horas: int, usados: dict, t_laje_k: float | None, saida: str) -> None:
    """Roda a FMU passo a passo e grava as saidas em `saida` (CSV). Chamada num processo
    novo por _rodar_fmu: a FMU (pythonfmu) importa o pacote fasst da pasta extraida, e numa
    segunda execucao no mesmo processo o modulo ja carregado apontaria para a pasta apagada."""
    from fmpy import extract, read_model_description
    from fmpy.fmi2 import FMU2Slave

    md = read_model_description(fmu)
    vr = {v.name: v.valueReference for v in md.modelVariables}
    saidas = [v.name for v in md.modelVariables if v.causality == "output"]
    met = met_para_fmu(horas)
    dt = 3600.0
    d = extract(fmu)
    s = FMU2Slave(guid=md.guid, unzipDirectory=d, modelIdentifier=md.coSimulation.modelIdentifier,
                  instanceName="painel")
    try:
        s.instantiate()
        s.setupExperiment(startTime=0.0)
        if usados:
            s.setReal([vr[n] for n in usados], list(usados.values()))
        s.enterInitializationMode()

        def seta(k):
            nomes = list(FMU_ENTRADAS)
            vals = [float(met[n].iloc[k]) for n in nomes]
            if t_laje_k is not None and "T_laje" in vr:
                nomes.append("T_laje")
                vals.append(float(t_laje_k))
            s.setReal([vr[n] for n in nomes], vals)

        # convencao do FASST (tests/rodar_fmu.py do repositorio): as entradas de t0 antes de sair
        # da inicializacao (linha 0); antes de doStep(t, dt), as do fim do passo (t + dt)
        seta(0)
        s.exitInitializationMode()
        linhas = [s.getReal([vr[n] for n in saidas])]
        for k in range(1, horas):
            seta(k)
            s.doStep(currentCommunicationPoint=(k - 1) * dt, communicationStepSize=dt)
            linhas.append(s.getReal([vr[n] for n in saidas]))
        s.terminate()
    finally:
        s.freeInstance()
        shutil.rmtree(d, ignore_errors=True)
    pd.DataFrame(linhas, columns=saidas).to_csv(saida, index=False, float_format="%.17g")


def fmu_tem(nome: str) -> bool:
    from fmpy import read_model_description
    return any(v.name == nome for v in read_model_description(cfg.FMU).modelVariables)


def _rodar_fmu(params: Parametros, horas: int, rotulo: str, t_laje_k: float | None) -> Resultado:
    ok, motivo = fmu_disponivel()
    if not ok:
        raise RuntimeError(f"backend FMU indisponivel ({motivo})")
    from fmpy import read_model_description

    md = read_model_description(cfg.FMU)
    vr = {v.name: v.valueReference for v in md.modelVariables}
    usados, ignorados = {}, []
    for nome, valor in params.como_dict().items():
        if valor is None:
            continue
        alvo = FMU_PARAMETROS.get(nome)
        if alvo in vr:
            usados[alvo] = float(valor)
        else:
            ignorados.append(nome)
    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="fmu_painel_") as tmp:
        saida = Path(tmp) / "saidas.csv"
        args = dict(fmu=str(cfg.FMU), horas=horas, usados=usados, t_laje_k=t_laje_k, saida=str(saida))
        proc = subprocess.run(
            [sys.executable, "-B", "-c",
             "import json, sys; from painel.backends import _passos_fmu; _passos_fmu(**json.loads(sys.argv[1]))",
             json.dumps(args)],
            cwd=cfg.DIR_PAINEL, capture_output=True, text=True)
        if proc.returncode != 0 or not saida.exists():
            raise RuntimeError("a FMU falhou:\n" + "\n".join((proc.stdout + proc.stderr).splitlines()[-30:]))
        df = pd.read_csv(saida)
    saidas = list(df.columns)
    met = met_para_fmu(horas)
    for c in parsers.DATA:
        df[c] = met[c].values
    df.insert(0, "instante", pd.to_datetime(df["Year"].astype(int).astype(str)
                                            + df["JD"].astype(int).astype(str).str.zfill(3), format="%Y%j")
              + pd.to_timedelta(df["Hr"], unit="h"))
    df.attrs["unidades"] = {v.name: (v.unit or v.declaredType.unit if v.declaredType else v.unit) or ""
                            for v in md.modelVariables if v.name in saidas}
    df.attrs["descricao"] = {v.name: v.description or "" for v in md.modelVariables if v.name in saidas}
    meta = {"tempo_s": round(time.perf_counter() - t0, 1), "horas": horas, "fmu": str(cfg.FMU),
            "commit": commit_repo(),
            "parametros_usados": usados, "parametros_ignorados": ignorados,
            "t_laje_k": t_laje_k, "validado": params.eh_padrao()}   # FMU padrao = caso B (teste)
    return Resultado("fmu", ORIGEM["fmu"], rotulo, horas, params.como_dict(), {"fmu": df}, meta)
