"""Pre-computa o cenario base e os casos oficiais da validacao no cache em disco, para a
demonstracao abrir sem esperar.

    python scripts/precomputar.py            # base (1 e 2 semanas, janela) + casos A e B (648 h)
    python scripts/precomputar.py --rapido   # so a base de 1 semana

Roda ate 3 simulacoes em paralelo (cada uma num processo proprio).
"""
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from painel import backends, configuracao as cfg  # noqa: E402
from painel.parametros import PERIODOS, Parametros  # noqa: E402


def main():
    if cfg.problemas_repo():
        sys.exit("repositorio incompleto:\n" + "\n".join(cfg.problemas_repo()))
    tarefas = {"base semana": lambda: backends.run_simulation(Parametros(), "semana")}
    if "--rapido" not in sys.argv:
        tarefas |= {
            "base duas_semanas": lambda: backends.run_simulation(Parametros(), "duas_semanas"),
            "base janela": lambda: backends.run_simulation(Parametros(), "janela"),
            "oficial A (648 h)": lambda: backends.rodar_caso_oficial("A", PERIODOS["janela"]),
            "oficial B (648 h)": lambda: backends.rodar_caso_oficial("B", PERIODOS["janela"]),
        }
    print(f"repositorio: {cfg.REPO}\ncache: {cfg.DIR_CACHE}")
    t0 = time.perf_counter()
    with ThreadPoolExecutor(max_workers=3) as ex:
        futuros = {nome: ex.submit(f) for nome, f in tarefas.items()}
        for nome, fut in futuros.items():
            r = fut.result()
            print(f"  {nome:20s} pronto ({r.meta.get('tempo_s', 0):.0f} s de simulacao)")
    print(f"total: {time.perf_counter() - t0:.0f} s")


if __name__ == "__main__":
    main()
