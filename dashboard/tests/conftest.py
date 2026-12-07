import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from painel import backends, configuracao as cfg  # noqa: E402

HORAS_TESTE = 168      # o prefixo de 1 semana reproduz a execucao completa (Fase 0)


@pytest.fixture(scope="session")
def cache_temporario(tmp_path_factory):
    """Cache vazio so para os testes: cada sessao roda o FASST de verdade."""
    antigo = cfg.DIR_CACHE
    cfg.DIR_CACHE = tmp_path_factory.mktemp("cache")
    yield cfg.DIR_CACHE
    cfg.DIR_CACHE = antigo


@pytest.fixture(scope="session")
def resultado_base(cache_temporario):
    from painel.parametros import Parametros
    return backends.run_simulation(Parametros(), "semana", "python")
