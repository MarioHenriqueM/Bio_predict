"""Logging estruturado — substitui o `print()` solto do código legado.

Todo log sai sob o namespace `biopredict`, em stderr, para não poluir o stdout
(reservado ao resultado da CLI). `get_logger("core.pipeline")` devolve um
logger filho `biopredict.core.pipeline`.
"""

from __future__ import annotations

import logging
import sys

_ROOT_NAME = "biopredict"
_configured = False


def _configure_root() -> None:
    """Configura o logger raiz `biopredict` uma única vez."""
    global _configured
    if _configured:
        return
    # Garante acentos corretos no log mesmo em consoles Windows não-UTF-8.
    try:
        sys.stderr.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(
        logging.Formatter(
            fmt="%(asctime)s %(levelname)-7s [%(name)s] %(message)s",
            datefmt="%H:%M:%S",
        )
    )
    root = logging.getLogger(_ROOT_NAME)
    root.addHandler(handler)
    root.setLevel(logging.INFO)
    root.propagate = False
    _configured = True


def get_logger(name: str) -> logging.Logger:
    """Retorna um logger filho sob o namespace `biopredict`."""
    _configure_root()
    return logging.getLogger(f"{_ROOT_NAME}.{name}")
