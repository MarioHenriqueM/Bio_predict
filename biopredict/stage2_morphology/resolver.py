"""Estágio 2 — resolução de morfologia e Gram a partir da espécie.

Lookup determinístico: dada a espécie identificada no Estágio 1, consulta
`species_traits.yaml` e devolve morfologia + coloração de Gram. Não há ML
aqui — para uma espécie conhecida esses traços são fato consolidado, então
este estágio é 100% funcional desde a Fundação.
"""

from __future__ import annotations

import yaml

from biopredict.core.config import Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import GramStain, Morphology, MorphologyCall

_log = get_logger("stage2.resolver")


class MorphologyResolver:
    """Resolve (morfologia, Gram) por lookup da tabela de referência."""

    def __init__(self, config: Config) -> None:
        self.config = config
        self.warnings: list[str] = []
        self._traits = self._load_traits()

    def _load_traits(self) -> dict:
        path = self.config.species_traits_path
        if not path.is_file():
            _log.error("tabela de traços ausente: %s", path)
            return {}
        with open(path, encoding="utf-8") as f:
            data = yaml.safe_load(f) or {}
        traits = data.get("species", {})
        _log.info("species_traits carregado: %d espécies", len(traits))
        return traits

    def resolve(self, species: str | None) -> MorphologyCall:
        """Devolve a morfologia e o Gram da espécie, ou UNKNOWN se não houver."""
        self.warnings = []

        if species is None:
            self.warnings.append(
                "Estágio 2: espécie não identificada — morfologia e Gram não "
                "puderam ser resolvidas."
            )
            return MorphologyCall(
                morphology=Morphology.UNKNOWN,
                gram=GramStain.UNKNOWN,
                source="espécie não identificada",
            )

        entry = self._traits.get(species)
        if entry is None:
            self.warnings.append(
                f"Estágio 2: espécie '{species}' fora da tabela de referência."
            )
            return MorphologyCall(
                morphology=Morphology.UNKNOWN,
                gram=GramStain.UNKNOWN,
                source=f"espécie '{species}' não consta em species_traits.yaml",
            )

        try:
            morphology = Morphology(entry["morphology"])
            gram = GramStain(entry["gram"])
        except (KeyError, ValueError) as exc:
            self.warnings.append(
                f"Estágio 2: entrada inválida para '{species}' em "
                f"species_traits.yaml ({exc})."
            )
            return MorphologyCall(
                morphology=Morphology.UNKNOWN,
                gram=GramStain.UNKNOWN,
                source=f"entrada malformada para '{species}'",
            )

        return MorphologyCall(
            morphology=morphology,
            gram=gram,
            source="lookup determinístico (species_traits.yaml, Bergey's Manual)",
        )
