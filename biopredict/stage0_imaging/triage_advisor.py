"""Estágio 0 — conselheiro de triagem por regra.

Mapeia (reação de Gram, morfologia) para um diferencial de patógenos do escopo
e uma orientação empírica educacional, lendo `gram_triage.yaml`. Espelha o
padrão de MorphologyResolver (Estágio 2): config no __init__, `self.warnings`,
falha honesta — observação fora do escopo devolve UNKNOWN + aviso, nunca chuta.
"""

from __future__ import annotations

import yaml

from biopredict.core.config import Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import (
    Arrangement,
    EmpiricalGuidance,
    GramObservation,
    GramStain,
    GramTriageCall,
    Morphology,
)

_log = get_logger("stage0.triage_advisor")


class TriageAdvisor:
    """Aconselha a triagem por lookup das regras de `gram_triage.yaml`."""

    def __init__(self, config: Config) -> None:
        self.config = config
        self.warnings: list[str] = []
        self._buckets, self._not_considered = self._load()

    def _load(self) -> tuple[list[dict], list[str]]:
        path = self.config.gram_triage_path
        if not path.is_file():
            _log.error("regras de triagem ausentes: %s", path)
            return [], []
        with open(path, encoding="utf-8") as f:
            data = yaml.safe_load(f) or {}
        buckets = data.get("buckets", [])
        _log.info("gram_triage carregado: %d bucket(s)", len(buckets))
        return buckets, data.get("not_considered", [])

    def _match(self, observation: GramObservation) -> dict | None:
        gram = observation.gram.value
        morph = observation.morphology.value
        for bucket in self._buckets:
            rule = bucket.get("match", {})
            if rule.get("gram") == gram and morph in rule.get("morphology", []):
                return bucket
        return None

    def advise(
        self, observation: GramObservation
    ) -> tuple[GramTriageCall, list[EmpiricalGuidance]]:
        """Devolve (triagem, orientações). Sem match -> UNKNOWN + aviso."""
        self.warnings = []

        if not self._buckets:
            self.warnings.append(
                "Estágio 0: regras de triagem não carregadas (gram_triage.yaml "
                "ausente) — triagem indisponível."
            )
            return self._unknown(observation), []

        bucket = self._match(observation)
        if bucket is None:
            self.warnings.append(
                f"Estágio 0: a observação (Gram={observation.gram.value}, "
                f"morfologia={observation.morphology.value}) está fora do escopo "
                "de triagem deste protótipo — não foi possível orientar."
            )
            return self._unknown(observation), []

        species = list(bucket["compatible_species"])
        triage = GramTriageCall(
            gram=observation.gram,
            morphology=observation.morphology,
            arrangement=observation.arrangement,
            compatible_species=species,
            confidence=1.0,  # completude da observação; NÃO probabilidade de espécie
            source="regra de triagem (gram_triage.yaml)",
            image=observation.image,
        )
        if observation.gram is GramStain.NEGATIVE and observation.arrangement not in (
            Arrangement.UNKNOWN,
            Arrangement.SINGLE,
        ):
            self.warnings.append(
                "Estágio 0: arranjo não refina espécie no grupo Gram-negativo "
                "(indistinguível por Gram)."
            )

        emp = bucket.get("empirical", {})
        guidance = [
            EmpiricalGuidance(
                spectrum_class=" ".join(emp.get("spectrum_class", "").split()),
                rationale=" ".join(emp.get("rationale", "").split()),
                source_citation=emp.get("source_citation", ""),
                not_considered=list(self._not_considered),
            )
        ]
        return triage, guidance

    @staticmethod
    def _unknown(observation: GramObservation) -> GramTriageCall:
        """Triagem 'não realizada' — tudo UNKNOWN (respeita a invariante GN)."""
        return GramTriageCall(
            gram=GramStain.UNKNOWN,
            morphology=Morphology.UNKNOWN,
            arrangement=Arrangement.UNKNOWN,
            compatible_species=[],
            confidence=0.0,
            source="observação fora do escopo de triagem",
            image=observation.image,
        )
