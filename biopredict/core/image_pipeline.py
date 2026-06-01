"""Orquestrador da modalidade de triagem por imagem (Estágio 0).

Análogo fino ao GenomicPipeline: recebe uma observação de Gram, aplica a regra
de triagem e empacota um TriageResult com os disclaimers de imagem. Python
puro (não importa Biopython) — roda no host.
"""

from __future__ import annotations

from biopredict.core.config import IMAGE_DISCLAIMER, NEXT_STEP_REQUIRED, Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import GramObservation, TriageResult
from biopredict.stage0_imaging.triage_advisor import TriageAdvisor

_log = get_logger("core.image_pipeline")


class ImagePipeline:
    """Executa a triagem por observação de Gram e devolve um TriageResult."""

    def __init__(self, config: Config | None = None) -> None:
        self.config = config or Config()
        self.advisor = TriageAdvisor(self.config)

    def triage(
        self,
        observation: GramObservation,
        extra_warnings: list[str] | None = None,
    ) -> TriageResult:
        """Triagem a partir da observação. `extra_warnings` traz avisos do anexo."""
        warnings: list[str] = list(extra_warnings or [])
        _log.info("triagem por Gram=%s", observation.gram.value)

        triage_call, guidance = self.advisor.advise(observation)
        warnings.extend(self.advisor.warnings)

        return TriageResult(
            triage=triage_call,
            empirical_guidance=guidance,
            coherence=[],
            warnings=warnings,
            disclaimer=IMAGE_DISCLAIMER,
            next_step_required=NEXT_STEP_REQUIRED,
            clinical_use_prohibited=True,
        )
