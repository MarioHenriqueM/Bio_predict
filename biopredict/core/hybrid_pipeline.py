"""Orquestrador híbrido — genoma e/ou triagem por imagem, com cross-check.

Três modos:
  - só FASTA            -> PipelineResult (caminho genômico atual, intacto).
  - só observação Gram  -> TriageResult (modalidade de triagem isolada).
  - FASTA + observação  -> PipelineResult com `triage_result` preenchido e notas
                           de coerência comparando APENAS Gram/morfologia.

A coerência nunca cruza a resistência genômica com a orientação empírica; o
valor do genoma é a morfologia ESPERADA por lookup da espécie (não observação),
e a concordância no grupo Gram-negativo tem poder confirmatório nulo. O import
do GenomicPipeline (que puxa Biopython) é tardio — assim o modo só-imagem roda
mesmo onde o Biopython está bloqueado.
"""

from __future__ import annotations

from dataclasses import replace

from biopredict.core.config import Config
from biopredict.core.image_pipeline import ImagePipeline
from biopredict.core.logger import get_logger
from biopredict.domain.models import (
    CoherenceNote,
    GramObservation,
    GramStain,
    PipelineResult,
    TriageResult,
)

_log = get_logger("core.hybrid_pipeline")


class HybridPipeline:
    """Combina o pipeline genômico e a triagem por imagem conforme o input."""

    def __init__(self, config: Config | None = None) -> None:
        self.config = config or Config()

    def run(
        self,
        fasta_path: str | None,
        observation: GramObservation | None,
        image_warnings: list[str] | None = None,
    ) -> PipelineResult | TriageResult:
        """Roda os modos genômico/imagem/híbrido conforme o que foi fornecido."""
        if fasta_path is None and observation is None:
            raise ValueError("forneça ao menos um FASTA ou uma observação de Gram")

        triage_result: TriageResult | None = None
        if observation is not None:
            triage_result = ImagePipeline(self.config).triage(
                observation, extra_warnings=image_warnings
            )

        # Modo só-imagem: devolve o TriageResult direto (sem tocar no Biopython).
        if fasta_path is None:
            return triage_result  # type: ignore[return-value]

        # Import tardio: só aqui dependemos do caminho genômico (Biopython).
        from biopredict.core.pipeline import GenomicPipeline

        result = GenomicPipeline(self.config).run(fasta_path)

        if triage_result is None:
            return result  # só genoma

        coherence = self._coherence(result, triage_result)
        triage_with_coherence = replace(triage_result, coherence=coherence)
        return replace(result, triage_result=triage_with_coherence)

    @staticmethod
    def _coherence(
        result: PipelineResult, triage_result: TriageResult
    ) -> list[CoherenceNote]:
        """Compara SÓ Gram e morfologia: genoma (esperado por lookup) vs imagem."""
        tri = triage_result.triage
        genome = result.morphology  # MorphologyCall do Estágio 2 (lookup da espécie)

        if genome.gram is GramStain.UNKNOWN or tri.gram is GramStain.UNKNOWN:
            return [
                CoherenceNote(
                    dimension="Gram",
                    genome_expected=genome.gram.value,
                    image_observed=tri.gram.value,
                    agree=False,
                    note=(
                        "Coerência indisponível: espécie não identificada pelo "
                        "genoma e/ou triagem não realizada."
                    ),
                )
            ]

        gram_note = ""
        if tri.gram is GramStain.NEGATIVE:
            gram_note = (
                "Concordância em Gram-negativo NÃO distingue espécie "
                "(grupo indistinguível por Gram)."
            )
        lookup = " (esperado por lookup da espécie, não observação)"
        return [
            CoherenceNote(
                dimension="Gram",
                genome_expected=genome.gram.value + lookup,
                image_observed=tri.gram.value,
                agree=genome.gram is tri.gram,
                note=gram_note,
            ),
            CoherenceNote(
                dimension="morfologia",
                genome_expected=genome.morphology.value + lookup,
                image_observed=tri.morphology.value,
                agree=genome.morphology is tri.morphology,
                note="",
            ),
        ]
