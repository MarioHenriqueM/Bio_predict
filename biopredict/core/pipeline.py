"""Orquestrador do pipeline genômico — costura os três estágios.

Quem lê `GenomicPipeline.run()` vê o fluxo inteiro de uma vez: genoma →
espécie → morfologia/Gram → genes AMR → resistência por antibiótico. Toda a
lógica de domínio vive nos estágios; o orquestrador apenas os encadeia e
agrega os avisos.
"""

from __future__ import annotations

from biopredict.core.config import DISCLAIMER, Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import PipelineResult
from biopredict.genomics.fasta_io import load_genome
from biopredict.stage1_species.identifier import SpeciesIdentifier
from biopredict.stage2_morphology.resolver import MorphologyResolver
from biopredict.stage3_resistance.amr_detector import AMRGeneDetector
from biopredict.stage3_resistance.blast_confirmer import BLASTConfirmer
from biopredict.stage3_resistance.mutation_detector import ChromosomalMutationDetector
from biopredict.stage3_resistance.predictor import ResistancePredictor

_log = get_logger("core.pipeline")


class GenomicPipeline:
    """Executa os 3 estágios em sequência sobre um arquivo FASTA."""

    def __init__(self, config: Config | None = None) -> None:
        self.config = config or Config()
        self.identifier = SpeciesIdentifier(self.config)
        self.resolver = MorphologyResolver(self.config)
        self.detector = AMRGeneDetector(self.config)
        self.confirmer = BLASTConfirmer(self.config)
        self.mutation_detector = ChromosomalMutationDetector(self.config)
        self.predictor = ResistancePredictor(self.config)

    def run(self, fasta_path: str) -> PipelineResult:
        """Roda o pipeline ponta-a-ponta para um FASTA e devolve o resultado."""
        _log.info("carregando genoma: %s", fasta_path)
        genome = load_genome(fasta_path)
        _log.info(
            "genoma carregado: %d contig(s), %d bp",
            genome.n_contigs,
            genome.total_length,
        )

        warnings: list[str] = []

        species = self.identifier.identify(genome)  # Estágio 1
        warnings.extend(self.identifier.warnings)

        morphology = self.resolver.resolve(species.species)  # Estágio 2
        warnings.extend(self.resolver.warnings)

        amr_hits = self.detector.detect(genome)  # Estágio 3a
        warnings.extend(self.detector.warnings)

        amr_hits = self.confirmer.confirm(genome, amr_hits)  # Estágio 3a'
        warnings.extend(self.confirmer.warnings)

        mutations = self.mutation_detector.detect(  # Estágio 3c
            genome, species.species
        )
        warnings.extend(self.mutation_detector.warnings)

        resistance = self.predictor.predict(  # Estágio 3b
            amr_hits, mutations, species.species
        )
        warnings.extend(self.predictor.warnings)

        return PipelineResult(
            genome=genome,
            species=species,
            morphology=morphology,
            amr_hits=amr_hits,
            chromosomal_mutations=mutations,
            resistance=resistance,
            disclaimer=DISCLAIMER,
            warnings=warnings,
        )
