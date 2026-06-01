"""Teste de integração — pipeline ponta-a-ponta nos FASTA-toy.

Os FASTA-toy são curtos (para teste rápido); o pipeline deve percorrer os três
estágios e devolver um PipelineResult bem-formado, sem exceção. Sendo curtos,
o estágio 1 honestamente os reporta como espécie não identificada.
"""

from biopredict.core.config import Config
from biopredict.core.pipeline import GenomicPipeline
from biopredict.domain.models import (
    MorphologyCall,
    PipelineResult,
    ResistanceCall,
    SpeciesCall,
)


def _sample(nome: str) -> str:
    return str(Config().samples_dir / nome)


def test_pipeline_roda_ponta_a_ponta():
    result = GenomicPipeline().run(_sample("toy_single_contig.fasta"))

    assert isinstance(result, PipelineResult)
    assert result.genome.n_contigs == 1
    assert result.disclaimer  # disclaimer não-vazio
    assert isinstance(result.species, SpeciesCall)  # estágio 1
    assert isinstance(result.morphology, MorphologyCall)  # estágio 2
    assert isinstance(result.amr_hits, list)  # estágio 3a
    assert len(result.resistance) == 8  # estágio 3b
    assert all(isinstance(r, ResistanceCall) for r in result.resistance)


def test_pipeline_multi_contig():
    result = GenomicPipeline().run(_sample("toy_multi_contig.fasta"))
    assert result.genome.n_contigs == 3
