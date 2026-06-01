"""Teste de integração do Estágio 3 — detecção de genes AMR.

Depende do banco de referência (`data/reference/amr_sequences.fasta`); se ele
não tiver sido baixado, os testes são pulados.
"""

import random

import pytest
from Bio import SeqIO

from biopredict.core.config import Config
from biopredict.domain.models import GenomeInput
from biopredict.stage3_resistance.amr_detector import AMRGeneDetector

_HAS_DB = Config().amr_sequences_path.is_file()
pytestmark = pytest.mark.skipif(
    not _HAS_DB,
    reason="data/reference/amr_sequences.fasta ausente — rode o downloader",
)


@pytest.fixture(scope="module")
def detector():
    return AMRGeneDetector(Config())


def _random_dna(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def _first_reference() -> tuple[str, str]:
    """Devolve (família, sequência) da primeira sequência de referência."""
    record = next(SeqIO.parse(str(Config().amr_sequences_path), "fasta"))
    return record.id.split("|")[0], str(record.seq).upper()


def test_detecta_gene_plantado(detector):
    # Genoma sintético: DNA aleatório com uma sequência de gene AMR embutida.
    family, gene_seq = _first_reference()
    genome_seq = _random_dna(5000, 1) + gene_seq + _random_dna(5000, 2)
    genome = GenomeInput("plantado.fasta", 1, len(genome_seq), [genome_seq])

    familias = {hit.gene_family for hit in detector.detect(genome)}
    assert family in familias


def test_gene_plantado_tem_containment_alto(detector):
    family, gene_seq = _first_reference()
    genome_seq = _random_dna(3000, 7) + gene_seq + _random_dna(3000, 8)
    genome = GenomeInput("plantado.fasta", 1, len(genome_seq), [genome_seq])

    hit = next(h for h in detector.detect(genome) if h.gene_family == family)
    assert hit.containment >= 0.99  # gene inteiro presente -> containment ~1.0


def test_nao_detecta_em_genoma_aleatorio(detector):
    genome_seq = _random_dna(20000, 99)
    genome = GenomeInput("aleatorio.fasta", 1, len(genome_seq), [genome_seq])

    assert detector.detect(genome) == []
