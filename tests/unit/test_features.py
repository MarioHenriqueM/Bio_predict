"""Extração de features do Estágio 1 — separador 'N' entre contigs."""

import pytest

from biopredict.domain.models import GenomeInput
from biopredict.genomics.kmers import all_canonical_kmers
from biopredict.stage1_species.features import genome_to_feature_vector


def test_dimensao_igual_ao_vocabulario():
    vocab = all_canonical_kmers(3)
    g = GenomeInput("g.fasta", 1, 8, ["ACGTACGT"])
    assert len(genome_to_feature_vector(g, 3, vocab)) == len(vocab)


def test_soma_normalizada_aproxima_um():
    vocab = all_canonical_kmers(4)
    g = GenomeInput("g.fasta", 1, 16, ["ACGTTGCAGGATCCAA"])
    assert sum(genome_to_feature_vector(g, 4, vocab)) == pytest.approx(1.0)


def test_separador_n_evita_kmer_atravessando_contigs():
    # Dois contigs unidos por 'N' — k-mer ACGT atravessando a fronteira teria
    # a forma 'TACG'/'ACGA' contendo 'N' e seria descartado pelo Counter.
    vocab = all_canonical_kmers(4)
    g_juntos = GenomeInput("g.fasta", 2, 16, ["ACGTACGT", "ACGTACGT"])
    g_solo = GenomeInput("g.fasta", 1, 8, ["ACGTACGT"])
    # Ambos têm a mesma composição efetiva (contigs idênticos) -> mesmo vetor
    # normalizado. Se um k-mer atravessasse a fronteira, contaria a mais.
    assert genome_to_feature_vector(g_juntos, 4, vocab) == genome_to_feature_vector(
        g_solo, 4, vocab
    )
