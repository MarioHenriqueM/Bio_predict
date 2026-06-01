"""Estágio 1 — extração de features de um genoma.

Converte um genoma na sua assinatura de k-mers: o vetor de frequência
relativa de k-mers canônicos. É a representação que o classificador de
espécie consome. A lógica é pura e já fica funcional na Fundação.
"""

from __future__ import annotations

from biopredict.domain.models import GenomeInput
from biopredict.genomics.kmers import kmer_frequency_vector


def genome_to_feature_vector(
    genome: GenomeInput, k: int, vocabulary: list[str]
) -> list[float]:
    """Vetor de frequência de k-mers do genoma inteiro (todos os contigs).

    Os contigs são unidos por um 'N' separador: como k-mers com base ambígua
    são descartados, nenhum k-mer atravessa a fronteira entre dois contigs.
    """
    joined = "N".join(genome.sequences)
    return kmer_frequency_vector(joined, k, vocabulary)
