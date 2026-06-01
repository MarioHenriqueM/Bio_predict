"""Primitivas de k-mer — extração e canonicalização.

Um k-mer é uma subsequência de comprimento `k`. Como um FASTA traz apenas uma
das duas fitas do DNA, todo k-mer é reduzido à sua forma **canônica**: o menor,
em ordem lexicográfica, entre o k-mer e seu reverso-complemento. Sem essa
canonicalização o vetor de features fica instável conforme a fita sequenciada
— é a causa nº 1 de bug silencioso nesta abordagem.

K-mers que contêm bases ambíguas (N) ou qualquer caractere fora de {A,C,G,T}
são descartados: não carregam informação de composição confiável.

Esta é a camada mais reusada (estágios 1 e 3) e a mais testável do pacote.
"""

from __future__ import annotations

import itertools
from collections import Counter

_DNA_BASES = frozenset("ACGT")
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(seq: str) -> str:
    """Reverso-complemento de uma sequência de DNA (maiúsculas, alfabeto ACGTN).

    Exemplo: ``reverse_complement("AACG") == "CGTT"``.
    """
    return seq.translate(_COMPLEMENT)[::-1]


def canonical_kmer(kmer: str) -> str:
    """Forma canônica de um k-mer: o menor entre ele e seu reverso-complemento.

    Garante que um k-mer e seu reverso-complemento sejam contados como o mesmo.
    """
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def kmer_counts(seq: str, k: int) -> Counter:
    """Conta a frequência de cada k-mer canônico em `seq`.

    Conta primeiro os k-mers crus (laço consumido pelo `Counter`, em C) e só
    então canonicaliza, agregando — assim `canonical_kmer` roda uma vez por
    k-mer distinto (no máximo 4^k), não uma vez por posição do genoma.
    Decisivo para extrair features de genomas de milhões de bases.
    """
    if k < 1:
        raise ValueError(f"k deve ser >= 1, recebido {k}")
    raw = Counter(seq[i : i + k] for i in range(len(seq) - k + 1))
    canonical: Counter = Counter()
    for kmer, count in raw.items():
        if _DNA_BASES.issuperset(kmer):
            canonical[canonical_kmer(kmer)] += count
    return canonical


def kmer_set(seq: str, k: int) -> set[str]:
    """Conjunto de k-mers canônicos presentes em `seq` (base do containment)."""
    if k < 1:
        raise ValueError(f"k deve ser >= 1, recebido {k}")
    raw = {seq[i : i + k] for i in range(len(seq) - k + 1)}
    return {canonical_kmer(km) for km in raw if _DNA_BASES.issuperset(km)}


def all_canonical_kmers(k: int) -> list[str]:
    """Vocabulário ordenado de todos os k-mers canônicos possíveis para `k`.

    Serve como vocabulário fixo, garantindo ordem estável das features entre
    treino e predição.
    """
    if k < 1:
        raise ValueError(f"k deve ser >= 1, recebido {k}")
    canon = {canonical_kmer("".join(t)) for t in itertools.product("ACGT", repeat=k)}
    return sorted(canon)


def kmer_frequency_vector(seq: str, k: int, vocabulary: list[str]) -> list[float]:
    """Vetor de frequência relativa dos k-mers de `seq`, na ordem de `vocabulary`.

    Normaliza pela contagem total de k-mers válidos — assim genomas de tamanhos
    diferentes ficam comparáveis (o modelo aprende composição, não tamanho).
    Se `vocabulary` cobre todos os k-mers da sequência, a soma do vetor é 1.0.
    """
    counts = kmer_counts(seq, k)
    total = sum(counts.values())
    if total == 0:
        return [0.0] * len(vocabulary)
    return [counts.get(kmer, 0) / total for kmer in vocabulary]
