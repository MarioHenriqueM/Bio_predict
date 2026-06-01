"""Leitura e validação de arquivos FASTA de nucleotídeos.

Converte um FASTA (genoma montado = um ou mais contigs) num `GenomeInput`
validado. Rejeita explicitamente FASTA de proteína — o pipeline inteiro
pressupõe nucleotídeos.
"""

from __future__ import annotations

import os

from Bio import SeqIO

from biopredict.domain.models import GenomeInput

_VALID_BASES = frozenset("ACGTN")


class FastaError(ValueError):
    """Erro de leitura ou validação de um arquivo FASTA."""


def load_genome(path: str) -> GenomeInput:
    """Carrega e valida um FASTA de nucleotídeos como `GenomeInput`.

    Levanta `FastaError` se o arquivo não existe, está vazio, ou contém
    caracteres fora do alfabeto {A, C, G, T, N} (ex.: FASTA de proteína).
    Sequências são normalizadas para maiúsculas.
    """
    if not os.path.isfile(path):
        raise FastaError(f"arquivo FASTA não encontrado: {path}")

    sequences: list[str] = []
    for record in SeqIO.parse(path, "fasta"):
        seq = str(record.seq).upper()
        if not seq:
            continue
        invalid = set(seq) - _VALID_BASES
        if invalid:
            raise FastaError(
                f"contig '{record.id}' contém caracteres fora de ACGTN: "
                f"{sorted(invalid)}. A entrada deve ser FASTA de nucleotídeos, "
                f"não de proteína."
            )
        sequences.append(seq)

    if not sequences:
        raise FastaError(
            f"nenhuma sequência válida em {path} — arquivo vazio ou mal-formado"
        )

    total_length = sum(len(s) for s in sequences)
    return GenomeInput(
        source_path=path,
        n_contigs=len(sequences),
        total_length=total_length,
        sequences=sequences,
    )
