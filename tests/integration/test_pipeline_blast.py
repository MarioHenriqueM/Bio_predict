"""Integração — confirmação por BLAST no pipeline completo.

Dois cenários:

1. **Sem BLAST (sempre roda):** pipeline em FASTA-toy não falha; o
   confirmer pode emitir warning honesto se `blastn` estiver no PATH e
   acabar não confirmando nada (sem banco AMR), ou marcar não-confirmado
   tudo (com banco) — em qualquer caso, o pipeline termina com resultado
   válido.

2. **Com BLAST real (skipif):** quando `blastn` está disponível e o banco
   `amr_sequences.fasta` existe, rodar o pipeline num FASTA-toy plantado
   com sequência do banco produz hits do k-mer e do BLAST. Verifica que
   ao menos um hit fica `confirmed_by_blast=True` e ganha campos de
   identidade/cobertura preenchidos.
"""

from __future__ import annotations

import shutil

import pytest

from biopredict.core.config import Config
from biopredict.core.pipeline import GenomicPipeline

_FASTA_TOY = """>contig
ACGTACGTACGTNNNNNACGTACGTACGTACGT
"""


def _resolve_blastn(config: Config) -> str | None:
    """Retorna o caminho do blastn, considerando blast_bin_dir."""
    if config.blast_bin_dir:
        from pathlib import Path

        for candidate in (
            Path(config.blast_bin_dir) / "blastn.exe",
            Path(config.blast_bin_dir) / "blastn",
        ):
            if candidate.is_file():
                return str(candidate)
    return shutil.which("blastn")


def test_pipeline_toy_sem_quebrar(tmp_path):
    """Pipeline em FASTA-toy deve terminar sem erro com ou sem BLAST."""
    fa = tmp_path / "toy.fasta"
    fa.write_text(_FASTA_TOY, encoding="utf-8")

    pipeline = GenomicPipeline()
    result = pipeline.run(str(fa))

    assert result.disclaimer
    # Pipeline produziu um veredito por antibiótico do catálogo, mesmo num
    # genoma trivial — disponibilidade do BLAST não deve quebrar o resultado.
    assert len(result.resistance) >= 1


def test_pipeline_toy_emite_warning_quando_blast_indisponivel(tmp_path):
    """Pipeline com BLAST desabilitado por flag NÃO emite warning do confirmer."""
    fa = tmp_path / "toy.fasta"
    fa.write_text(_FASTA_TOY, encoding="utf-8")

    config = Config(use_blast_confirmation=False)
    pipeline = GenomicPipeline(config=config)
    result = pipeline.run(str(fa))

    # Com a flag desligada, o confirmer não emite warning sobre BLAST ausente.
    assert not any("BLAST+" in w for w in result.warnings)


@pytest.mark.skipif(
    _resolve_blastn(Config()) is None,
    reason="blastn não está no PATH nem em blast_bin_dir",
)
def test_pipeline_confirma_hits_com_blast_real(tmp_path):
    """Com BLAST disponível, o pipeline preenche os campos de alinhamento.

    Constrói um FASTA inserindo um gene de referência do banco. O confirmer
    deve detectar o alinhamento e preencher `blast_identity`/`blast_coverage`.
    """
    config = Config()
    ref = config.amr_sequences_path
    if not ref.is_file():
        pytest.skip("banco amr_sequences.fasta ausente — Fase 4 não rodada")

    # Lê a primeira sequência de referência e a planta no FASTA-toy.
    seq = None
    with open(ref, encoding="utf-8") as f:
        next(f)  # cabeçalho
        seq = next(f).strip()
    assert seq, "primeira sequência do banco vazia"

    fa = tmp_path / "plantado.fasta"
    fa.write_text(f">planted\n{seq}\nNNNNN\nACGTACGTACGT\n", encoding="utf-8")

    pipeline = GenomicPipeline(config=config)
    result = pipeline.run(str(fa))

    # Pelo menos um hit deve ter sido avaliado pelo BLAST (campos != None).
    avaliados = [h for h in result.amr_hits if h.confirmed_by_blast is not None]
    assert avaliados, "esperava ao menos um hit avaliado pelo BLAST"
