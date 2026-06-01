"""Smoke test do estágio 3c — detecção real de mutação cromossômica via BLAST.

Não usa o `chromosomal_genes.fasta` real do projeto (que depende de
download via Bio.Entrez). Em vez disso, constrói tudo em runtime: um
"gene de referência" sintético com Serina na posição catalogada, um
"genoma" idêntico mas com Leucina no mesmo ponto, e um catálogo YAML
inline. Valida que o detector identifica a mutação ponta-a-ponta com
o `blastn` real.

`skipif` quando o BLAST+ não está disponível.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest
import yaml

from biopredict.core.config import Config
from biopredict.domain.models import GenomeInput
from biopredict.stage3_resistance.mutation_detector import (
    ChromosomalMutationDetector,
)


def _blast_available(config: Config) -> bool:
    """Localiza blastn conforme a mesma lógica do detector."""
    if config.blast_bin_dir:
        base = Path(config.blast_bin_dir)
        if not base.is_absolute():
            base = config.project_root / base
        for candidate in (base / "blastn.exe", base / "blastn"):
            if candidate.is_file():
                return True
    return shutil.which("blastn") is not None


pytestmark = pytest.mark.skipif(
    not _blast_available(Config()),
    reason="blastn não disponível para smoke test",
)


# Sequência sintética com diversidade real (sem repetições — BLAST filtra
# baixa complexidade via DUST). Códon 83 forçado para o AA pedido (nt 247-249).
def _build_reference(codon_aa: str = "S") -> str:
    """Constrói uma sequência sintética com um códon escolhido na posição 83."""
    import random

    aa_to_codon = {"S": "AGC", "L": "TTA", "D": "GAC", "N": "AAT"}
    codon = aa_to_codon[codon_aa]
    # Determinístico via seed; gera 600 nt aleatórios sobre {A,C,G,T}.
    rng = random.Random(42)
    bases = "ACGT"
    seq = [rng.choice(bases) for _ in range(600)]
    # Sobrescreve códon 83 (nt 247-249, 1-based; 246-248 em 0-based).
    seq[246:249] = list(codon)
    return "".join(seq)


def _build_genome_with_mutation(reference: str, mut_codon: str) -> str:
    """Constrói o 'genoma': mesma sequência da referência mas com mutação no códon 83."""
    return reference[:246] + mut_codon + reference[249:]


def _write_inputs(tmp_path: Path) -> tuple[Path, Path]:
    """Cria arquivos `ref.fasta` e `catalog.yaml` em `tmp_path`. Retorna (ref, catalog)."""
    ref_path = tmp_path / "ref.fasta"
    ref_seq = _build_reference("S")  # wildtype
    ref_path.write_text(
        f">gyrA|Escherichia_coli|synthetic\n{ref_seq}\n", encoding="utf-8"
    )

    catalog = {
        "mutations": {
            "Escherichia coli": {
                "gyrA": {
                    "S83L": {
                        "codon_position": 83,
                        "ref_aa": "S",
                        "mut_aa": "L",
                        "affects": ["Ciprofloxacino"],
                    }
                }
            }
        }
    }
    catalog_path = tmp_path / "catalog.yaml"
    catalog_path.write_text(yaml.safe_dump(catalog), encoding="utf-8")
    return ref_path, catalog_path


def _config_pointing_at(tmp_path: Path, ref: Path, catalog: Path) -> Config:
    """Monkey-patcha um Config para apontar para os arquivos temporários."""
    config = Config()

    # Como Config é frozen, criamos via subclass leve com property override.
    class _TestConfig(Config):
        @property
        def chromosomal_genes_path(self):
            return ref

        @property
        def chromosomal_mutations_path(self):
            return catalog

    # Mantém os outros campos do Config original (incluindo blast_bin_dir).
    return _TestConfig(
        use_blast_confirmation=config.use_blast_confirmation,
        blast_bin_dir=config.blast_bin_dir,
    )


def test_detecta_mutacao_plantada(tmp_path):
    ref_path, catalog_path = _write_inputs(tmp_path)
    config = _config_pointing_at(tmp_path, ref_path, catalog_path)
    detector = ChromosomalMutationDetector(config)
    assert detector.is_available() if hasattr(detector, "is_available") else True

    reference_seq = _build_reference("S")
    mutant_seq = _build_genome_with_mutation(reference_seq, "TTA")  # TTA = L
    genome = GenomeInput(
        source_path="memoria",
        n_contigs=1,
        total_length=len(mutant_seq),
        sequences=[mutant_seq],
    )

    mutations = detector.detect(genome, "Escherichia coli")

    assert mutations, f"esperava mutação detectada, warnings: {detector.warnings}"
    found = mutations[0]
    assert found.gene == "gyrA"
    assert found.change == "S83L"
    assert found.mut_aa == "L"
    assert found.codon_position == 83
    assert "Ciprofloxacino" in found.affects
    assert 0.9 < found.evidence_score <= 1.0


def test_wildtype_nao_detecta_mutacao(tmp_path):
    ref_path, catalog_path = _write_inputs(tmp_path)
    config = _config_pointing_at(tmp_path, ref_path, catalog_path)
    detector = ChromosomalMutationDetector(config)

    reference_seq = _build_reference("S")
    # Genoma idêntico à referência (wildtype, sem mutação)
    genome = GenomeInput(
        source_path="memoria",
        n_contigs=1,
        total_length=len(reference_seq),
        sequences=[reference_seq],
    )

    mutations = detector.detect(genome, "Escherichia coli")
    assert mutations == []


def test_genoma_sem_o_gene_nao_quebra(tmp_path):
    ref_path, catalog_path = _write_inputs(tmp_path)
    config = _config_pointing_at(tmp_path, ref_path, catalog_path)
    detector = ChromosomalMutationDetector(config)

    # Genoma com sequência completamente diferente do gene de referência
    genome = GenomeInput(
        source_path="memoria",
        n_contigs=1,
        total_length=400,
        sequences=["AAAA" * 100],
    )

    mutations = detector.detect(genome, "Escherichia coli")
    # Sem alinhamento bom o suficiente → nenhuma mutação, sem warning de erro
    assert mutations == []
