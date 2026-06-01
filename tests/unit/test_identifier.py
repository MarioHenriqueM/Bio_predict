"""Caminhos do Estágio 1 — sem modelo, genoma curto, modelo mockado."""

import numpy as np
import pytest

from biopredict.core.config import Config
from biopredict.domain.models import GenomeInput
from biopredict.genomics.kmers import all_canonical_kmers
from biopredict.stage1_species.identifier import SpeciesIdentifier


class _FakeModel:
    """Classificador falso — interface mínima usada pelo identificador."""

    def __init__(self, classes, probs):
        self.classes_ = np.asarray(classes)
        self._probs = np.asarray(probs)

    def predict_proba(self, X):
        return np.asarray([self._probs] * len(X))


def _genome(length: int) -> GenomeInput:
    seq = ("ACGT" * (length // 4 + 1))[:length]
    return GenomeInput("g.fasta", 1, len(seq), [seq])


def test_sem_modelo_devolve_none_e_avisa():
    identifier = SpeciesIdentifier(Config())
    # Garante o estado "sem modelo" mesmo se um .pkl existir no projeto.
    identifier.model = None
    identifier._vocabulary = None

    call = identifier.identify(_genome(1_000_000))

    assert call.species is None
    assert call.confidence == 0.0
    assert call.is_confident is False
    assert any("não treinado" in w for w in identifier.warnings)


def test_genoma_curto_recusa_sem_rodar_modelo():
    config = Config()
    identifier = SpeciesIdentifier(config)
    identifier.model = _FakeModel(["E. coli"], [1.0])
    identifier._vocabulary = all_canonical_kmers(config.kmer_size_species)

    short = _genome(config.min_genome_length - 1)
    call = identifier.identify(short)

    assert call.species is None
    assert call.confidence == 0.0
    assert any("curto" in w for w in identifier.warnings)


def test_acima_do_limiar_identifica_com_confianca():
    config = Config()
    identifier = SpeciesIdentifier(config)
    identifier.model = _FakeModel(
        ["Escherichia coli", "Klebsiella pneumoniae"], [0.98, 0.02]
    )
    identifier._vocabulary = all_canonical_kmers(config.kmer_size_species)
    identifier.threshold = 0.70

    call = identifier.identify(_genome(config.min_genome_length + 100))

    assert call.species == "Escherichia coli"
    assert call.confidence == pytest.approx(0.98)
    assert call.is_confident is True
    assert identifier.warnings == []


def test_abaixo_do_limiar_rejeita_com_aviso():
    config = Config()
    identifier = SpeciesIdentifier(config)
    identifier.model = _FakeModel(
        ["Escherichia coli", "Klebsiella pneumoniae"], [0.55, 0.45]
    )
    identifier._vocabulary = all_canonical_kmers(config.kmer_size_species)
    identifier.threshold = 0.70

    call = identifier.identify(_genome(config.min_genome_length + 100))

    assert call.species is None
    assert call.confidence == pytest.approx(0.55)
    assert call.is_confident is False
    assert any("abaixo do limiar" in w for w in identifier.warnings)
