"""Testes do Estágio 2 — resolução de morfologia e Gram."""

import pytest

from biopredict.core.config import Config
from biopredict.domain.models import GramStain, Morphology
from biopredict.stage2_morphology.resolver import MorphologyResolver


@pytest.fixture
def resolver():
    return MorphologyResolver(Config())


CASOS = [
    ("Escherichia coli", Morphology.BACILLUS, GramStain.NEGATIVE),
    ("Klebsiella pneumoniae", Morphology.BACILLUS, GramStain.NEGATIVE),
    ("Staphylococcus aureus", Morphology.COCCUS, GramStain.POSITIVE),
    ("Pseudomonas aeruginosa", Morphology.BACILLUS, GramStain.NEGATIVE),
    ("Acinetobacter baumannii", Morphology.COCCOBACILLUS, GramStain.NEGATIVE),
    ("Salmonella enterica", Morphology.BACILLUS, GramStain.NEGATIVE),
]


@pytest.mark.parametrize("especie,morfologia,gram", CASOS)
def test_resolve_as_seis_especies(resolver, especie, morfologia, gram):
    call = resolver.resolve(especie)
    assert call.morphology is morfologia
    assert call.gram is gram
    assert resolver.warnings == []


def test_especie_none_da_unknown_com_aviso(resolver):
    call = resolver.resolve(None)
    assert call.morphology is Morphology.UNKNOWN
    assert call.gram is GramStain.UNKNOWN
    assert resolver.warnings


def test_especie_fora_da_tabela_da_unknown_com_aviso(resolver):
    call = resolver.resolve("Bacterium inexistente")
    assert call.morphology is Morphology.UNKNOWN
    assert call.gram is GramStain.UNKNOWN
    assert resolver.warnings
