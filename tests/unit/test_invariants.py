"""Invariantes de honestidade da modalidade imagem (garantias de CÓDIGO).

Estes testes falham se um refactor reintroduzir a possibilidade de a triagem
por imagem emitir veredito de resistência (Phenotype) ou colapsar o grupo
Gram-negativo numa única espécie.
"""

import dataclasses

import pytest

from biopredict.domain import models
from biopredict.domain.models import Arrangement, GramStain, GramTriageCall, Morphology

_IMAGE_TYPES = [
    models.ImageAttachment,
    models.GramObservation,
    models.GramTriageCall,
    models.EmpiricalGuidance,
    models.CoherenceNote,
    models.TriageResult,
]


def test_nenhum_tipo_de_imagem_referencia_phenotype():
    for tp in _IMAGE_TYPES:
        for f in dataclasses.fields(tp):
            assert "Phenotype" not in str(f.type), f"{tp.__name__}.{f.name}"


def test_triagem_gn_nunca_uma_unica_especie():
    with pytest.raises(ValueError):
        GramTriageCall(
            gram=GramStain.NEGATIVE,
            morphology=Morphology.BACILLUS,
            arrangement=Arrangement.UNKNOWN,
            compatible_species=["uma só"],
            confidence=0.9,
            source="x",
        )
