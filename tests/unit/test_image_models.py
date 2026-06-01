"""Validação das dataclasses da modalidade de triagem por imagem (Estágio 0)."""

import dataclasses

import pytest

from biopredict.domain.models import (
    Arrangement,
    EmpiricalGuidance,
    GramStain,
    GramTriageCall,
    ImageAttachment,
    Morphology,
)


def test_triage_gram_negativa_exige_multi_especie():
    # Invariante de honestidade: GN é indistinguível por Gram -> nunca 1 espécie.
    with pytest.raises(ValueError):
        GramTriageCall(
            gram=GramStain.NEGATIVE,
            morphology=Morphology.BACILLUS,
            arrangement=Arrangement.UNKNOWN,
            compatible_species=["Escherichia coli"],
            confidence=1.0,
            source="x",
        )


def test_triage_gram_negativa_ok_com_multi():
    call = GramTriageCall(
        gram=GramStain.NEGATIVE,
        morphology=Morphology.BACILLUS,
        arrangement=Arrangement.UNKNOWN,
        compatible_species=["E. coli", "K. pneumoniae"],
        confidence=1.0,
        source="x",
    )
    assert len(call.compatible_species) == 2


def test_triage_gram_positiva_uma_especie_ok():
    call = GramTriageCall(
        gram=GramStain.POSITIVE,
        morphology=Morphology.COCCUS,
        arrangement=Arrangement.CLUSTER,
        compatible_species=["Staphylococcus aureus"],
        confidence=1.0,
        source="x",
    )
    assert call.compatible_species == ["Staphylococcus aureus"]


def test_triage_confidence_fora_de_intervalo():
    with pytest.raises(ValueError):
        GramTriageCall(
            gram=GramStain.UNKNOWN,
            morphology=Morphology.UNKNOWN,
            arrangement=Arrangement.UNKNOWN,
            compatible_species=[],
            confidence=1.5,
            source="x",
        )


def test_empirical_guidance_sem_campo_phenotype():
    type_strs = {str(f.type) for f in dataclasses.fields(EmpiricalGuidance)}
    assert not any("Phenotype" in t for t in type_strs)
    assert "phenotype" not in {f.name for f in dataclasses.fields(EmpiricalGuidance)}


def test_empirical_guidance_exige_spectrum():
    with pytest.raises(ValueError):
        EmpiricalGuidance(spectrum_class="", rationale="r", source_citation="s")


def test_image_attachment_dimensoes_negativas():
    with pytest.raises(ValueError):
        ImageAttachment(path=None, mime="image/png", width=-1, height=10)


def test_arrangement_valores():
    assert Arrangement.CLUSTER.value == "Cacho"
    assert Arrangement.CHAIN.value == "Cadeia"
