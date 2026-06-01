"""Regra do Estágio 3b — gene→antibiótico + mutação→antibiótico, sem ML."""

import pytest

from biopredict.core.config import Config
from biopredict.domain.models import (
    AMRGeneHit,
    ChromosomalMutation,
    Phenotype,
)
from biopredict.stage3_resistance.predictor import ResistancePredictor


@pytest.fixture
def predictor():
    return ResistancePredictor(Config())


def _calls(predictor, hits, mutations=None, species=None):
    muts = mutations or []
    return {c.antibiotic: c for c in predictor.predict(hits, muts, species)}


def test_catalogo_de_oito_antibioticos(predictor):
    assert len(predictor.antibiotics) == 8


def test_sem_hits_todos_sensiveis(predictor):
    calls = _calls(predictor, [])
    assert {c.phenotype for c in calls.values()} == {Phenotype.SUSCEPTIBLE}
    assert all(c.probability == 0.0 for c in calls.values())
    assert all(c.supporting_genes == [] for c in calls.values())
    assert all(c.supporting_mutations == [] for c in calls.values())


def test_gene_afetando_antibiotico_da_resistente(predictor):
    hit = AMRGeneHit("blaTEM", 0.95, ["Ampicilina"])
    call = _calls(predictor, [hit])["Ampicilina"]
    assert call.phenotype is Phenotype.RESISTANT
    assert call.probability == pytest.approx(0.95)
    assert call.supporting_genes == ["blaTEM"]


def test_gene_nao_afeta_outros_antibioticos(predictor):
    # blaTEM afeta só Ampicilina e Amoxicilina-clavulanato.
    hit = AMRGeneHit("blaTEM", 0.95, ["Ampicilina", "Amoxicilina-clavulanato"])
    calls = _calls(predictor, [hit])
    assert calls["Meropenem"].phenotype is Phenotype.SUSCEPTIBLE
    assert calls["Gentamicina"].phenotype is Phenotype.SUSCEPTIBLE


def test_dois_genes_no_mesmo_antibiotico_usa_o_melhor_containment(predictor):
    hits = [
        AMRGeneHit("blaCTX-M", 0.82, ["Ceftriaxona", "Ampicilina"]),
        AMRGeneHit("blaKPC", 0.97, ["Meropenem", "Ceftriaxona"]),
    ]
    call = _calls(predictor, hits)["Ceftriaxona"]
    assert call.probability == pytest.approx(0.97)
    assert set(call.supporting_genes) == {"blaCTX-M", "blaKPC"}


def test_species_none_nao_quebra(predictor):
    # Parâmetro `species` está no contrato mas ainda não é usado.
    calls = predictor.predict([], [], None)
    assert len(calls) == 8


def test_mutacao_confere_resistencia_sem_gene(predictor):
    """Estágio 3c — mutação cromossômica como única fonte de evidência."""
    mutation = ChromosomalMutation(
        gene="gyrA",
        species="Escherichia coli",
        change="S83L",
        codon_position=83,
        ref_aa="S",
        mut_aa="L",
        affects=["Ciprofloxacino"],
        evidence_score=0.99,
    )
    call = _calls(predictor, [], [mutation])["Ciprofloxacino"]
    assert call.phenotype is Phenotype.RESISTANT
    assert call.probability == pytest.approx(0.99)
    assert call.supporting_genes == []
    assert call.supporting_mutations == ["gyrA:S83L"]


def test_gene_e_mutacao_juntos_pegam_o_maior(predictor):
    """Quando há evidência por gene E mutação, usa o maior probability."""
    hit = AMRGeneHit("qnrS", 0.85, ["Ciprofloxacino"])
    mutation = ChromosomalMutation(
        gene="parC",
        species="Escherichia coli",
        change="S80I",
        codon_position=80,
        ref_aa="S",
        mut_aa="I",
        affects=["Ciprofloxacino"],
        evidence_score=0.97,
    )
    call = _calls(predictor, [hit], [mutation])["Ciprofloxacino"]
    assert call.phenotype is Phenotype.RESISTANT
    assert call.probability == pytest.approx(0.97)  # max(0.85, 0.97)
    assert call.supporting_genes == ["qnrS"]
    assert call.supporting_mutations == ["parC:S80I"]


def test_mutacao_nao_afeta_outros_antibioticos(predictor):
    mutation = ChromosomalMutation(
        gene="gyrA",
        species="Escherichia coli",
        change="S83L",
        codon_position=83,
        ref_aa="S",
        mut_aa="L",
        affects=["Ciprofloxacino"],
        evidence_score=0.99,
    )
    calls = _calls(predictor, [], [mutation])
    assert calls["Meropenem"].phenotype is Phenotype.SUSCEPTIBLE
    assert calls["Ampicilina"].phenotype is Phenotype.SUSCEPTIBLE
