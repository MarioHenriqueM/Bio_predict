"""Validações de __post_init__ dos dataclasses do domínio."""

import pytest

from biopredict.domain.models import (
    AMRGeneHit,
    ChromosomalMutation,
    GenomeInput,
    GramStain,
    Morphology,
    MorphologyCall,
    Phenotype,
    PipelineResult,
    ResistanceCall,
    SpeciesCall,
)


class TestGenomeInput:
    def test_minimo_valido(self):
        g = GenomeInput("g.fasta", 1, 4, ["ACGT"])
        assert g.n_contigs == 1 and g.total_length == 4

    def test_zero_contigs_e_invalido(self):
        with pytest.raises(ValueError, match="contig"):
            GenomeInput("g.fasta", 0, 4, [])

    def test_comprimento_zero_e_invalido(self):
        with pytest.raises(ValueError, match="comprimento"):
            GenomeInput("g.fasta", 1, 0, [""])

    def test_n_contigs_inconsistente_com_sequencias(self):
        with pytest.raises(ValueError, match="não bate"):
            GenomeInput("g.fasta", 2, 4, ["ACGT"])


class TestSpeciesCall:
    def test_confidence_em_zero_um_e_aceita(self):
        assert SpeciesCall(None, 0.0, False).confidence == 0.0
        assert SpeciesCall("E. coli", 1.0, True).confidence == 1.0

    def test_confidence_abaixo_de_zero_falha(self):
        with pytest.raises(ValueError):
            SpeciesCall("X", -0.1, False)

    def test_confidence_acima_de_um_falha(self):
        with pytest.raises(ValueError):
            SpeciesCall("X", 1.5, True)


class TestAMRGeneHit:
    def test_containment_valido(self):
        hit = AMRGeneHit("blaTEM", 0.95, ["Ampicilina"])
        assert hit.containment == 0.95

    def test_containment_negativo_falha(self):
        with pytest.raises(ValueError):
            AMRGeneHit("blaTEM", -0.01, [])

    def test_containment_acima_de_um_falha(self):
        with pytest.raises(ValueError):
            AMRGeneHit("blaTEM", 1.01, [])


class TestResistanceCall:
    def test_resistente_com_evidencia(self):
        call = ResistanceCall("Ampicilina", Phenotype.RESISTANT, 0.95, ["blaTEM"])
        assert call.phenotype is Phenotype.RESISTANT
        assert call.supporting_genes == ["blaTEM"]

    def test_sensivel_sem_evidencia_default(self):
        call = ResistanceCall("Ampicilina", Phenotype.SUSCEPTIBLE, 0.0)
        assert call.supporting_genes == []

    def test_probability_fora_do_intervalo_falha(self):
        with pytest.raises(ValueError):
            ResistanceCall("Ampicilina", Phenotype.RESISTANT, 1.2)


class TestChromosomalMutation:
    def _valid(self, **overrides):
        defaults = dict(
            gene="gyrA",
            species="Escherichia coli",
            change="S83L",
            codon_position=83,
            ref_aa="S",
            mut_aa="L",
            affects=["Ciprofloxacino"],
            evidence_score=0.99,
        )
        defaults.update(overrides)
        return ChromosomalMutation(**defaults)

    def test_minimo_valido(self):
        mut = self._valid()
        assert mut.gene == "gyrA"
        assert mut.change == "S83L"
        assert mut.evidence_score == 0.99

    def test_evidence_score_em_zero_um_e_aceito(self):
        assert self._valid(evidence_score=0.0).evidence_score == 0.0
        assert self._valid(evidence_score=1.0).evidence_score == 1.0

    def test_evidence_score_fora_do_intervalo_falha(self):
        with pytest.raises(ValueError, match="evidence_score"):
            self._valid(evidence_score=-0.1)
        with pytest.raises(ValueError, match="evidence_score"):
            self._valid(evidence_score=1.5)

    def test_affects_vazio_falha(self):
        with pytest.raises(ValueError, match="antibi"):
            self._valid(affects=[])

    def test_codon_position_zero_ou_negativo_falha(self):
        with pytest.raises(ValueError, match="codon_position"):
            self._valid(codon_position=0)
        with pytest.raises(ValueError, match="codon_position"):
            self._valid(codon_position=-1)


def test_pipeline_result_warnings_default_vazio():
    genome = GenomeInput("g.fasta", 1, 4, ["ACGT"])
    species = SpeciesCall(None, 0.0, False)
    morphology = MorphologyCall(Morphology.UNKNOWN, GramStain.UNKNOWN, "x")
    result = PipelineResult(
        genome=genome,
        species=species,
        morphology=morphology,
        amr_hits=[],
        chromosomal_mutations=[],
        resistance=[],
        disclaimer="d",
    )
    assert result.warnings == []
    assert result.disclaimer == "d"
    assert result.chromosomal_mutations == []
