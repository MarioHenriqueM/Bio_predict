"""Integração — HybridPipeline (modo só-imagem e lógica de coerência).

O modo com FASTA importa o caminho genômico (Biopython) e é coberto na suíte do
container; aqui exercitamos o caminho sem Biopython: só-imagem e a função pura
de coerência com um PipelineResult construído à mão.
"""

import pytest

from biopredict.core.hybrid_pipeline import HybridPipeline
from biopredict.core.image_pipeline import ImagePipeline
from biopredict.domain.models import (
    GenomeInput,
    GramStain,
    Morphology,
    MorphologyCall,
    PipelineResult,
    SpeciesCall,
    TriageResult,
)
from biopredict.stage0_imaging.observation import build_observation


def _genome_result(
    gram=GramStain.NEGATIVE, morph=Morphology.BACILLUS, species="Escherichia coli"
):
    return PipelineResult(
        genome=GenomeInput(
            source_path="x", n_contigs=1, total_length=1000, sequences=["ACGT"]
        ),
        species=SpeciesCall(species=species, confidence=0.99, is_confident=True),
        morphology=MorphologyCall(morphology=morph, gram=gram, source="lookup"),
        amr_hits=[],
        chromosomal_mutations=[],
        resistance=[],
        disclaimer="d",
        warnings=[],
    )


def _triage(gram, morfo):
    obs, _ = build_observation(gram, morfo)
    return ImagePipeline().triage(obs)


def test_so_imagem_devolve_triage_result():
    obs, _ = build_observation("neg", "bacilo")
    out = HybridPipeline().run(None, obs)
    assert isinstance(out, TriageResult)
    assert out.coherence == []


def test_run_exige_algum_input():
    with pytest.raises(ValueError):
        HybridPipeline().run(None, None)


def test_coerencia_gn_concorda_com_ressalva():
    notes = HybridPipeline._coherence(_genome_result(), _triage("neg", "bacilo"))
    assert len(notes) == 2
    gram = next(n for n in notes if n.dimension == "Gram")
    assert gram.agree is True
    assert "distingue" in gram.note.lower()
    assert "esperado por lookup" in gram.genome_expected.lower()


def test_coerencia_indisponivel_quando_genoma_sem_especie():
    genome = _genome_result(
        gram=GramStain.UNKNOWN, morph=Morphology.UNKNOWN, species=None
    )
    notes = HybridPipeline._coherence(genome, _triage("neg", "bacilo"))
    assert len(notes) == 1
    assert "indispon" in notes[0].note.lower()


def test_coerencia_nunca_cruza_resistencia():
    # As notas de coerência só têm dimensões Gram/morfologia — nunca resistência.
    notes = HybridPipeline._coherence(_genome_result(), _triage("neg", "bacilo"))
    assert {n.dimension for n in notes} <= {"Gram", "morfologia"}
