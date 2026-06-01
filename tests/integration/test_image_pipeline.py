"""Integração — ImagePipeline (triagem por observação de Gram, sem genoma)."""

from biopredict.core.config import IMAGE_DISCLAIMER, NEXT_STEP_REQUIRED
from biopredict.core.image_pipeline import ImagePipeline
from biopredict.domain.models import GramStain, TriageResult
from biopredict.stage0_imaging.observation import build_observation


def _triage(gram, morfo, arr=None):
    obs, warns = build_observation(gram, morfo, arr)
    return ImagePipeline().triage(obs, extra_warnings=warns)


def test_triage_gn_result():
    tr = _triage("neg", "bacilo")
    assert isinstance(tr, TriageResult)
    assert tr.triage.gram is GramStain.NEGATIVE
    assert len(tr.triage.compatible_species) == 5
    assert tr.clinical_use_prohibited is True
    assert tr.disclaimer == IMAGE_DISCLAIMER
    assert tr.next_step_required == NEXT_STEP_REQUIRED
    assert tr.coherence == []  # sem genoma, sem cross-check


def test_triage_gp_staph():
    tr = _triage("pos", "coco", "cacho")
    assert tr.triage.compatible_species == ["Staphylococcus aureus"]
    assert tr.empirical_guidance


def test_triage_nunca_emite_resistencia():
    # A orientação é por classe/espectro; jamais um veredito R/S.
    tr = _triage("neg", "bacilo")
    for g in tr.empirical_guidance:
        assert g.tier == "educacional/ilustrativo"
        assert "spectrum_class" in g.__dict__
