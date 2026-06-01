"""Estágio 0 — regra de triagem (TriageAdvisor) sobre gram_triage.yaml."""

import dataclasses

from biopredict.core.config import Config
from biopredict.domain.models import GramStain
from biopredict.stage0_imaging.observation import build_observation
from biopredict.stage0_imaging.triage_advisor import TriageAdvisor


def _advise(gram, morfo, arr=None):
    obs, _ = build_observation(gram, morfo, arr)
    advisor = TriageAdvisor(Config())
    call, guidance = advisor.advise(obs)
    return advisor, call, guidance


def test_gram_negativa_lista_as_cinco_especies():
    advisor, call, guidance = _advise("neg", "bacilo")
    assert call.gram is GramStain.NEGATIVE
    assert len(call.compatible_species) == 5
    assert "Escherichia coli" in call.compatible_species
    assert "Klebsiella pneumoniae" in call.compatible_species
    assert guidance and guidance[0].not_considered


def test_cocobacilo_gram_negativo_tambem_cai_no_bucket_gn():
    _, call, _ = _advise("neg", "cocobacilo")
    assert len(call.compatible_species) == 5


def test_gram_positiva_coco_staph():
    _, call, guidance = _advise("pos", "coco", "cacho")
    assert call.gram is GramStain.POSITIVE
    assert call.compatible_species == ["Staphylococcus aureus"]
    assert guidance


def test_fora_do_escopo_devolve_unknown_com_aviso():
    advisor, call, guidance = _advise("neg", "coco")  # GN coco fora do escopo
    assert call.gram is GramStain.UNKNOWN
    assert call.compatible_species == []
    assert guidance == []
    assert advisor.warnings


def test_orientacao_nao_tem_phenotype():
    _, _, guidance = _advise("neg", "bacilo")
    for g in guidance:
        assert "phenotype" not in {f.name for f in dataclasses.fields(g)}


def test_aviso_de_arranjo_no_grupo_gn():
    advisor, _, _ = _advise("neg", "bacilo", "cacho")
    assert any("arranjo" in w.lower() for w in advisor.warnings)
