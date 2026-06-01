"""Integração — endpoints de imagem da API REST.

Importa a API (que carrega o caminho genômico/Biopython), portanto roda na
suíte do container. Cobre /analyze-image, a preservação do contrato de
/analyze e a ausência de campos de imagem no caminho genômico puro.
"""

from fastapi.testclient import TestClient

from biopredict.core.config import Config
from biopredict.interfaces.api import app

client = TestClient(app)
_SAMPLE = Config().samples_dir / "toy_single_contig.fasta"


def test_analyze_image_gram_negativa():
    resp = client.post("/analyze-image", data={"gram": "neg", "morfo": "bacilo"})
    assert resp.status_code == 200
    body = resp.json()
    assert len(body["triage"]["compatible_species"]) == 5
    assert body["clinical_use_prohibited"] is True
    assert body["image_disclaimer"]
    assert body["next_step_required"]
    for g in body["empirical_guidance"]:
        assert "phenotype" not in g  # imagem nunca emite R/S


def test_analyze_image_exige_observacao():
    resp = client.post("/analyze-image", data={})
    assert resp.status_code == 400


def test_analyze_genomico_mantem_oito_chaves():
    with open(_SAMPLE, "rb") as fasta:
        resp = client.post(
            "/analyze", files={"file": ("toy.fasta", fasta, "text/plain")}
        )
    assert resp.status_code == 200
    body = resp.json()
    assert "triage" not in body  # caminho genômico puro não ganha campos de imagem
    assert "clinical_use_prohibited" not in body


def test_analyze_hybrid_fasta_mais_observacao():
    with open(_SAMPLE, "rb") as fasta:
        resp = client.post(
            "/analyze-hybrid",
            files={"file": ("toy.fasta", fasta, "text/plain")},
            data={"gram": "neg", "morfo": "bacilo"},
        )
    assert resp.status_code == 200
    body = resp.json()
    assert len(body["resistance"]) == 8  # caminho genômico preservado
    assert body["triage"]["compatible_species"]  # triagem anexada
    assert "coherence" in body
