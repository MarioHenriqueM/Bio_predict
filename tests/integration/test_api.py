"""Teste de integração — serialização e endpoints da API REST."""

import json

from fastapi.testclient import TestClient

from biopredict.core.config import Config
from biopredict.core.pipeline import GenomicPipeline
from biopredict.interfaces.api import app, result_to_dict

_SAMPLE = Config().samples_dir / "toy_single_contig.fasta"
client = TestClient(app)


def _result():
    return GenomicPipeline().run(str(_SAMPLE))


# --- serialização ----------------------------------------------------------


def test_result_to_dict_tem_as_chaves_esperadas():
    d = result_to_dict(_result())
    assert set(d) == {
        "genome",
        "species",
        "morphology",
        "amr_genes",
        "chromosomal_mutations",
        "resistance",
        "warnings",
        "disclaimer",
    }


def test_result_to_dict_e_serializavel_em_json():
    # json.dumps falha se sobrar um enum, dataclass ou outro objeto não-JSON.
    texto = json.dumps(result_to_dict(_result()))
    assert isinstance(texto, str)


def test_result_to_dict_omite_o_genoma_bruto():
    d = result_to_dict(_result())
    assert "sequences" not in d["genome"]
    assert d["genome"]["n_contigs"] == 1


def test_result_to_dict_enums_viram_strings():
    d = result_to_dict(_result())
    assert isinstance(d["morphology"]["morphology"], str)
    assert isinstance(d["morphology"]["gram"], str)
    for call in d["resistance"]:
        assert isinstance(call["phenotype"], str)


def test_resistance_tem_um_item_por_antibiotico():
    assert len(result_to_dict(_result())["resistance"]) == 8


# --- endpoints -------------------------------------------------------------


def test_health():
    resp = client.get("/health")
    assert resp.status_code == 200
    assert resp.json()["status"] == "ok"


def test_analyze_fasta_valido():
    with open(_SAMPLE, "rb") as fasta:
        resp = client.post(
            "/analyze", files={"file": ("toy.fasta", fasta, "text/plain")}
        )
    assert resp.status_code == 200
    body = resp.json()
    assert body["genome"]["n_contigs"] == 1
    assert len(body["resistance"]) == 8
    assert body["disclaimer"]


def test_analyze_fasta_de_proteina_da_400():
    resp = client.post(
        "/analyze",
        files={"file": ("prot.fasta", b">p1\nMKLWFEIP\n", "text/plain")},
    )
    assert resp.status_code == 400


def test_analyze_arquivo_vazio_da_400():
    resp = client.post(
        "/analyze",
        files={"file": ("vazio.fasta", b"", "text/plain")},
    )
    assert resp.status_code == 400
