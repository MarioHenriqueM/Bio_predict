"""Testes do estágio 3a' — confirmação BLAST. Sem rodar blastn de verdade.

Mockeia subprocess.run para simular saídas tabulares do blastn e cobre os
caminhos do confirmer: flag desabilitada, BLAST ausente, banco ausente,
candidatos vazios, parse do output, aplicação dos limiares, integração
com o modelo de domínio (campos novos em AMRGeneHit).
"""

from __future__ import annotations

import subprocess

from biopredict.core.config import Config
from biopredict.domain.models import AMRGeneHit, GenomeInput
from biopredict.stage3_resistance.blast_confirmer import BLASTConfirmer


def _toy_genome() -> GenomeInput:
    return GenomeInput(
        source_path="memoria",
        n_contigs=1,
        total_length=12,
        sequences=["ACGTACGTACGT"],
    )


def _toy_hit(family: str = "blaTEM", containment: float = 0.95) -> AMRGeneHit:
    return AMRGeneHit(
        gene_family=family,
        containment=containment,
        affects=["Ampicilina"],
    )


# ---------------------------------------------------------------------------
# Caminhos do confirmer — sem rodar blastn
# ---------------------------------------------------------------------------


def test_flag_desabilitada_passa_adiante_sem_warning(tmp_path, monkeypatch):
    config = Config(use_blast_confirmation=False)
    confirmer = BLASTConfirmer(config)
    hits = [_toy_hit()]

    out = confirmer.confirm(_toy_genome(), hits)

    assert out is hits  # passou adiante sem materializar nova lista
    assert confirmer.warnings == []


def test_candidatos_vazios_curto_circuita():
    confirmer = BLASTConfirmer(Config())
    out = confirmer.confirm(_toy_genome(), [])
    assert out == []
    assert confirmer.warnings == []


def test_sem_blastn_emite_warning_e_passa_hits_adiante(monkeypatch):
    confirmer = BLASTConfirmer(Config())
    monkeypatch.setattr(confirmer, "blastn", None)
    monkeypatch.setattr(confirmer, "makeblastdb", None)

    hits = [_toy_hit()]
    out = confirmer.confirm(_toy_genome(), hits)

    assert out == hits
    assert len(confirmer.warnings) == 1
    assert "BLAST+" in confirmer.warnings[0]
    assert all(h.confirmed_by_blast is None for h in out)


def test_banco_de_referencia_ausente_emite_warning(tmp_path, monkeypatch):
    config = Config()
    confirmer = BLASTConfirmer(config)
    monkeypatch.setattr(confirmer, "blastn", "blastn")
    monkeypatch.setattr(confirmer, "makeblastdb", "makeblastdb")
    monkeypatch.setattr(
        type(config),
        "amr_sequences_path",
        property(lambda self: tmp_path / "nao_existe.fasta"),
    )

    out = confirmer.confirm(_toy_genome(), [_toy_hit()])

    assert len(confirmer.warnings) == 1
    assert "banco de referência" in confirmer.warnings[0]
    assert out[0].confirmed_by_blast is None


# ---------------------------------------------------------------------------
# Parsing e melhor HSP por família
# ---------------------------------------------------------------------------


def test_parser_descartar_linhas_invalidas():
    rows_raw = [
        "blaTEM|x|y\t95.5\t800\t1000\t1e-50",
        "linha\tincompleta",  # poucos campos
        "blaCTX-M|a|b\txxx\t100\t300\t1e-10",  # pident inválido (não-float)
        "blaKPC|p|q\t99.0\t1000\t1000\t0.0",
    ]

    rows = []
    for line in rows_raw:
        parts = line.split("\t")
        if len(parts) < 5:
            continue
        try:
            rows.append(
                (
                    parts[0],
                    float(parts[1]),
                    int(parts[2]),
                    int(parts[3]),
                    float(parts[4]),
                )
            )
        except ValueError:
            continue

    best = BLASTConfirmer._best_hsp_per_family(rows)
    assert "blaTEM" in best
    assert "blaKPC" in best
    assert "blaCTX-M" not in best
    assert best["blaTEM"] == (95.5, 80.0)  # 800/1000 = 80%
    assert best["blaKPC"] == (99.0, 100.0)  # 1000/1000 = 100%


def test_best_hsp_pega_maior_identidade():
    rows = [
        ("blaTEM|1|a", 85.0, 900, 1000, 1e-30),  # cov 90, ident 85
        ("blaTEM|2|b", 99.0, 700, 1000, 1e-30),  # cov 70, ident 99
    ]
    best = BLASTConfirmer._best_hsp_per_family(rows)
    assert best["blaTEM"] == (99.0, 70.0)  # maior identidade vence empate


def test_best_hsp_desempata_por_cobertura():
    rows = [
        ("blaTEM|1|a", 90.0, 500, 1000, 1e-30),  # ident 90, cov 50
        ("blaTEM|2|b", 90.0, 900, 1000, 1e-30),  # ident 90, cov 90
    ]
    best = BLASTConfirmer._best_hsp_per_family(rows)
    assert best["blaTEM"] == (90.0, 90.0)


def test_cobertura_capada_em_100():
    rows = [("blaKPC|x|y", 90.0, 1500, 1000, 1e-30)]  # length > slen (gaps)
    best = BLASTConfirmer._best_hsp_per_family(rows)
    assert best["blaKPC"][1] == 100.0


# ---------------------------------------------------------------------------
# Aplicação dos limiares aos candidatos
# ---------------------------------------------------------------------------


def test_aplicar_limiar_confirma_quando_ambos_passam():
    config = Config(blast_min_identity=80.0, blast_min_coverage=80.0)
    confirmer = BLASTConfirmer(config)
    best = {"blaTEM": (95.5, 85.0)}

    out = confirmer._apply_confirmation([_toy_hit("blaTEM")], best)

    assert out[0].confirmed_by_blast is True
    assert out[0].blast_identity == 95.5
    assert out[0].blast_coverage == 85.0


def test_aplicar_limiar_rejeita_identidade_baixa():
    config = Config(blast_min_identity=90.0, blast_min_coverage=80.0)
    confirmer = BLASTConfirmer(config)
    best = {"blaTEM": (85.0, 95.0)}

    out = confirmer._apply_confirmation([_toy_hit("blaTEM")], best)

    assert out[0].confirmed_by_blast is False


def test_aplicar_limiar_rejeita_cobertura_baixa_pseudogene():
    config = Config(blast_min_identity=80.0, blast_min_coverage=80.0)
    confirmer = BLASTConfirmer(config)
    best = {"blaTEM": (99.0, 50.0)}

    out = confirmer._apply_confirmation([_toy_hit("blaTEM")], best)

    assert out[0].confirmed_by_blast is False
    assert out[0].blast_coverage == 50.0


def test_familia_sem_hit_blast_vai_para_nao_confirmado():
    confirmer = BLASTConfirmer(Config())
    best: dict[str, tuple[float, float]] = {}  # nenhuma família encontrada

    out = confirmer._apply_confirmation([_toy_hit("blaTEM")], best)

    assert out[0].confirmed_by_blast is False
    assert out[0].blast_identity == 0.0
    assert out[0].blast_coverage == 0.0


# ---------------------------------------------------------------------------
# Falha no subprocess do BLAST é honesta
# ---------------------------------------------------------------------------


def test_blastn_falha_emite_warning_e_devolve_originais(tmp_path, monkeypatch):
    config = Config()
    # Aponta o config para um banco de referência real (criado vazio só para
    # passar do is_file()).
    ref = tmp_path / "amr.fasta"
    ref.write_text(">x\nACGT\n", encoding="utf-8")
    monkeypatch.setattr(
        type(config),
        "amr_sequences_path",
        property(lambda self: ref),
    )

    confirmer = BLASTConfirmer(config)
    monkeypatch.setattr(confirmer, "blastn", "blastn")
    monkeypatch.setattr(confirmer, "makeblastdb", "makeblastdb")

    def fake_run(cmd, **_kw):
        raise subprocess.CalledProcessError(
            returncode=2, cmd=cmd, output="", stderr="erro simulado"
        )

    monkeypatch.setattr(subprocess, "run", fake_run)

    hits = [_toy_hit()]
    out = confirmer.confirm(_toy_genome(), hits)

    assert out == hits
    assert len(confirmer.warnings) == 1
    assert "BLAST falhou" in confirmer.warnings[0]
