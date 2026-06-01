"""Testes do estágio 3c — detector de mutação cromossômica.

Cobre os helpers puros (`translate_codon`, `extract_codon_from_alignment`,
`best_hsp_for`) e os caminhos honestos do `ChromosomalMutationDetector`
(flag desabilitada, sem espécie, sem catálogo, sem BLAST, gene não
alinhado). O smoke test com BLAST real vive em
`tests/integration/test_pipeline_mutations.py`.
"""

from __future__ import annotations

from biopredict.core.config import Config
from biopredict.domain.models import GenomeInput
from biopredict.stage3_resistance.mutation_detector import (
    _HSP,
    ChromosomalMutationDetector,
    best_hsp_for,
    extract_codon_from_alignment,
    parse_blast_tsv,
    translate_codon,
)


def _hsp(**overrides) -> _HSP:
    defaults = dict(
        qseqid="contig_0",
        sseqid="gyrA|Escherichia_coli|NC_000913",
        pident=99.0,
        length=300,
        qstart=1,
        qend=300,
        sstart=1,
        send=300,
        sseq="A" * 300,
        qseq="A" * 300,
    )
    defaults.update(overrides)
    return _HSP(**defaults)


def _genome() -> GenomeInput:
    return GenomeInput(
        source_path="memoria",
        n_contigs=1,
        total_length=12,
        sequences=["ACGTACGTACGT"],
    )


# ---------------------------------------------------------------------------
# translate_codon — helper puro
# ---------------------------------------------------------------------------


class TestTranslateCodon:
    def test_codons_classicos(self):
        assert translate_codon("ATG") == "M"  # iniciação
        assert translate_codon("TTA") == "L"
        assert translate_codon("TTG") == "L"
        assert translate_codon("CTA") == "L"
        assert translate_codon("AGC") == "S"  # Serina
        assert translate_codon("GAC") == "D"  # Aspartato

    def test_minusculas_funcionam(self):
        assert translate_codon("atg") == "M"

    def test_stop_codon(self):
        assert translate_codon("TAA") == "*"
        assert translate_codon("TGA") == "*"

    def test_codon_invalido_retorna_none(self):
        assert translate_codon("AT") is None  # < 3 nt
        assert translate_codon("ATGA") is None  # > 3 nt
        assert translate_codon("NTG") is None  # base ambígua
        assert translate_codon("XYZ") is None  # bases não-canônicas


# ---------------------------------------------------------------------------
# extract_codon_from_alignment — helper puro
# ---------------------------------------------------------------------------


class TestExtractCodon:
    def test_codon_posicao_um_no_inicio(self):
        # subject "ATGCCC", query "ATGCCC", sem gaps, sstart=1
        hsp = _hsp(sseq="ATGCCC", qseq="ATGCCC", sstart=1, send=6)
        assert extract_codon_from_alignment(hsp, 1) == "ATG"
        assert extract_codon_from_alignment(hsp, 2) == "CCC"

    def test_codon_mutado_na_query(self):
        # Subject (referência): AGC (Ser) na posição 1
        # Query (genoma):       TTA (Leu) na posição 1
        hsp = _hsp(sseq="AGC", qseq="TTA", sstart=1, send=3)
        codon = extract_codon_from_alignment(hsp, 1)
        assert codon == "TTA"
        assert translate_codon(codon) == "L"

    def test_codon_fora_do_range_do_hsp(self):
        # HSP cobre só [1, 6]; pediu códon 5 (nt 13-15) — fora.
        hsp = _hsp(sseq="ATGCCC", qseq="ATGCCC", sstart=1, send=6)
        assert extract_codon_from_alignment(hsp, 5) is None

    def test_codon_com_gap_na_query_retorna_none(self):
        # subject "AGCAAA", query "A-CAAA" — gap exatamente sobre o códon 1
        hsp = _hsp(sseq="AGCAAA", qseq="A-CAAA", sstart=1, send=6)
        assert extract_codon_from_alignment(hsp, 1) is None

    def test_subject_inicia_em_posicao_alta(self):
        # HSP cobre subject [247-249], que é o códon 83 (nt 247-249).
        # Códon: (83-1)*3 + 1 = 247.
        hsp = _hsp(sseq="TTG", qseq="TTG", sstart=247, send=249)
        assert extract_codon_from_alignment(hsp, 83) == "TTG"

    def test_codon_no_meio_de_um_hsp_grande(self):
        # 30 nt alinhados, sstart=1; pega o códon 5 (nt 13-15).
        sseq = "ACGTACGTACGT" + "AGC" + "TTTTTTTTTTTTTTT"  # códon 5 = AGC
        qseq = "ACGTACGTACGT" + "TTA" + "TTTTTTTTTTTTTTT"  # query: TTA
        hsp = _hsp(sseq=sseq, qseq=qseq, sstart=1, send=len(sseq))
        codon = extract_codon_from_alignment(hsp, 5)
        assert codon == "TTA"

    def test_hsp_reverso_retorna_none_por_seguranca(self):
        # sstart > send é raro em blastn padrão (subject sempre forward);
        # tratamos como caso defensivo.
        hsp = _hsp(sseq="AGC", qseq="TTA", sstart=300, send=1)
        assert extract_codon_from_alignment(hsp, 1) is None


# ---------------------------------------------------------------------------
# best_hsp_for — filtro por (gene, espécie)
# ---------------------------------------------------------------------------


class TestBestHspFor:
    def test_escolhe_maior_identidade_da_referencia(self):
        rows = [
            _hsp(sseqid="gyrA|Escherichia_coli|x", pident=98.0),
            _hsp(sseqid="gyrA|Escherichia_coli|y", pident=99.5),
            _hsp(sseqid="parC|Escherichia_coli|z", pident=99.9),
        ]
        best = best_hsp_for(rows, "gyrA", "Escherichia coli")
        assert best is not None
        assert best.pident == 99.5

    def test_filtra_por_especie_diferente(self):
        rows = [
            _hsp(sseqid="gyrA|Klebsiella_pneumoniae|x", pident=99.9),
        ]
        assert best_hsp_for(rows, "gyrA", "Escherichia coli") is None

    def test_filtra_por_gene_diferente(self):
        rows = [_hsp(sseqid="parC|Escherichia_coli|x", pident=99.9)]
        assert best_hsp_for(rows, "gyrA", "Escherichia coli") is None

    def test_tolera_underscore_ou_espaco_na_especie(self):
        rows = [_hsp(sseqid="gyrA|Escherichia_coli|x", pident=99.0)]
        # Query com espaço bate com header com underscore
        assert best_hsp_for(rows, "gyrA", "Escherichia coli") is not None


# ---------------------------------------------------------------------------
# parse_blast_tsv — parser do output
# ---------------------------------------------------------------------------


def test_parser_descarta_linhas_curtas_e_invalidas():
    stdout = "\n".join(
        [
            "contig_0\tgyrA|Escherichia_coli|x\t99.5\t300\t1\t300\t1\t300\tATG\tATG",
            "linha_incompleta",
            "contig_0\tgyrA|x|y\tabc\t300\t1\t300\t1\t300\tATG\tATG",  # pident inválido
            "contig_0\tparC|Escherichia_coli|z\t98.0\t250\t1\t250\t1\t250\tCCC\tCCC",
        ]
    )
    rows = parse_blast_tsv(stdout)
    assert len(rows) == 2
    assert rows[0].sseqid.startswith("gyrA")
    assert rows[1].sseqid.startswith("parC")


# ---------------------------------------------------------------------------
# Detector — caminhos honestos
# ---------------------------------------------------------------------------


class TestDetectorFallback:
    def test_flag_desabilitada_passa_sem_warning(self):
        config = Config(use_chromosomal_mutations=False)
        detector = ChromosomalMutationDetector(config)
        assert detector.detect(_genome(), "Escherichia coli") == []
        assert detector.warnings == []

    def test_sem_especie_emite_warning(self):
        detector = ChromosomalMutationDetector(Config())
        assert detector.detect(_genome(), None) == []
        assert len(detector.warnings) == 1
        assert "esp" in detector.warnings[0].lower()

    def test_especie_fora_do_catalogo_nao_e_erro(self, monkeypatch):
        # Catálogo presente, mas espécie não está nele — apenas []
        detector = ChromosomalMutationDetector(Config())
        monkeypatch.setattr(detector, "_catalog", {"Escherichia coli": {}})
        # passa qualquer espécie fora do catálogo
        assert detector.detect(_genome(), "Bacillus subtilis") == []
        assert detector.warnings == []

    def test_catalogo_ausente_emite_warning(self, monkeypatch):
        detector = ChromosomalMutationDetector(Config())
        monkeypatch.setattr(detector, "_catalog", {})
        assert detector.detect(_genome(), "Escherichia coli") == []
        assert any("catálogo" in w or "catalogo" in w for w in detector.warnings)

    def test_sem_blastn_emite_warning(self, tmp_path, monkeypatch):
        config = Config()
        ref = tmp_path / "ref.fasta"
        ref.write_text(">gyrA|Escherichia_coli|x\nACGT\n", encoding="utf-8")
        monkeypatch.setattr(
            type(config),
            "chromosomal_genes_path",
            property(lambda self: ref),
        )
        detector = ChromosomalMutationDetector(config)
        monkeypatch.setattr(
            detector,
            "_catalog",
            {
                "Escherichia coli": {
                    "gyrA": {
                        "S83L": {
                            "codon_position": 83,
                            "ref_aa": "S",
                            "mut_aa": "L",
                            "affects": ["Ciprofloxacino"],
                        }
                    }
                }
            },
        )
        monkeypatch.setattr(detector, "blastn", None)
        assert detector.detect(_genome(), "Escherichia coli") == []
        assert any("BLAST" in w for w in detector.warnings)

    def test_banco_de_referencia_ausente_emite_warning(self, tmp_path, monkeypatch):
        config = Config()
        monkeypatch.setattr(
            type(config),
            "chromosomal_genes_path",
            property(lambda self: tmp_path / "nao_existe.fasta"),
        )
        detector = ChromosomalMutationDetector(config)
        monkeypatch.setattr(
            detector,
            "_catalog",
            {
                "Escherichia coli": {
                    "gyrA": {
                        "S83L": {
                            "codon_position": 83,
                            "ref_aa": "S",
                            "mut_aa": "L",
                            "affects": ["Ciprofloxacino"],
                        }
                    }
                }
            },
        )
        assert detector.detect(_genome(), "Escherichia coli") == []
        assert any("referência" in w for w in detector.warnings)
