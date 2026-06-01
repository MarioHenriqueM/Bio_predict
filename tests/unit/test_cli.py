"""CLI — formato da saída e códigos de saída."""

from biopredict.core.config import DISCLAIMER, Config
from biopredict.interfaces import cli

_SAMPLE = str(Config().samples_dir / "toy_single_contig.fasta")


def test_main_exit_zero_em_fasta_valido(capsys):
    assert cli.main([_SAMPLE]) == 0
    saida = capsys.readouterr().out
    assert "BioPredict AI" in saida
    assert "Genoma" in saida
    assert "Espécie" in saida or "Especie" in saida


def test_main_exit_um_em_fasta_inexistente(capsys, tmp_path):
    rc = cli.main([str(tmp_path / "nao_existe.fasta")])
    captured = capsys.readouterr()
    assert rc == 1
    assert "ERRO" in captured.err


def test_main_exit_um_em_fasta_de_proteina(capsys, tmp_path):
    prot = tmp_path / "p.fasta"
    prot.write_text(">p1\nMKLWFEIP\n", encoding="utf-8")
    assert cli.main([str(prot)]) == 1
    assert "ERRO" in capsys.readouterr().err


def test_saida_contem_disclaimer(capsys):
    cli.main([_SAMPLE])
    out = capsys.readouterr().out
    # O disclaimer aparece quebrado em linhas; checa por um trecho estável.
    assert "antibiograma" in out


def test_saida_lista_os_oito_antibioticos(capsys):
    cli.main([_SAMPLE])
    out = capsys.readouterr().out
    for antibiotico in [
        "Ampicilina",
        "Amoxicilina-clavulanato",
        "Ceftriaxona",
        "Meropenem",
        "Gentamicina",
        "Ciprofloxacino",
        "Sulfametoxazol-trimetoprim",
        "Tetraciclina",
    ]:
        assert antibiotico in out


def test_format_result_inclui_disclaimer_e_estagios():
    from biopredict.core.pipeline import GenomicPipeline

    texto = cli._format_result(GenomicPipeline().run(_SAMPLE))
    assert "[1] Espécie" in texto
    assert "[2] Morfologia" in texto
    assert "[3] Genes de resistência detectados" in texto
    # O disclaimer (mesmo quebrado em linhas) precisa estar presente.
    assert "antibiograma" in texto
    # Sanity: o texto não está vazio nem ridiculamente curto.
    assert len(texto) > 200


def test_disclaimer_da_config_e_o_mesmo_exibido(capsys):
    cli.main([_SAMPLE])
    out = capsys.readouterr().out
    # Compara o primeiro pedaço estável do DISCLAIMER.
    snippet = DISCLAIMER.split("—")[0].strip()
    assert snippet in out
