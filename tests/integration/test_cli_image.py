"""Integração — CLI no modo triagem por Gram (sem genoma, sem Biopython)."""

import pytest

from biopredict.interfaces import cli


def test_cli_triagem_gram_negativa(capsys):
    rc = cli.main(["--gram", "neg", "--morfo", "bacilo"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "TRIAGEM" in out
    assert "NÃO é predição de resistência" in out
    assert "Escherichia coli" in out
    # diferencial multi-espécie no grupo Gram-negativo
    assert "Klebsiella pneumoniae" in out
    # disclaimer e passo confirmatório
    assert "antibiograma" in out.lower()


def test_cli_triagem_gram_positiva(capsys):
    rc = cli.main(["--gram", "pos", "--morfo", "coco", "--arranjo", "cacho"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "Staphylococcus aureus" in out


def test_cli_sem_input_falha():
    with pytest.raises(SystemExit):
        cli.main([])
