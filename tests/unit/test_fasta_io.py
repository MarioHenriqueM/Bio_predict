"""Testes de leitura e validação de FASTA."""

import pytest

from biopredict.genomics.fasta_io import FastaError, load_genome


def _escreve(tmp_path, nome, conteudo):
    caminho = tmp_path / nome
    caminho.write_text(conteudo, encoding="utf-8")
    return str(caminho)


def test_carrega_fasta_multi_contig(tmp_path):
    fasta = _escreve(tmp_path, "g.fasta", ">c1\nACGTACGT\n>c2\nTTTTGGGG\n")
    genome = load_genome(fasta)
    assert genome.n_contigs == 2
    assert genome.total_length == 16


def test_normaliza_para_maiusculas(tmp_path):
    fasta = _escreve(tmp_path, "g.fasta", ">c1\nacgtACGT\n")
    genome = load_genome(fasta)
    assert genome.sequences[0] == "ACGTACGT"


def test_rejeita_fasta_de_proteina(tmp_path):
    # MKLWFEIP: aminoácidos fora do alfabeto ACGTN
    fasta = _escreve(tmp_path, "prot.fasta", ">p1\nMKLWFEIP\n")
    with pytest.raises(FastaError):
        load_genome(fasta)


def test_arquivo_inexistente(tmp_path):
    with pytest.raises(FastaError):
        load_genome(str(tmp_path / "nao_existe.fasta"))


def test_fasta_vazio(tmp_path):
    fasta = _escreve(tmp_path, "vazio.fasta", "")
    with pytest.raises(FastaError):
        load_genome(fasta)
