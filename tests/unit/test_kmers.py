"""Testes da camada de k-mers — a primitiva mais crítica do pipeline."""

import pytest

from biopredict.genomics.kmers import (
    all_canonical_kmers,
    canonical_kmer,
    kmer_counts,
    kmer_frequency_vector,
    kmer_set,
    reverse_complement,
)


class TestReverseComplement:
    def test_palindromo_e_seu_proprio_rc(self):
        assert reverse_complement("ACGT") == "ACGT"

    def test_casos_simples(self):
        assert reverse_complement("AAAA") == "TTTT"
        assert reverse_complement("AACG") == "CGTT"

    def test_base_ambigua_n_e_preservada(self):
        assert reverse_complement("ACGTN") == "NACGT"

    def test_aplicar_duas_vezes_volta_ao_original(self):
        seq = "ACGTTGCAACGTAGCT"
        assert reverse_complement(reverse_complement(seq)) == seq


class TestCanonicalKmer:
    def test_kmer_e_rc_dao_o_mesmo_canonico(self):
        kmer = "AACG"
        assert canonical_kmer(kmer) == canonical_kmer(reverse_complement(kmer))

    def test_escolhe_o_menor_lexicografico(self):
        # rc("TTTT") == "AAAA"; "AAAA" < "TTTT"
        assert canonical_kmer("TTTT") == "AAAA"

    def test_e_idempotente(self):
        assert canonical_kmer(canonical_kmer("GGTA")) == canonical_kmer("GGTA")


class TestKmerCounts:
    def test_soma_das_contagens_e_o_numero_de_kmers_validos(self):
        seq = "ACGTACGT"  # 8 bp, k=3 -> 6 k-mers, todos validos
        assert sum(kmer_counts(seq, 3).values()) == 6

    def test_kmers_com_base_ambigua_sao_descartados(self):
        # "ACNGT" k=2: "AC","CN","NG","GT" -> "CN" e "NG" descartados
        assert sum(kmer_counts("ACNGT", 2).values()) == 2

    def test_k_invalido_levanta_erro(self):
        with pytest.raises(ValueError):
            kmer_counts("ACGT", 0)


class TestKmerSet:
    def test_set_e_invariante_ao_reverso_complemento(self):
        seq = "ACGTTGCAGGATCC"
        assert kmer_set(seq, 4) == kmer_set(reverse_complement(seq), 4)

    def test_sequencia_menor_que_k_da_set_vazio(self):
        assert kmer_set("AC", 5) == set()


class TestAllCanonicalKmers:
    def test_k1_tem_dois_canonicos(self):
        # A/T colapsam, C/G colapsam -> {A, C}
        assert all_canonical_kmers(1) == ["A", "C"]

    def test_todo_kmer_do_vocabulario_e_canonico(self):
        for kmer in all_canonical_kmers(3):
            assert canonical_kmer(kmer) == kmer


class TestKmerFrequencyVector:
    def test_dimensao_igual_ao_vocabulario(self):
        vocab = all_canonical_kmers(3)
        vec = kmer_frequency_vector("ACGTACGTACGT", 3, vocab)
        assert len(vec) == len(vocab)

    def test_soma_aproximadamente_um_com_vocabulario_completo(self):
        vocab = all_canonical_kmers(4)
        vec = kmer_frequency_vector("ACGTTGCAGGATCCAACGT", 4, vocab)
        assert sum(vec) == pytest.approx(1.0)

    def test_sequencia_sem_kmers_validos_da_vetor_de_zeros(self):
        vocab = all_canonical_kmers(3)
        assert kmer_frequency_vector("NN", 3, vocab) == [0.0] * len(vocab)
