"""Config — paths derivados e leitor de .env."""

import dataclasses
from pathlib import Path

import pytest

from biopredict.core import config as config_module
from biopredict.core.config import Config


def test_defaults_dos_parametros():
    cfg = Config()
    assert cfg.kmer_size_species == 6
    assert cfg.kmer_size_amr == 15
    assert cfg.species_confidence_threshold == 0.70
    assert cfg.amr_containment_threshold == 0.80
    assert cfg.min_genome_length == 500_000
    assert cfg.random_seed == 42


def test_paths_derivados_da_raiz():
    cfg = Config()
    assert cfg.data_dir == cfg.project_root / "data"
    assert cfg.reference_dir == cfg.project_root / "data" / "reference"
    assert cfg.species_traits_path.name == "species_traits.yaml"
    assert cfg.antibiotics_path.name == "antibiotics.yaml"
    assert cfg.amr_genes_path.name == "amr_genes.yaml"
    assert cfg.species_classifier_path.parent == cfg.models_dir
    assert cfg.resistance_models_dir == cfg.models_dir / "resistance"


def test_config_e_imutavel():
    cfg = Config()
    # FrozenInstanceError em frozen dataclass; herda de AttributeError.
    with pytest.raises(dataclasses.FrozenInstanceError):
        cfg.kmer_size_species = 99  # type: ignore[misc]


def test_read_env_value_pega_chave(tmp_path, monkeypatch):
    env = tmp_path / ".env"
    env.write_text("NCBI_EMAIL=test@example.com\nOUTRA=valor\n", encoding="utf-8")
    monkeypatch.setattr(config_module, "_project_root", lambda: tmp_path)
    assert config_module._read_env_value("NCBI_EMAIL") == "test@example.com"
    assert config_module._read_env_value("OUTRA") == "valor"


def test_read_env_value_default_quando_chave_ausente(tmp_path, monkeypatch):
    (tmp_path / ".env").write_text("OUTRA=valor\n", encoding="utf-8")
    monkeypatch.setattr(config_module, "_project_root", lambda: tmp_path)
    assert config_module._read_env_value("NCBI_EMAIL", "fallback") == "fallback"


def test_read_env_value_default_quando_arquivo_ausente(tmp_path, monkeypatch):
    monkeypatch.setattr(config_module, "_project_root", lambda: tmp_path)
    assert config_module._read_env_value("QUALQUER", "x") == "x"


def test_read_env_ignora_comentarios_e_linhas_vazias(tmp_path, monkeypatch):
    (tmp_path / ".env").write_text(
        "# comentário no topo\n\nNCBI_EMAIL=a@b.c\n", encoding="utf-8"
    )
    monkeypatch.setattr(config_module, "_project_root", lambda: tmp_path)
    assert config_module._read_env_value("NCBI_EMAIL") == "a@b.c"


def test_disclaimer_nao_vazio():
    from biopredict.core.config import DISCLAIMER

    assert DISCLAIMER
    # As três limitações precisam aparecer no texto.
    texto = DISCLAIMER.lower()
    assert "adquirido" in texto
    assert "família" in texto or "familia" in texto
    assert "antibiograma" in texto


def test_project_root_existe(tmp_path):
    # Não-paramétrico: a raiz real do projeto precisa apontar para uma pasta
    # que contém o pacote biopredict (validação de sanidade do mecanismo).
    cfg = Config()
    assert (cfg.project_root / "biopredict").is_dir()
    assert isinstance(cfg.project_root, Path)
