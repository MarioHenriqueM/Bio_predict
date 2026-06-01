"""Pipeline — warnings honestos e disclaimer no resultado.

Os FASTA-toy são curtos demais para o estágio 1 e (dependendo da presença
do banco de referência AMR) podem ou não gerar hits no estágio 3. O que
estes testes garantem é a *honestidade* da saída: o pipeline acumula avisos
quando um estágio não tem dado suficiente, em vez de inventar resultado.
"""

from biopredict.core.config import DISCLAIMER, Config
from biopredict.core.pipeline import GenomicPipeline
from biopredict.domain.models import PipelineResult


def _toy() -> str:
    return str(Config().samples_dir / "toy_single_contig.fasta")


def test_resultado_inclui_disclaimer_da_config():
    result = GenomicPipeline().run(_toy())
    assert isinstance(result, PipelineResult)
    assert result.disclaimer == DISCLAIMER


def test_estagio1_avisa_em_genoma_toy_curto():
    # Toy é muito menor que min_genome_length -> estágio 1 não arrisca
    # identificar e acumula um warning explicando.
    result = GenomicPipeline().run(_toy())
    assert result.species.species is None
    # Pelo menos um aviso veio do estágio 1.
    assert any("Estágio 1" in w for w in result.warnings)


def test_resistance_sempre_lista_todos_os_antibioticos():
    # Mesmo sem genes detectados, a saída lista todos do catálogo.
    result = GenomicPipeline().run(_toy())
    nomes = [r.antibiotic for r in result.resistance]
    assert len(nomes) == len(set(nomes)) == 8


def test_warnings_sao_strings_nao_vazias():
    result = GenomicPipeline().run(_toy())
    assert all(isinstance(w, str) and w for w in result.warnings)
