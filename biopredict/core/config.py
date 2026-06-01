"""Configuração central do BioPredict AI.

Reúne num só lugar os parâmetros do pipeline (tamanhos de k-mer, limiares de
decisão, semente de reprodutibilidade) e todos os caminhos de arquivo. Os
caminhos derivam da raiz do projeto via `Path(__file__)`, então o código
funciona seja qual for o diretório de trabalho — resolve o caminho relativo
frágil que o `main.py` legado tinha.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

# Disclaimer obrigatório — exibido por toda interface (CLI, API, UI).
DISCLAIMER = (
    "BioPredict AI — protótipo acadêmico de apoio in silico, não validado "
    "clinicamente. Detecta genes de resistência ADQUIRIDOS e mutações "
    "cromossômicas catalogadas (gyrA/parC), em nível de FAMÍLIA de gene "
    "(não de alelo). NÃO substitui a cultura nem o antibiograma de bancada."
)

# Disclaimer específico da modalidade de triagem por imagem/observação de Gram
# (Estágio 0). Mais forte que o genômico: a triagem é educacional, não
# identifica espécie no grupo Gram-negativo e nunca infere resistência.
IMAGE_DISCLAIMER = (
    "Triagem por imagem/observação de Gram — EDUCACIONAL/ILUSTRATIVA. "
    "Protótipo acadêmico, NÃO validado clinicamente e NÃO é dispositivo "
    "médico (ANVISA RDC 657/2022; FDA CDS). NÃO identifica a espécie no grupo "
    "Gram-negativo, NÃO determina resistência/suscetibilidade e NÃO substitui "
    "avaliação médica, protocolo institucional nem antibiograma."
)

# Passo confirmatório obrigatório — exibido junto de qualquer saída de triagem
# para impedir que o resultado seja lido como laudo.
NEXT_STEP_REQUIRED = (
    "CONFIRMAÇÃO OBRIGATÓRIA: cultura + antibiograma. Este resultado não é um laudo."
)


def _project_root() -> Path:
    """Raiz do projeto — dois níveis acima de biopredict/core/."""
    return Path(__file__).resolve().parents[2]


def _read_env_value(key: str, default: str = "") -> str:
    """Lê uma chave de um arquivo `.env` (CHAVE=valor) na raiz do projeto.

    Parsing simples, sem `python-dotenv` — suficiente para pares chave-valor.
    Retorna `default` se o arquivo ou a chave não existir.
    """
    env_path = _project_root() / ".env"
    if not env_path.is_file():
        return default
    for raw in env_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        name, _, value = line.partition("=")
        if name.strip() == key:
            return value.strip()
    return default


@dataclass(frozen=True)
class Config:
    """Parâmetros e caminhos do pipeline. Imutável; instancie com `Config()`."""

    project_root: Path = field(default_factory=_project_root)

    # Tamanho de k-mer por estágio (ver .paul/PLAN-reformulacao-genomica.md §1).
    kmer_size_species: int = 6  # assinatura genômica — equilíbrio de 4^k features
    kmer_size_amr: int = 15  # detecção de gene — k maior = mais específico

    # Limiares de decisão.
    species_confidence_threshold: float = 0.70  # abaixo disto: "desconhecida"
    amr_containment_threshold: float = 0.80  # acima disto: gene considerado presente

    # Sanidade: abaixo deste tamanho o input não é um genoma bacteriano
    # plausível — o estágio 1 não arrisca identificá-lo (genomas reais têm Mb).
    min_genome_length: int = 500_000

    # Reprodutibilidade (portado de config/constants.py::ModelSettings).
    random_seed: int = 42
    test_size: float = 0.2

    # Contato para a API do NCBI (lido de .env; ver Fase 3).
    ncbi_email: str = field(default_factory=lambda: _read_env_value("NCBI_EMAIL"))

    # Confirmação por BLAST (Fase 6). Quando True e `blastn` está no PATH (ou
    # em `blast_bin_dir`), os hits do k-mer são revalidados por alinhamento
    # antes do estágio 3b. Quando False ou BLAST ausente: warning honesto e
    # pipeline segue como na Fase 4.
    use_blast_confirmation: bool = True
    blast_min_identity: float = 80.0  # % identidade mínima no HSP
    blast_min_coverage: float = 80.0  # % do gene de referência coberto
    blast_max_evalue: float = 1e-30  # E-value máximo aceito
    # Pasta opcional com binários BLAST+ portable (ex.: tools/blast/bin). Se
    # vazia, o detector procura `blastn` no PATH via shutil.which. Lê de
    # `.env` quando definido, permitindo configuração por máquina.
    blast_bin_dir: str = field(default_factory=lambda: _read_env_value("BLAST_BIN_DIR"))

    # Detecção de mutação cromossômica (Fase 7 — Estágio 3c). Identidade
    # alta (~95%) é exigida para confiar que o HSP é o gene certo, não um
    # parálogo; cobertura de 80% garante alinhamento suficiente para
    # mapear o códon-alvo. Sem BLAST disponível ou banco de referência,
    # o detector emite warning honesto e devolve [].
    use_chromosomal_mutations: bool = True
    mutation_min_identity: float = 95.0  # % identidade do HSP para confiar
    mutation_min_coverage: float = 80.0  # % do gene de referência coberto

    # Triagem por imagem/observação de Gram (Estágio 0 — modo empírico). A
    # leitura do Gram é INFORMADA pelo usuário (sem ML); a regra mapeia
    # (gram, morfologia) -> diferencial + orientação empírica educacional.
    # Ver docs/METHOD.md. NUNCA infere espécie no grupo Gram-negativo nem R/S.
    use_image_triage: bool = True

    # --- caminhos derivados ------------------------------------------------
    @property
    def data_dir(self) -> Path:
        return self.project_root / "data"

    @property
    def reference_dir(self) -> Path:
        return self.data_dir / "reference"

    @property
    def samples_dir(self) -> Path:
        return self.data_dir / "samples"

    @property
    def genomes_dir(self) -> Path:
        return self.data_dir / "genomes"

    @property
    def models_dir(self) -> Path:
        return self.project_root / "models"

    @property
    def species_traits_path(self) -> Path:
        return self.reference_dir / "species_traits.yaml"

    @property
    def gram_triage_path(self) -> Path:
        return self.reference_dir / "gram_triage.yaml"

    @property
    def antibiotics_path(self) -> Path:
        return self.reference_dir / "antibiotics.yaml"

    @property
    def amr_genes_path(self) -> Path:
        return self.reference_dir / "amr_genes.yaml"

    @property
    def amr_sequences_path(self) -> Path:
        return self.reference_dir / "amr_sequences.fasta"

    @property
    def chromosomal_genes_path(self) -> Path:
        return self.reference_dir / "chromosomal_genes.fasta"

    @property
    def chromosomal_mutations_path(self) -> Path:
        return self.reference_dir / "chromosomal_mutations.yaml"

    @property
    def species_classifier_path(self) -> Path:
        return self.models_dir / "species_classifier.pkl"

    @property
    def species_metadata_path(self) -> Path:
        return self.models_dir / "species_metadata.json"

    @property
    def resistance_models_dir(self) -> Path:
        return self.models_dir / "resistance"
