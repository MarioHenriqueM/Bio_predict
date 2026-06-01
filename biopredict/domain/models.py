"""Modelo de domínio do BioPredict AI.

Enums e dataclasses que formam o contrato entre os estágios do pipeline.
Toda comunicação entre `genomics`, os três estágios e o orquestrador passa
por estes tipos — são a única fronteira pública entre os módulos.

As dataclasses são `frozen`: um resultado, depois de produzido, não muda.
A validação em `__post_init__` rejeita estados impossíveis (confiança fora
de [0, 1], genoma sem contigs) o mais cedo possível.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

# ---------------------------------------------------------------------------
# Enums — vocabulário fechado do domínio
# ---------------------------------------------------------------------------


class Morphology(Enum):
    """Morfologia básica da célula bacteriana."""

    COCCUS = "Coco"
    BACILLUS = "Bacilo"
    COCCOBACILLUS = "Cocobacilo"
    SPIRILLUM = "Espirilo"
    VIBRIO = "Víbrio"
    UNKNOWN = "Desconhecida"


class GramStain(Enum):
    """Resultado da coloração de Gram — reflete o tipo de parede celular."""

    POSITIVE = "Gram-positiva"
    NEGATIVE = "Gram-negativa"
    UNKNOWN = "Desconhecido"


class Phenotype(Enum):
    """Fenótipo de suscetibilidade a um antibiótico."""

    RESISTANT = "Resistente"
    SUSCEPTIBLE = "Sensível"
    UNKNOWN = "Indeterminado"


class Arrangement(Enum):
    """Arranjo celular observado no esfregaço de Gram.

    Sinal que o microbiologista usa: cocos em CACHO sugerem estafilococos; em
    CADEIA, estreptococos/enterococos; DIPLO, diplococos. No escopo fechado de
    6 espécies o arranjo só agrega no lado Gram-positivo — NÃO refina espécie
    dentro do grupo Gram-negativo (ver docs/LIMITATIONS.md).
    """

    CLUSTER = "Cacho"
    CHAIN = "Cadeia"
    DIPLO = "Diplococo"
    SINGLE = "Isolado"
    UNKNOWN = "Desconhecido"


# ---------------------------------------------------------------------------
# Dataclasses — contrato entre estágios
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class GenomeInput:
    """Genoma carregado de um arquivo FASTA, pronto para os estágios.

    `sequences` guarda cada contig como string de nucleotídeos em maiúsculas
    (alfabeto {A, C, G, T, N}). Um genoma montado costuma ter vários contigs.
    """

    source_path: str
    n_contigs: int
    total_length: int
    sequences: list[str]

    def __post_init__(self) -> None:
        if self.n_contigs < 1:
            raise ValueError("um genoma precisa de ao menos 1 contig")
        if self.total_length <= 0:
            raise ValueError("comprimento total do genoma deve ser positivo")
        if len(self.sequences) != self.n_contigs:
            raise ValueError(
                f"n_contigs={self.n_contigs} não bate com "
                f"{len(self.sequences)} sequências"
            )


@dataclass(frozen=True)
class SpeciesCall:
    """Resultado do estágio 1 — identificação de espécie.

    `species` é None quando o classificador não está treinado ou rejeitou a
    amostra. `is_confident` indica se `confidence` superou o limiar do config.
    """

    species: str | None
    confidence: float
    is_confident: bool

    def __post_init__(self) -> None:
        if not 0.0 <= self.confidence <= 1.0:
            raise ValueError(f"confidence fora de [0, 1]: {self.confidence}")


@dataclass(frozen=True)
class MorphologyCall:
    """Resultado do estágio 2 — morfologia e Gram.

    Derivado por lookup determinístico da espécie; `source` registra a
    procedência (qual tabela de referência, ou por que ficou desconhecido).
    """

    morphology: Morphology
    gram: GramStain
    source: str


@dataclass(frozen=True)
class AMRGeneHit:
    """Um gene de resistência adquirido detectado no genoma (estágio 3a).

    `containment` é a fração de k-mers do gene de referência encontrada no
    genoma — a medida de evidência da presença. `affects` lista os
    antibióticos que o gene compromete.

    Campos de confirmação por BLAST (Fase 6) são opcionais: ficam `None`
    quando a confirmação não rodou (BLAST ausente ou desabilitado), o que
    preserva o comportamento da Fase 4. `blast_identity` e `blast_coverage`
    estão em porcentagem (0–100).
    """

    gene_family: str
    containment: float
    affects: list[str]
    confirmed_by_blast: bool | None = None
    blast_identity: float | None = None
    blast_coverage: float | None = None

    def __post_init__(self) -> None:
        if not 0.0 <= self.containment <= 1.0:
            raise ValueError(f"containment fora de [0, 1]: {self.containment}")
        if self.blast_identity is not None and not 0.0 <= self.blast_identity <= 100.0:
            raise ValueError(f"blast_identity fora de [0, 100]: {self.blast_identity}")
        if self.blast_coverage is not None and not 0.0 <= self.blast_coverage <= 100.0:
            raise ValueError(f"blast_coverage fora de [0, 100]: {self.blast_coverage}")


@dataclass(frozen=True)
class ChromosomalMutation:
    """Uma mutação cromossômica detectada que confere resistência (estágio 3c).

    Substituição pontual num códon catalogado de um gene cromossômico —
    tipicamente `gyrA`/`parC` para fluoroquinolonas. `change` é a notação
    canônica `<AA_ref><posição><AA_mut>` (ex.: `S83L`). `evidence_score` é
    a identidade do melhor HSP BLAST do gene contra o genoma, em fração
    [0, 1]: confiança da detecção, não probabilidade estatística.

    Cobre apenas substituições; indel, frameshift e stop estão fora do
    escopo da Fase 7.
    """

    gene: str  # ex.: "gyrA", "parC"
    species: str  # espécie em que a mutação foi catalogada
    change: str  # ex.: "S83L"
    codon_position: int  # posição do códon (1-based)
    ref_aa: str  # AA da referência (wild-type)
    mut_aa: str  # AA detectado no genoma
    affects: list[str]  # antibióticos comprometidos
    evidence_score: float  # identidade do HSP, em [0, 1]

    def __post_init__(self) -> None:
        if not 0.0 <= self.evidence_score <= 1.0:
            raise ValueError(f"evidence_score fora de [0, 1]: {self.evidence_score}")
        if not self.affects:
            raise ValueError("mutação deve afetar ao menos 1 antibiótico")
        if self.codon_position < 1:
            raise ValueError(
                f"codon_position deve ser >= 1, recebido {self.codon_position}"
            )


@dataclass(frozen=True)
class ResistanceCall:
    """Predição de resistência a um antibiótico (estágio 3b).

    `probability` é a probabilidade estimada de resistência. `supporting_genes`
    e `supporting_mutations` expõem a evidência — os genes AMR adquiridos e
    as mutações cromossômicas que afetam este antibiótico — para o biólogo
    julgar o veredito, em vez de confiar numa caixa-preta.
    """

    antibiotic: str
    phenotype: Phenotype
    probability: float
    supporting_genes: list[str] = field(default_factory=list)
    supporting_mutations: list[str] = field(default_factory=list)

    def __post_init__(self) -> None:
        if not 0.0 <= self.probability <= 1.0:
            raise ValueError(f"probability fora de [0, 1]: {self.probability}")


# ---------------------------------------------------------------------------
# Modalidade de triagem por imagem (Estágio 0) — contratos paralelos
#
# Tipos da leitura de Gram INFORMADA pelo usuário. Reusam os enums Morphology
# e GramStain. NENHUM destes tipos referencia Phenotype: por construção, a
# triagem por imagem é incapaz de emitir veredito de resistência (R/S) — essa
# semântica pertence exclusivamente ao caminho genômico (Estágio 3).
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ImageAttachment:
    """Imagem de esfregaço anexada como EVIDÊNCIA (não fonte de inferência).

    A leitura do Gram é humana; a imagem é guardada para registro/exibição.
    """

    path: str | None
    mime: str
    width: int
    height: int

    def __post_init__(self) -> None:
        if self.width < 0 or self.height < 0:
            raise ValueError("dimensões da imagem não podem ser negativas")


@dataclass(frozen=True)
class GramObservation:
    """O que o microbiologista observou no esfregaço de Gram (entrada do E0).

    `image` é um anexo opcional de evidência — a inferência vem desta
    observação (reação de Gram, morfologia, arranjo), não da imagem.
    """

    gram: GramStain
    morphology: Morphology
    arrangement: Arrangement = Arrangement.UNKNOWN
    image: ImageAttachment | None = None


@dataclass(frozen=True)
class GramTriageCall:
    """Resultado do Estágio 0 — triagem a partir da observação de Gram.

    `compatible_species` é o DIFERENCIAL de patógenos do escopo compatíveis
    com (gram, morfologia) — nunca um único nome no grupo Gram-negativo, onde
    as espécies são indistinguíveis por Gram. `confidence` reflete a completude
    da observação, NÃO probabilidade de espécie. Não há campo de resistência.
    """

    gram: GramStain
    morphology: Morphology
    arrangement: Arrangement
    compatible_species: list[str]
    confidence: float
    source: str
    image: ImageAttachment | None = None

    def __post_init__(self) -> None:
        if not 0.0 <= self.confidence <= 1.0:
            raise ValueError(f"confidence fora de [0, 1]: {self.confidence}")
        # Invariante de honestidade: o grupo Gram-negativo é indistinguível por
        # Gram — jamais colapsar para uma única espécie.
        if self.gram is GramStain.NEGATIVE and len(self.compatible_species) < 2:
            raise ValueError(
                "triagem Gram-negativa deve listar >= 2 espécies compatíveis "
                f"(grupo indistinguível por Gram); recebido {self.compatible_species}"
            )


@dataclass(frozen=True)
class EmpiricalGuidance:
    """Orientação empírica EDUCACIONAL associada a um morfotipo (Estágio 0).

    Deliberadamente expressa em CLASSE/ESPECTRO de cobertura — nunca uma droga
    específica nem um veredito R/S (não reusa Phenotype). `not_considered`
    lista os insumos clínicos ausentes (sítio, gravidade, alergia, função
    renal, gestação, antibiograma local), deixando explícito que a orientação
    é ilustrativa, não prescrição.
    """

    spectrum_class: str
    rationale: str
    source_citation: str
    not_considered: list[str] = field(default_factory=list)
    tier: str = "educacional/ilustrativo"

    def __post_init__(self) -> None:
        if not self.spectrum_class:
            raise ValueError("spectrum_class não pode ser vazio")


@dataclass(frozen=True)
class CoherenceNote:
    """Comparação de uma dimensão observável entre as duas modalidades (híbrido).

    Compara APENAS Gram/morfologia. O valor do genoma é a morfologia ESPERADA
    por lookup da espécie (não uma observação de lâmina); a concordância no
    grupo Gram-negativo tem poder confirmatório nulo — registrado em `note`.
    Nunca cruza resistência genômica com orientação empírica.
    """

    dimension: str  # "Gram" ou "morfologia"
    genome_expected: str
    image_observed: str
    agree: bool
    note: str = ""


@dataclass(frozen=True)
class TriageResult:
    """Saída da modalidade de triagem por imagem (sozinha ou compondo o híbrido).

    Agrupa a triagem, a orientação empírica educacional, as notas de coerência
    (vazias quando não há genoma), os avisos e os disclaimers específicos da
    imagem. É retornado isolado no modo só-imagem e embutido em
    `PipelineResult.triage_result` no modo híbrido.
    """

    triage: GramTriageCall
    empirical_guidance: list[EmpiricalGuidance] = field(default_factory=list)
    coherence: list[CoherenceNote] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    disclaimer: str = ""
    next_step_required: str = ""
    clinical_use_prohibited: bool = True


@dataclass(frozen=True)
class PipelineResult:
    """Saída completa do pipeline para um genoma.

    Agrega os resultados dos três estágios genômicos, o disclaimer obrigatório
    e os avisos acumulados. `triage_result` é opcional e só é preenchido no
    modo híbrido (genoma + observação de Gram) — o default `None` preserva o
    contrato do caminho genômico puro.
    """

    genome: GenomeInput
    species: SpeciesCall
    morphology: MorphologyCall
    amr_hits: list[AMRGeneHit]
    chromosomal_mutations: list[ChromosomalMutation]
    resistance: list[ResistanceCall]
    disclaimer: str
    warnings: list[str] = field(default_factory=list)
    triage_result: TriageResult | None = None
