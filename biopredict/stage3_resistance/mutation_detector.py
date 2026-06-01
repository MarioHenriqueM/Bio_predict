"""Estágio 3c — detecção de mutação cromossômica por alinhamento BLAST.

Diferente do Estágio 3a (genes AMR adquiridos), aqui o gene **já está no
genoma** e a resistência vem de uma substituição pontual num códon
catalogado — tipicamente `gyrA`/`parC` para fluoroquinolonas. O detector:

1. Alinha as sequências de referência do gene (`chromosomal_genes.fasta`)
   contra o genoma com `blastn`.
2. Para cada gene catalogado na espécie identificada, pega o melhor HSP.
3. Para cada mutação no catálogo (ex.: `gyrA S83L`), extrai o códon
   correspondente do alinhamento, traduz, compara com o AA mutante.
4. Reporta uma `ChromosomalMutation` quando bate.

Sem `blastn`, sem catálogo, sem espécie identificada, ou gene não
alinhado com identidade suficiente: warning honesto + lista vazia.
Mesma convenção dos estágios 3a/3a'.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import yaml

from biopredict.core.config import Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import ChromosomalMutation, GenomeInput

_log = get_logger("stage3.mutation_detector")


# Tabela genética padrão (NCBI translation table 1; idêntica à 11 para os
# códons que importam aqui — sem stop codons no meio dos genes alvo).
_GENETIC_CODE: dict[str, str] = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}


def translate_codon(codon: str) -> str | None:
    """Traduz um códon de 3 nt para o aminoácido (1 letra), ou None.

    Devolve `None` para códon com tamanho errado, com base ambígua (N) ou
    com base não-ACGT. Stop codon retorna `*` — o chamador trata.
    """
    if len(codon) != 3:
        return None
    codon = codon.upper()
    return _GENETIC_CODE.get(codon)


@dataclass(frozen=True)
class _HSP:
    """Um HSP do blastn relevante para a busca de mutação."""

    qseqid: str
    sseqid: str
    pident: float
    length: int
    qstart: int
    qend: int
    sstart: int
    send: int
    sseq: str  # subject (referência) alinhado, com gaps
    qseq: str  # query (genoma) alinhado, com gaps


def extract_codon_from_alignment(hsp: _HSP, codon_position: int) -> str | None:
    """Extrai o códon na `codon_position` (1-based, em AA) da query do HSP.

    Estratégia:
    - Posição nt no subject (1-based): `(codon_position - 1) * 3 + 1`.
    - Subject vai sempre em forward no BLAST (`sstart < send`); o HSP
      cobre `[sstart, send]`. Se a posição-alvo cai fora desse range,
      o HSP não cobre o códon.
    - Percorre `sseq`/`qseq` em paralelo, contando nt não-gap no subject
      até atingir a posição-alvo, e extrai os 3 nt correspondentes na
      query (pulando gaps na query). Se houver gap na query exatamente
      sobre o códon-alvo, retorna None — não há nt observável.
    """
    target_start = (codon_position - 1) * 3 + 1
    target_end = target_start + 2
    if hsp.sstart > hsp.send:
        # BLAST normalmente coloca subject em forward; suporte defensivo:
        # se vier reverse, descarta — não é o caso esperado para genes
        # cromossômicos de referência alinhados contra contigs do genoma.
        return None
    if target_end < hsp.sstart or target_start > hsp.send:
        return None

    subj_pos = hsp.sstart  # próxima posição (1-based) no subject real
    collected: list[str] = []
    # `sseq`/`qseq` do blastn têm o mesmo tamanho do alinhamento, sempre —
    # `strict=True` falharia ruidosamente se essa invariante for violada.
    for s_char, q_char in zip(hsp.sseq, hsp.qseq, strict=True):
        if s_char == "-":
            # Inserção na query relativa ao subject — não avança subj_pos.
            continue
        # Posição atual do subject = subj_pos. Se está no range alvo,
        # registra o nt da query correspondente.
        if target_start <= subj_pos <= target_end:
            if q_char == "-":
                return None  # gap na query bem no códon-alvo
            collected.append(q_char.upper())
        subj_pos += 1
        if subj_pos > target_end:
            break
    if len(collected) != 3:
        return None
    return "".join(collected)


def parse_blast_tsv(stdout: str) -> list[_HSP]:
    """Parseia o output do blastn em formato customizado deste módulo."""
    rows: list[_HSP] = []
    for line in stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 10:
            continue
        try:
            rows.append(
                _HSP(
                    qseqid=parts[0],
                    sseqid=parts[1],
                    pident=float(parts[2]),
                    length=int(parts[3]),
                    qstart=int(parts[4]),
                    qend=int(parts[5]),
                    sstart=int(parts[6]),
                    send=int(parts[7]),
                    sseq=parts[8],
                    qseq=parts[9],
                )
            )
        except ValueError:
            continue
    return rows


def best_hsp_for(rows: list[_HSP], gene: str, species: str) -> _HSP | None:
    """Devolve o HSP de maior identidade para a referência `gene|species|*`.

    O FASTA de referência usa headers `>gene|Especie_com_underscores|...`.
    Comparação tolera espaço/underscore e ignora caixa.
    """
    species_key = species.replace(" ", "_").lower()
    gene_key = gene.lower()
    best: _HSP | None = None
    for hsp in rows:
        parts = hsp.sseqid.split("|")
        if len(parts) < 2:
            continue
        ref_gene = parts[0].lower()
        ref_species = parts[1].replace(" ", "_").lower()
        if ref_gene != gene_key or ref_species != species_key:
            continue
        if best is None or hsp.pident > best.pident:
            best = hsp
    return best


class ChromosomalMutationDetector:
    """Detecta mutações cromossômicas catalogadas (estágio 3c)."""

    def __init__(self, config: Config) -> None:
        self.config = config
        self.warnings: list[str] = []
        self.blastn = self._find_executable("blastn")
        self._catalog = self._load_catalog()

    def _find_executable(self, name: str) -> str | None:
        """Procura um binário em `blast_bin_dir` (se setado) ou no PATH.

        Paths relativos resolvem contra `project_root` — espelha a lógica
        do `BLASTConfirmer`.
        """
        if self.config.blast_bin_dir:
            base = Path(self.config.blast_bin_dir)
            if not base.is_absolute():
                base = self.config.project_root / base
            for candidate in (base / f"{name}.exe", base / name):
                if candidate.is_file():
                    return str(candidate)
        return shutil.which(name)

    def _load_catalog(self) -> dict[str, dict[str, dict[str, dict]]]:
        """Lê o YAML de mutações catalogadas. Estrutura:
        `{ "Especie": { "gene": { "S83L": {meta} } } }`.
        Devolve `{}` se o arquivo não existir (validação fica em `detect`).
        """
        path = self.config.chromosomal_mutations_path
        if not path.is_file():
            return {}
        with open(path, encoding="utf-8") as f:
            data = yaml.safe_load(f) or {}
        return data.get("mutations", {})

    def detect(
        self, genome: GenomeInput, species: str | None
    ) -> list[ChromosomalMutation]:
        """Devolve a lista de mutações cromossômicas detectadas no genoma.

        Convenção de falha honesta: qualquer condição que impede a busca
        emite warning em `self.warnings` e devolve []. Nunca finge um
        resultado.
        """
        self.warnings = []
        if not self.config.use_chromosomal_mutations:
            return []
        if species is None:
            self.warnings.append(
                "Estágio 3c: espécie não identificada — sem busca de "
                "mutações cromossômicas (catálogo é por espécie)."
            )
            return []
        if not self._catalog:
            self.warnings.append(
                f"Estágio 3c: catálogo de mutações ausente em "
                f"{self.config.chromosomal_mutations_path} — sem busca."
            )
            return []
        species_catalog = self._catalog.get(species, {})
        if not species_catalog:
            # Espécie reconhecida mas sem mutações curadas — não é erro
            # (o catálogo cobre só algumas das 6).
            return []
        ref_path = self.config.chromosomal_genes_path
        if not ref_path.is_file():
            self.warnings.append(
                f"Estágio 3c: banco de genes de referência ausente em "
                f"{ref_path} — sem busca. Rode "
                "`python -m biopredict.stage3_resistance.download_chromosomal` "
                "para baixar."
            )
            return []
        if not self.blastn:
            self.warnings.append(
                "Estágio 3c: BLAST+ não disponível (blastn ausente do "
                "PATH e de blast_bin_dir) — sem busca de mutações."
            )
            return []

        try:
            rows = self._run_blast(genome, ref_path)
        except subprocess.CalledProcessError as exc:
            self.warnings.append(
                f"Estágio 3c: BLAST falhou ({exc.returncode}); sem "
                f"detecção de mutações. stderr: {exc.stderr.strip()[:200]}"
            )
            return []

        return self._scan_catalog(rows, species, species_catalog)

    def _run_blast(self, genome: GenomeInput, ref_path: Path) -> list[_HSP]:
        """Roda blastn com referência como query, genoma como subject.

        Decisão: gene como **query** (menor) e genoma como **subject**
        (maior) é a configuração mais barata para BLAST quando o subject
        é varrido localmente. Para extrair o códon, no entanto, queremos
        as coordenadas relativas ao **gene** (o catálogo é por posição
        no gene). Por isso aqui invertemos: gene de referência vira o
        *subject* (db) e os contigs do genoma viram a *query*. Assim
        `sstart`/`send` ficam no espaço de coordenadas do gene.
        """
        with tempfile.TemporaryDirectory(prefix="biopredict_mut_") as tmp:
            tmp_path = Path(tmp)
            genome_fa = tmp_path / "genome.fa"
            with open(genome_fa, "w", encoding="utf-8") as f:
                for i, contig in enumerate(genome.sequences):
                    f.write(f">contig_{i}\n{contig}\n")

            db_prefix = tmp_path / "genes_db"
            subprocess.run(
                [
                    self._find_executable("makeblastdb") or "makeblastdb",
                    "-in",
                    str(ref_path),
                    "-dbtype",
                    "nucl",
                    "-out",
                    str(db_prefix),
                ],
                check=True,
                capture_output=True,
                text=True,
            )

            outfmt = "6 qseqid sseqid pident length qstart qend sstart send sseq qseq"
            result = subprocess.run(
                [
                    self.blastn,
                    "-query",
                    str(genome_fa),
                    "-db",
                    str(db_prefix),
                    "-outfmt",
                    outfmt,
                    "-evalue",
                    "1e-30",
                    "-max_target_seqs",
                    "100",
                ],
                check=True,
                capture_output=True,
                text=True,
            )
        rows = parse_blast_tsv(result.stdout)
        _log.info("blastn (3c): %d HSP(s) acima de e-value", len(rows))
        return rows

    def _scan_catalog(
        self,
        rows: list[_HSP],
        species: str,
        species_catalog: dict[str, dict[str, dict]],
    ) -> list[ChromosomalMutation]:
        """Para cada gene do catálogo, verifica as mutações catalogadas."""
        mutations: list[ChromosomalMutation] = []
        min_id = self.config.mutation_min_identity
        for gene, expected in species_catalog.items():
            best = best_hsp_for(rows, gene, species)
            if best is None or best.pident < min_id:
                continue
            for change, meta in expected.items():
                codon_pos = int(meta["codon_position"])
                observed = extract_codon_from_alignment(best, codon_pos)
                if observed is None:
                    continue
                observed_aa = translate_codon(observed)
                if observed_aa is None:
                    continue
                if observed_aa == meta["mut_aa"]:
                    mutations.append(
                        ChromosomalMutation(
                            gene=gene,
                            species=species,
                            change=change,
                            codon_position=codon_pos,
                            ref_aa=meta["ref_aa"],
                            mut_aa=observed_aa,
                            affects=list(meta.get("affects", [])),
                            evidence_score=round(best.pident / 100.0, 4),
                        )
                    )
        return mutations
