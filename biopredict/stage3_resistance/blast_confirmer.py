"""Estágio 3a' — confirmação dos hits AMR por alinhamento BLAST+.

Segunda camada do estágio 3 (Fase 6). O detector de k-mer
(`amr_detector.py`) é rápido e generoso; este módulo revalida cada hit
candidato alinhando o genoma contra o mesmo banco de referência
(`amr_sequences.fasta`) com BLAST+. Hits que não atingem identidade e
cobertura mínimas são marcados como não-confirmados — o predictor de
resistência os ignora.

Sem BLAST instalado (ou com a flag `use_blast_confirmation=False`), o
módulo emite um warning honesto e passa os hits adiante inalterados —
comportamento equivalente ao da Fase 4. Falha honesta é a convenção do
pipeline.
"""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from dataclasses import replace
from pathlib import Path

from biopredict.core.config import Config
from biopredict.core.logger import get_logger
from biopredict.domain.models import AMRGeneHit, GenomeInput

_log = get_logger("stage3.blast_confirmer")


class BLASTConfirmer:
    """Confirma hits do detector k-mer por alinhamento BLAST+."""

    def __init__(self, config: Config) -> None:
        self.config = config
        self.warnings: list[str] = []
        self.blastn = self._find_executable("blastn")
        self.makeblastdb = self._find_executable("makeblastdb")

    def _find_executable(self, name: str) -> str | None:
        """Procura um binário em `blast_bin_dir` (se setado), senão no PATH.

        Caminhos relativos em `blast_bin_dir` são resolvidos contra a raiz do
        projeto — assim o config funciona seja qual for o CWD.
        """
        if self.config.blast_bin_dir:
            base = Path(self.config.blast_bin_dir)
            if not base.is_absolute():
                base = self.config.project_root / base
            for candidate in (base / f"{name}.exe", base / name):
                if candidate.is_file():
                    return str(candidate)
        return shutil.which(name)

    def is_available(self) -> bool:
        """True se BLAST+ pode ser executado pelo confirmer."""
        return bool(self.blastn and self.makeblastdb)

    def confirm(
        self, genome: GenomeInput, candidates: list[AMRGeneHit]
    ) -> list[AMRGeneHit]:
        """Devolve os candidatos com campos de BLAST preenchidos.

        Quando a confirmação não pode rodar (flag desabilitada, BLAST
        ausente, banco de referência ausente, lista vazia), devolve a lista
        original — os campos `confirmed_by_blast` ficam None e o predictor
        opera no modo Fase 4 (sem filtro).
        """
        self.warnings = []
        if not self.config.use_blast_confirmation:
            return candidates
        if not candidates:
            return candidates
        if not self.is_available():
            self.warnings.append(
                "Estágio 3a': BLAST+ não disponível (blastn/makeblastdb "
                "ausente do PATH e de blast_bin_dir). Hits do k-mer não "
                "foram confirmados por alinhamento. Instale BLAST+ para "
                "reduzir o falso positivo (ver docs/INSTALL.md)."
            )
            return candidates

        ref_path = self.config.amr_sequences_path
        if not ref_path.is_file():
            self.warnings.append(
                f"Estágio 3a': banco de referência AMR ausente em "
                f"{ref_path} — sem confirmação por BLAST."
            )
            return candidates

        try:
            with tempfile.TemporaryDirectory(prefix="biopredict_blast_") as tmp:
                tmp_path = Path(tmp)
                genome_fa = tmp_path / "genome.fa"
                self._write_genome_fasta(genome, genome_fa)
                db_prefix = tmp_path / "amr_db"
                self._make_blast_db(ref_path, db_prefix)
                rows = self._run_blastn(genome_fa, db_prefix)
        except subprocess.CalledProcessError as exc:
            self.warnings.append(
                f"Estágio 3a': BLAST falhou ({exc.returncode}); hits não "
                f"foram confirmados. stderr: {exc.stderr.strip()[:200]}"
            )
            return candidates

        best = self._best_hsp_per_family(rows)
        return self._apply_confirmation(candidates, best)

    @staticmethod
    def _write_genome_fasta(genome: GenomeInput, dest: Path) -> None:
        """Materializa o genoma carregado num FASTA temporário para o blastn."""
        with open(dest, "w", encoding="utf-8") as f:
            for i, contig in enumerate(genome.sequences):
                f.write(f">contig_{i}\n{contig}\n")

    def _make_blast_db(self, ref: Path, prefix: Path) -> None:
        """Cria o índice BLAST do banco de referência sob demanda."""
        cmd = [
            self.makeblastdb,
            "-in",
            str(ref),
            "-dbtype",
            "nucl",
            "-out",
            str(prefix),
        ]
        subprocess.run(cmd, check=True, capture_output=True, text=True)
        _log.info("indice BLAST construido em %s", prefix)

    def _run_blastn(
        self, query: Path, db_prefix: Path
    ) -> list[tuple[str, float, int, int, float]]:
        """Roda blastn e devolve as linhas tabulares parseadas."""
        cmd = [
            self.blastn,
            "-query",
            str(query),
            "-db",
            str(db_prefix),
            "-outfmt",
            "6 sseqid pident length slen evalue",
            "-evalue",
            f"{self.config.blast_max_evalue:.0e}",
            "-max_target_seqs",
            "10000",
        ]
        result = subprocess.run(cmd, check=True, capture_output=True, text=True)
        rows: list[tuple[str, float, int, int, float]] = []
        for line in result.stdout.splitlines():
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            try:
                rows.append(
                    (
                        parts[0],
                        float(parts[1]),
                        int(parts[2]),
                        int(parts[3]),
                        float(parts[4]),
                    )
                )
            except ValueError:
                continue
        _log.info("blastn: %d HSP(s) acima de e-value", len(rows))
        return rows

    @staticmethod
    def _best_hsp_per_family(
        rows: list[tuple[str, float, int, int, float]],
    ) -> dict[str, tuple[float, float]]:
        """Para cada família, o melhor HSP -> (identidade, cobertura) em %.

        Ordena por identidade desc, cobertura desc — o HSP mais convincente
        de cada família vira o "veredito" do alinhamento. Cobertura é
        `length / slen * 100`, ou seja, fração do gene de referência coberta
        pelo alinhamento — esta é a métrica que detecta pseudogenes
        truncados.
        """
        best: dict[str, tuple[float, float]] = {}
        for sseqid, pident, length, slen, _evalue in rows:
            family = sseqid.split("|", 1)[0]
            if slen <= 0:
                continue
            coverage = min(100.0, length / slen * 100.0)
            prev = best.get(family)
            if prev is None or (pident, coverage) > prev:
                best[family] = (pident, coverage)
        return best

    def _apply_confirmation(
        self,
        candidates: list[AMRGeneHit],
        best: dict[str, tuple[float, float]],
    ) -> list[AMRGeneHit]:
        """Aplica os limiares aos candidatos e produz a lista confirmada."""
        min_id = self.config.blast_min_identity
        min_cov = self.config.blast_min_coverage
        out: list[AMRGeneHit] = []
        for hit in candidates:
            stat = best.get(hit.gene_family)
            if stat is None:
                out.append(
                    replace(
                        hit,
                        confirmed_by_blast=False,
                        blast_identity=0.0,
                        blast_coverage=0.0,
                    )
                )
                continue
            ident, cov = stat
            confirmed = ident >= min_id and cov >= min_cov
            out.append(
                replace(
                    hit,
                    confirmed_by_blast=confirmed,
                    blast_identity=ident,
                    blast_coverage=cov,
                )
            )
        return out
