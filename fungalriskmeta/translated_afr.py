from __future__ import annotations

import csv
import gzip
import logging
import os
import re
import shutil
import subprocess
import tempfile
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path
from types import MappingProxyType
from typing import NamedTuple, Mapping
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Tuple

from .amr_evidence import resistance_evidence_weight
from .engineered_model import normalize_engineered_model

DIAMOND_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qseq_translated",
    "sseq",
]

STRICT_MIN_PIDENT = 80.0
STRICT_MIN_ALIGNMENT_AA = 30
STRICT_MIN_BITSCORE = 50.0
NEAR_BEST_PERCENT = 5.0

HIT_HEADER = [
    "sample",
    "read_id",
    "fragment_id",
    "target_id",
    "species",
    "gene",
    "accession",
    "aa_position",
    "aa_ref",
    "aa_alt",
    "mutation_group",
    "observed_aa",
    "subject_aa",
    "drug",
    "drug_class",
    "drug_usage",
    "engineered_model",
    "resistance_score",
    "susceptibility_score",
    "resistance_evidence_weight",
    "genetic_code",
    "pident",
    "alignment_length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "near_best_pass",
    "strict_filter_pass",
    "alignment_file",
]

SUMMARY_HEADER = [
    "sample",
    "mutation_group",
    "species",
    "possible_taxa",
    "gene",
    "accession",
    "target_id",
    "possible_target_ids",
    "aa_position",
    "aa_ref",
    "aa_alt",
    "drug",
    "drug_class",
    "drug_usage",
    "engineered_model",
    "resistance_score",
    "resistance_evidence_weight",
    "support_fragments",
    "best_pident",
    "best_alignment_length",
    "best_bitscore",
    "genetic_code",
]

DRUG_SUMMARY_HEADER = [
    "sample",
    "drug_class",
    "drug_usage",
    "drug",
    "summed_support_fragments",
    "mutation_count",
    "max_evidence_weight",
]


def _require_tool(name: str, override: Optional[str] = None) -> str:
    if override:
        path = Path(override)
        if path.exists() and os.access(path, os.X_OK):
            return str(path)
        raise RuntimeError(f"Configured tool '{override}' is not executable.")
    env_value = os.environ.get(name.upper())
    if env_value:
        path = Path(env_value)
        if path.exists() and os.access(path, os.X_OK):
            return str(path)
    path = shutil.which(name)
    if not path:
        raise RuntimeError(f"Required tool '{name}' not found in PATH.")
    return path


def _to_int(value: object, default: int = 0) -> int:
    try:
        text = str(value).strip()
        if not text or text.upper() in {"NA", "NAN", "NONE"}:
            return default
        return int(float(text))
    except (TypeError, ValueError):
        return default


def _to_float(value: object, default: float = 0.0) -> float:
    try:
        text = str(value).strip()
        if not text or text.upper() in {"NA", "NAN", "NONE"}:
            return default
        return float(text)
    except (TypeError, ValueError):
        return default


def normalize_fragment_id(read_id: object) -> str:
    """Collapse mate-specific read suffixes while preserving the original read name."""
    value = str(read_id or "NA").strip().split()[0]
    return re.sub(r"/(?:1|2)$", "", value)


def mutation_group_id(row: Dict[str, object]) -> str:
    """Read the curated group; do not infer cross-target coordinates at runtime."""
    curated = str(row.get("mutation_group") or "").strip()
    if not curated or curated.upper() == "NA":
        raise ValueError(f"Missing curated mutation_group for target {row.get('target_id', 'NA')}; use the curated AFR database")
    return curated


def _read_end_key(hit: Dict[str, object]) -> Tuple[str, str]:
    alignment_name = Path(str(hit.get("alignment_file") or "")).name
    match = re.search(r"\.(R1|R2|SE)\.blastx\.tsv$", alignment_name)
    mate = match.group(1) if match else alignment_name or "SE"
    return normalize_fragment_id(hit.get("read_id")), mate


def load_manifest(path: Path) -> Dict[str, Dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"Target manifest not found: {path}")
    records: Dict[str, Dict[str, str]] = {}
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            target_id = (row.get("target_id") or "").strip()
            if target_id:
                records[target_id] = row
    return records


def load_mutations(path: Path) -> Dict[str, List[Dict[str, str]]]:
    if not path.exists():
        raise FileNotFoundError(f"Protein mutation table not found: {path}")
    by_target: Dict[str, List[Dict[str, str]]] = defaultdict(list)
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            target_id = (row.get("target_id") or "").strip()
            aa_ref = (row.get("aa_ref") or "").strip().upper()
            aa_alt = (row.get("aa_alt") or "").strip().upper()
            if aa_ref and aa_alt and aa_ref == aa_alt:
                continue
            if target_id:
                row["mutation_group"] = mutation_group_id(row)
                by_target[target_id].append(row)
    return by_target


class AFRReferences(NamedTuple):
    """Read-only annotation tables shared by samples within one batch."""
    manifest: Mapping
    mutations_by_target: Mapping


def load_afr_references(db_dir: Path) -> AFRReferences:
    manifest = load_manifest(db_dir / "species_gene_manifest.tsv")
    mutations = load_mutations(db_dir / "protein_mutations.tsv")
    return AFRReferences(
        MappingProxyType({key: MappingProxyType(row) for key, row in manifest.items()}),
        MappingProxyType({key: tuple(MappingProxyType(row) for row in rows)
                          for key, rows in mutations.items()}),
    )


def available_genetic_codes(manifest: Dict[str, Dict[str, str]]) -> List[str]:
    codes = sorted({str(row.get("genetic_code", "")).strip() for row in manifest.values() if row.get("genetic_code")})
    return [code for code in codes if code.upper() != "NA"]


def ensure_diamond_db(protein_faa: Path, db_path: Path, force: bool = False,
                      diamond_bin: Optional[str] = None) -> Path:
    """Build a DIAMOND index at an explicit output path, leaving references untouched."""
    if db_path.is_file() and not force:
        return db_path
    diamond = _require_tool("diamond", override=diamond_bin)
    if not protein_faa.is_file():
        raise FileNotFoundError(f"Protein target FASTA not found: {protein_faa}")
    db_path.parent.mkdir(parents=True, exist_ok=True)
    command = [diamond, "makedb", "--in", str(protein_faa), "--db", str(db_path.with_suffix(""))]
    with db_path.with_suffix(".makedb.log").open("w") as log:
        log.write("$ " + " ".join(command) + "\n")
        log.flush()
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    if not db_path.is_file():
        raise RuntimeError(f"DIAMOND makedb finished but did not create {db_path}")
    return db_path


def _is_fastq_path(path: Path) -> bool:
    suffixes = [suffix.lower() for suffix in path.suffixes]
    return ".fastq" in suffixes or ".fq" in suffixes


def _open_sequence_text(path: Path) -> Iterator[str]:
    if path.suffix.lower() == ".gz":
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            yield from handle
    else:
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            yield from handle


def convert_fastq_to_fasta(fastq_path: Path, fasta_path: Path) -> int:
    records = 0
    with fasta_path.open("w", encoding="utf-8", newline="") as out_handle:
        lines = iter(_open_sequence_text(fastq_path))
        while True:
            try:
                header = next(lines)
            except StopIteration:
                break
            seq = next(lines, None)
            plus = next(lines, None)
            qual = next(lines, None)
            line_no = records * 4 + 1
            if seq is None or plus is None or qual is None:
                raise ValueError(f"Incomplete FASTQ record in {fastq_path} near line {line_no}")
            header = header.rstrip("\r\n")
            seq = seq.rstrip("\r\n")
            plus = plus.rstrip("\r\n")
            qual = qual.rstrip("\r\n")
            if not header.startswith("@"):
                raise ValueError(f"Invalid FASTQ header in {fastq_path} near line {line_no}: {header[:80]}")
            if not plus.startswith("+"):
                raise ValueError(f"Invalid FASTQ separator in {fastq_path} near line {line_no + 2}: {plus[:80]}")
            if not seq:
                raise ValueError(f"Empty FASTQ sequence in {fastq_path} near line {line_no + 1}")
            if len(qual) < len(seq):
                raise ValueError(
                    f"FASTQ quality shorter than sequence in {fastq_path} near line {line_no}: "
                    f"{len(qual)} < {len(seq)}"
                )
            read_id = header[1:].split()[0] or f"read_{records + 1}"
            out_handle.write(f">{read_id}\n{seq}\n")
            records += 1
    if records == 0:
        raise ValueError(f"No FASTQ records found in {fastq_path}")
    return records


@contextmanager
def _diamond_query_paths(reads: Sequence[Path], outdir: Path, sample: str) -> Iterator[List[Path]]:
    if not any(_is_fastq_path(path) for path in reads):
        yield [Path(path) for path in reads]
        return
    tmp_parent = outdir / "tmp"
    tmp_parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"{sample}.diamond_query.", dir=tmp_parent) as tmp_dir:
        converted: List[Path] = []
        for idx, path in enumerate(reads, start=1):
            if _is_fastq_path(path):
                fasta_path = Path(tmp_dir) / f"{sample}.R{idx}.fa"
                convert_fastq_to_fasta(path, fasta_path)
                converted.append(fasta_path)
            else:
                converted.append(Path(path))
        yield converted


def run_diamond_blastx(
    reads: Sequence[Path],
    diamond_db: Path,
    outdir: Path,
    sample: str,
    genetic_code: str,
    threads: int,
    min_orf: int,
    min_query_cover: float,
    min_pident: float,
    evalue: str,
    near_best_percent: float = NEAR_BEST_PERCENT,
    diamond_bin: Optional[str] = None,
) -> List[Path]:
    diamond = _require_tool("diamond", override=diamond_bin)
    alignment_dir = outdir / "alignments"
    alignment_dir.mkdir(parents=True, exist_ok=True)
    outputs: List[Path] = []
    db_prefix = diamond_db.with_suffix("") if diamond_db.suffix == ".dmnd" else diamond_db
    for idx, reads_path in enumerate(reads, start=1):
        suffix = f"R{idx}" if len(reads) > 1 else "SE"
        out_path = alignment_dir / f"{sample}.gencode{genetic_code}.{suffix}.blastx.tsv"
        cmd = [
            diamond,
            "blastx",
            "-d",
            str(db_prefix),
            "-q",
            str(reads_path),
            "-o",
            str(out_path),
            "--threads",
            str(threads),
            "--min-orf",
            str(min_orf),
            "--query-gencode",
            str(genetic_code),
            "--query-cover",
            str(min_query_cover),
            "--id",
            str(min_pident),
            "--evalue",
            str(evalue),
            "--top",
            str(near_best_percent),
            "--strand",
            "both",
            "--outfmt",
            "6",
            *DIAMOND_COLUMNS,
            "--masking",
            "0",
            "--quiet",
        ]
        subprocess.run(cmd, check=True)
        outputs.append(out_path)
    return outputs


def _aligned_residues(
    sstart: int,
    send: int,
    qseq_translated: str,
    sseq: str,
) -> Dict[int, Tuple[str, str]]:
    """Map reference coordinates once for each gapped alignment, in either direction."""
    step = 1 if send >= sstart else -1
    subject_pos = sstart
    residues = {}
    for q_aa, s_aa in zip(qseq_translated, sseq):
        if s_aa != "-":
            residues[subject_pos] = (q_aa, s_aa)
            subject_pos += step
    return residues


def parse_alignment_hits(
    alignment_files: Sequence[Path],
    mutations_by_target: Dict[str, List[Dict[str, str]]],
    manifest: Dict[str, Dict[str, str]],
    sample: str,
    genetic_code: Optional[str] = None,
) -> List[Dict[str, object]]:
    hits: List[Dict[str, object]] = []
    for alignment_file in alignment_files:
        if not alignment_file.exists():
            continue
        with alignment_file.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, fieldnames=DIAMOND_COLUMNS, delimiter="\t")
            for aln in reader:
                target_id = (aln.get("sseqid") or "").strip()
                if target_id not in mutations_by_target:
                    continue
                target_meta = manifest.get(target_id, {})
                target_code = str(target_meta.get("genetic_code", "")).strip()
                if genetic_code and target_code and target_code != str(genetic_code):
                    continue
                sstart = _to_int(aln.get("sstart"))
                send = _to_int(aln.get("send"))
                qseq = aln.get("qseq_translated") or ""
                sseq = aln.get("sseq") or ""
                residues = _aligned_residues(sstart, send, qseq, sseq)
                for mutation in mutations_by_target[target_id]:
                    evidence_weight = resistance_evidence_weight(
                        mutation.get("resistance_score"),
                        mutation.get("susceptibility_score"),
                    )
                    if evidence_weight is None:
                        continue
                    aa_position = _to_int(mutation.get("aa_position"))
                    aa_ref = (mutation.get("aa_ref") or "").strip()
                    aa_alt = (mutation.get("aa_alt") or "").strip()
                    observed = residues.get(aa_position)
                    if observed is None:
                        continue
                    observed_aa, subject_aa = observed
                    if observed_aa != aa_alt:
                        continue
                    if aa_ref and subject_aa not in {aa_ref, "-"}:
                        logging.getLogger("fungalriskmeta.translated_afr").debug(
                            "Subject AA mismatch at %s:%s, expected %s observed %s",
                            target_id,
                            aa_position,
                            aa_ref,
                            subject_aa,
                        )
                    drug = (mutation.get("drug") or "NA").strip()
                    hits.append(
                        {
                            "sample": sample,
                            "read_id": aln.get("qseqid", "NA"),
                            "fragment_id": normalize_fragment_id(aln.get("qseqid", "NA")),
                            "target_id": target_id,
                            "species": mutation.get("species", target_meta.get("species", "NA")),
                            "gene": mutation.get("gene", target_meta.get("gene", "NA")),
                            "accession": mutation.get("accession", target_meta.get("accession", "NA")),
                            "aa_position": aa_position,
                            "aa_ref": aa_ref,
                            "aa_alt": aa_alt,
                            "mutation_group": mutation_group_id(mutation),
                            "observed_aa": observed_aa,
                            "subject_aa": subject_aa,
                            "drug": drug,
                            "drug_class": str(mutation.get("drug_class") or "NA").strip() or "NA",
                            "drug_usage": str(mutation.get("drug_usage") or "NA").strip() or "NA",
                            "engineered_model": str(normalize_engineered_model(mutation.get("engineered_model"))).lower(),
                            "resistance_score": mutation.get("resistance_score", "NA"),
                            "susceptibility_score": mutation.get("susceptibility_score", "NA"),
                            "resistance_evidence_weight": f"{evidence_weight:.3f}",
                            "genetic_code": target_code or genetic_code or "NA",
                            "pident": aln.get("pident", "NA"),
                            "alignment_length": aln.get("length", "NA"),
                            "qstart": aln.get("qstart", "NA"),
                            "qend": aln.get("qend", "NA"),
                            "sstart": aln.get("sstart", "NA"),
                            "send": aln.get("send", "NA"),
                            "evalue": aln.get("evalue", "NA"),
                            "bitscore": aln.get("bitscore", "NA"),
                            "alignment_file": str(alignment_file),
                        }
                    )
    return hits


def _passes_strict_filter(
    hit: Dict[str, object],
    min_pident: float,
    min_alignment_aa: int,
    min_bitscore: float,
) -> bool:
    return (
        _to_float(hit.get("pident")) >= min_pident
        and _to_int(hit.get("alignment_length")) >= min_alignment_aa
        and _to_float(hit.get("bitscore")) >= min_bitscore
    )


def summarize_hits(
    hits: Sequence[Dict[str, object]],
    sample: str,
    strict_min_pident: float = STRICT_MIN_PIDENT,
    strict_min_alignment_aa: int = STRICT_MIN_ALIGNMENT_AA,
    strict_min_bitscore: float = STRICT_MIN_BITSCORE,
    near_best_percent: float = NEAR_BEST_PERCENT,
) -> Tuple[List[Dict[str, object]], List[Dict[str, object]]]:
    if not 0.0 <= near_best_percent < 100.0:
        raise ValueError("near_best_percent must be in [0, 100).")
    top_bitscores: Dict[Tuple[str, str], float] = defaultdict(float)
    for hit in hits:
        read_end = _read_end_key(hit)
        top_bitscores[read_end] = max(top_bitscores[read_end], _to_float(hit.get("bitscore")))

    grouped: Dict[Tuple[object, ...], Dict[str, object]] = {}
    strict_fragment_sets: Dict[Tuple[object, ...], set] = defaultdict(set)
    possible_taxa: Dict[Tuple[object, ...], set] = defaultdict(set)
    possible_targets: Dict[Tuple[object, ...], set] = defaultdict(set)
    possible_models: Dict[Tuple[object, ...], set] = defaultdict(set)
    for hit in hits:
        evidence_weight = resistance_evidence_weight(
            hit.get("resistance_score"),
            hit.get("susceptibility_score"),
        )
        if evidence_weight is None:
            continue
        hit["drug_class"] = str(hit.get("drug_class") or "NA").strip() or "NA"
        hit["drug_usage"] = str(hit.get("drug_usage") or "NA").strip() or "NA"
        hit["resistance_evidence_weight"] = f"{evidence_weight:.3f}"
        group_id = mutation_group_id(hit)
        hit["mutation_group"] = group_id
        key = (group_id, hit.get("drug"))
        fragment_id = normalize_fragment_id(hit.get("fragment_id") or hit.get("read_id"))
        hit["fragment_id"] = fragment_id
        top_bitscore = top_bitscores.get(_read_end_key(hit), 0.0)
        near_best_pass = _to_float(hit.get("bitscore")) >= top_bitscore * (1.0 - near_best_percent / 100.0)
        hit["near_best_pass"] = "1" if near_best_pass else "0"
        if not near_best_pass:
            hit["strict_filter_pass"] = "0"
            continue
        possible_taxa[key].add(str(hit.get("species") or "NA"))
        possible_targets[key].add(str(hit.get("target_id") or "NA"))
        possible_models[key].add(normalize_engineered_model(hit.get("engineered_model")))
        strict_pass = _passes_strict_filter(
            hit,
            min_pident=strict_min_pident,
            min_alignment_aa=strict_min_alignment_aa,
            min_bitscore=strict_min_bitscore,
        )
        hit["strict_filter_pass"] = "1" if strict_pass else "0"
        if strict_pass:
            strict_fragment_sets[key].add(fragment_id)
        current = grouped.get(key)
        bitscore = _to_float(hit.get("bitscore"))
        if current is None or bitscore > current["best_bitscore"]:
            current = grouped[key] = {
                "sample": sample,
                "mutation_group": group_id,
                "species": hit.get("species", "NA"),
                "gene": hit.get("gene", "NA"),
                "accession": hit.get("accession", "NA"),
                "target_id": hit.get("target_id", "NA"),
                "aa_position": hit.get("aa_position", "NA"),
                "aa_ref": hit.get("aa_ref", "NA"),
                "aa_alt": hit.get("aa_alt", "NA"),
                "drug": hit.get("drug", "NA"),
                "drug_class": hit["drug_class"],
                "drug_usage": hit["drug_usage"],
                "resistance_score": hit.get("resistance_score", "NA"),
                "resistance_evidence_weight": hit["resistance_evidence_weight"],
                "support_fragments": 0,
                "best_pident": current["best_pident"] if current else 0.0,
                "best_alignment_length": current["best_alignment_length"] if current else 0,
                "best_bitscore": current["best_bitscore"] if current else 0.0,
                "genetic_code": hit.get("genetic_code", "NA"),
            }
        current["best_pident"] = max(float(current["best_pident"]), _to_float(hit.get("pident")))
        current["best_alignment_length"] = max(
            int(current["best_alignment_length"]), _to_int(hit.get("alignment_length"))
        )
        current["best_bitscore"] = max(float(current["best_bitscore"]), bitscore)
    summaries: List[Dict[str, object]] = []
    for key, row in grouped.items():
        support_fragments = len(strict_fragment_sets[key])
        row["possible_taxa"] = ";".join(sorted(possible_taxa[key]))
        row["possible_target_ids"] = ";".join(sorted(possible_targets[key]))
        row["engineered_model"] = str(all(possible_models[key])).lower()
        row["support_fragments"] = support_fragments
        row["best_pident"] = f"{float(row['best_pident']):.3f}"
        row["best_alignment_length"] = str(int(row["best_alignment_length"]))
        row["best_bitscore"] = f"{float(row['best_bitscore']):.3f}"
        summaries.append(row)
    summaries.sort(
        key=lambda row: (
            -_to_int(row.get("support_fragments")),
            -_to_float(row.get("best_bitscore")),
            str(row.get("species")),
            str(row.get("gene")),
        )
    )

    drug_groups: Dict[str, Dict[str, object]] = {}
    mutation_sets: Dict[str, set] = defaultdict(set)
    for row in summaries:
        drug = str(row.get("drug", "NA"))
        if drug not in drug_groups:
            drug_groups[drug] = {
                "sample": sample,
                "drug_class": row["drug_class"],
                "drug_usage": row["drug_usage"],
                "drug": drug,
                "summed_support_fragments": 0,
                "mutation_count": 0,
                "max_evidence_weight": 0.0,
            }
        entry = drug_groups[drug]
        entry["summed_support_fragments"] += _to_int(row["support_fragments"])
        entry["max_evidence_weight"] = max(entry["max_evidence_weight"], float(row["resistance_evidence_weight"]))
        mutation_sets[drug].add((row.get("target_id"), row.get("aa_position"), row.get("aa_alt")))
    drug_rows: List[Dict[str, object]] = []
    for drug, row in drug_groups.items():
        row["mutation_count"] = len(mutation_sets[drug])
        row["max_evidence_weight"] = f"{row['max_evidence_weight']:.3f}"
        drug_rows.append(row)
    drug_rows.sort(key=lambda row: (-_to_int(row.get("summed_support_fragments")), str(row.get("drug_class")), str(row.get("drug"))))
    return summaries, drug_rows


def _write_table(path: Path, rows: Sequence[Dict[str, object]], header: Sequence[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(header), delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def run_translated_afr(
    reads1: Optional[Path],
    reads2: Optional[Path],
    single: Optional[Path],
    db_dir: Path,
    outdir: Path,
    sample: str,
    threads: int = 4,
    min_orf: int = 40,
    min_query_cover: float = 50.0,
    min_pident: float = 70.0,
    evalue: str = "1e-5",
    force_makedb: bool = False,
    keep_alignments: bool = True,
    alignment_files: Optional[Sequence[Path]] = None,
    diamond_bin: Optional[str] = None,
    strict_min_pident: float = STRICT_MIN_PIDENT,
    strict_min_alignment_aa: int = STRICT_MIN_ALIGNMENT_AA,
    strict_min_bitscore: float = STRICT_MIN_BITSCORE,
    near_best_percent: float = NEAR_BEST_PERCENT,
    diamond_db: Optional[Path] = None,
    references: Optional[AFRReferences] = None,
) -> Dict[str, Path]:
    outdir.mkdir(parents=True, exist_ok=True)
    references = references if references is not None else load_afr_references(db_dir)
    manifest, mutations_by_target = references
    alignment_paths: List[Path] = []
    hits: List[Dict[str, object]] = []

    if alignment_files:
        alignment_paths = [Path(path) for path in alignment_files]
        hits = parse_alignment_hits(
            alignment_files=alignment_paths,
            mutations_by_target=mutations_by_target,
            manifest=manifest,
            sample=sample,
            genetic_code=None,
        )
    else:
        if single:
            reads = [single]
        elif reads1 and reads2:
            reads = [reads1, reads2]
        else:
            raise ValueError("Provide either --single or both --reads1 and --reads2.")
        for read_path in reads:
            if not read_path.exists():
                raise FileNotFoundError(f"Reads file not found: {read_path}")
        diamond_db = ensure_diamond_db(
            db_dir / "afr_grouped_targets.faa",
            diamond_db if diamond_db is not None else outdir / "database_cache" / "afr_targets.dmnd",
            force=force_makedb, diamond_bin=diamond_bin,
        )
        with _diamond_query_paths(reads, outdir=outdir, sample=sample) as diamond_reads:
            for code in available_genetic_codes(manifest):
                code_alignments = run_diamond_blastx(
                    reads=diamond_reads,
                    diamond_db=diamond_db,
                    outdir=outdir,
                    sample=sample,
                    genetic_code=code,
                    threads=threads,
                    min_orf=min_orf,
                    min_query_cover=min_query_cover,
                    min_pident=min_pident,
                    evalue=evalue,
                    near_best_percent=near_best_percent,
                    diamond_bin=diamond_bin,
                )
                alignment_paths.extend(code_alignments)
                hits.extend(
                    parse_alignment_hits(
                        alignment_files=code_alignments,
                        mutations_by_target=mutations_by_target,
                        manifest=manifest,
                        sample=sample,
                        genetic_code=code,
                    )
                )
    summaries, drug_rows = summarize_hits(
        hits,
        sample=sample,
        strict_min_pident=strict_min_pident,
        strict_min_alignment_aa=strict_min_alignment_aa,
        strict_min_bitscore=strict_min_bitscore,
        near_best_percent=near_best_percent,
    )

    hits_path = outdir / "translated_afr_hits.tsv"
    summary_path = outdir / "translated_afr_summary.tsv"
    drug_path = outdir / "drug_summary.tsv"
    _write_table(hits_path, hits, HIT_HEADER)
    _write_table(summary_path, summaries, SUMMARY_HEADER)
    _write_table(drug_path, drug_rows, DRUG_SUMMARY_HEADER)

    if not keep_alignments and not alignment_files:
        for path in alignment_paths:
            path.unlink(missing_ok=True)

    return {"hits": hits_path, "summary": summary_path, "drug_summary": drug_path}


__all__ = [
    "convert_fastq_to_fasta",
    "ensure_diamond_db",
    "AFRReferences",
    "load_afr_references",
    "load_manifest",
    "load_mutations",
    "mutation_group_id",
    "normalize_fragment_id",
    "parse_alignment_hits",
    "run_translated_afr",
    "summarize_hits",
]
