"""Default paired-clean-read EukDetect2/AFR/VF workflow for the manuscript."""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

from . import __version__
from . import paper_evidence as evidence
from .translated_afr import convert_fastq_to_fasta, ensure_diamond_db, load_afr_references, run_translated_afr

DATA = Path(__file__).with_name('data')
DATABASE_FILES = (
    'afr/afr_grouped_targets.faa', 'afr/protein_mutations.tsv',
    'afr/species_gene_manifest.tsv', 'vf/vf_direct_nr.faa',
    'vf/vf_direct_nr_catalog.tsv',
)
SCORE_FIELDS = ['sample_name', 'status', 'fungal_positive', 'fungal_species', 'fungal_RPKSB',
                'clean_read_pairs', 'clean_reads', 'clean_bases', 'T', 'A', 'V', 'evidence_score',
                'AFR_species_mutations', 'AFR_genus_only_mutations', 'VF_scored_targets',
                'VF_assigned_read_ends', 'shared_AFR_fragments', 'error']
TAX_FIELDS = ['TaxID', 'species', 'lineage', 'RPKS', 'RPKSB', 'WHO_entry', 'WHO_priority', 'priority_weight', 'T_contribution']
AFR_FIELDS = ['mutation_group', 'taxonomic_compatibility', 'strict_support_fragments', 'fragment_RPM',
              'taxonomic_weight', 'curated_evidence_weight', 'A_contribution', 'reference_species', 'original_mutations', 'engineered_model', 'drugs']
AFR_RAW_FIELDS = ['mutation_group', 'target_id', 'reference_species', 'original_mutation', 'fragment_id',
                  'drug', 'taxonomic_compatibility', 'curated_evidence_weight',
                  'engineered_model', 'excluded_engineered_model', 'excluded_mutation_group', 'eligible']
VF_FIELDS = ['nr_target_id', 'genes', 'reference_species', 'taxonomic_compatibility', 'species_matched_taxa',
             'genus_matched_taxa', 'coding_length_nt', 'raw_strict_fragments', 'raw_strict_read_ends',
             'assigned_strict_fragments', 'assigned_strict_read_ends', 'taxonomic_weight', 'normalized_burden']
ASSIGN_FIELDS = ['fragment_id', 'mate', 'nr_target_id', 'bitscore', 'pident', 'alignment_aa', 'exact_best_score_ties']


def digest(path):
    result = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            result.update(block)
    return result.hexdigest()


def token(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def save_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')
    temporary.replace(path)


def load_config(path=None):
    import yaml
    config = yaml.safe_load((DATA / 'workflow_defaults.yaml').read_text())
    def merge(base, override, prefix=''):
        if not isinstance(override, dict):
            raise ValueError(f'Expected a configuration mapping at {prefix or "root"}')
        for key, value in override.items():
            if key not in base:
                raise ValueError(f'Unknown configuration key: {prefix}{key}')
            if isinstance(base[key], dict):
                merge(base[key], value, prefix + key + '.')
            else:
                base[key] = value
    if path:
        merge(config, yaml.safe_load(Path(path).read_text()) or {})
    if config['schema_version'] != 1:
        raise ValueError('Unsupported configuration schema')
    if not isinstance(config['execution']['parallel_samples'], int) or config['execution']['parallel_samples'] < 1:
        raise ValueError('parallel_samples must be a positive integer')
    if not isinstance(config['tools']['eukdetect'], list) or not config['tools']['eukdetect']:
        raise ValueError('tools.eukdetect must be a command list, for example [eukdetect]')
    if not 0 <= float(config['afr']['genus_weight']) <= 1:
        raise ValueError('AFR genus_weight must be between zero and one')
    if not isinstance(config['afr']['exclude_engineered_models'], bool):
        raise ValueError('AFR exclude_engineered_models must be a boolean')
    if config['vf']['compatibility'] not in ('species', 'species_and_genus'):
        raise ValueError('VF compatibility must be species or species_and_genus')
    for value in list(config['scoring']['priority_weights'].values()) + list(config['scoring']['component_weights'].values()):
        if not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
            raise ValueError('Scoring weights must be finite nonnegative numbers')
    for section in ('afr', 'vf'):
        cfg = config[section]
        for name in ('min_pident', 'min_query_cover'):
            if not 0 <= float(cfg[name]) <= 100:
                raise ValueError(f'{section}.{name} must be between zero and 100')
        if not math.isfinite(float(cfg['evalue'])) or float(cfg['evalue']) <= 0:
            raise ValueError(f'{section}.evalue must be positive')
        if not isinstance(cfg['min_orf'], int) or cfg['min_orf'] < 1:
            raise ValueError(f'{section}.min_orf must be a positive integer')
    for name in ('strict_min_alignment_aa', 'strict_min_support_reads'):
        if not isinstance(config['afr'][name], int) or config['afr'][name] < 1:
            raise ValueError(f'afr.{name} must be a positive integer')
    if not isinstance(config['vf']['min_alignment_aa'], int) or config['vf']['min_alignment_aa'] < 1:
        raise ValueError('vf.min_alignment_aa must be a positive integer')
    for section, names in [('afr', ('strict_min_bitscore', 'near_best_percent')),
                           ('vf', ('min_bitscore', 'top_percent'))]:
        for name in names:
            if not math.isfinite(float(config[section][name])) or float(config[section][name]) < 0:
                raise ValueError(f'{section}.{name} must be finite and nonnegative')
    if not 0 <= float(config['afr']['strict_min_pident']) <= 100:
        raise ValueError('afr.strict_min_pident must be between zero and 100')
    return config


def load_samples(path):
    path = Path(path).resolve()
    rows = list(evidence.read_tsv(path))
    if not rows:
        raise ValueError('The samples table is empty')
    keys = [next((k for k in choices if k in rows[0]), None) for choices in
            [('sample_name', 'sample_id', 'sample', 'Run'), ('reads1', 'r1', 'R1'), ('reads2', 'r2', 'R2')]]
    if not all(keys):
        raise ValueError('samples.tsv requires sample_name, reads1 and reads2 columns')
    result, seen = [], set()
    for row in rows:
        name = (row[keys[0]] or '').strip()
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', name) or name in seen:
            raise ValueError(f'Invalid or duplicate sample name: {name!r}')
        seen.add(name)
        reads = []
        for key in keys[1:]:
            if not (row[key] or '').strip():
                raise ValueError(f'Missing FASTQ path: {name}/{key}')
            p = Path(row[key]).expanduser()
            p = (p if p.is_absolute() else path.parent / p).resolve()
            if not p.is_file() or not p.stat().st_size:
                raise ValueError(f'Missing or empty FASTQ: {p}')
            reads.append(p)
        if reads[0].samefile(reads[1]):
            raise ValueError(f'R1 and R2 refer to the same file: {name}')
        result.append(dict(sample_name=name, reads1=str(reads[0]), reads2=str(reads[1])))
    return result


def input_identity(row):
    return {key: dict(path=row[key], size=Path(row[key]).stat().st_size,
                      mtime_ns=Path(row[key]).stat().st_mtime_ns) for key in ('reads1', 'reads2')}


def count_pair(r1, r2):
    def read(handle):
        h = handle.readline()
        if not h:
            return None
        seq, plus, qual = handle.readline(), handle.readline(), handle.readline()
        if not (h.startswith(b'@') and plus.startswith(b'+') and
                all(v.endswith(b'\n') for v in (h, seq, plus, qual))):
            raise ValueError('Incomplete or invalid FASTQ record')
        sequence = seq.rstrip(b'\r\n')
        if not sequence or len(sequence) != len(qual.rstrip(b'\r\n')):
            raise ValueError('FASTQ sequence and quality lengths differ')
        return evidence.fragment_id(h.decode().strip()[1:]), len(sequence)
    def open_read(path):
        with open(path, 'rb') as f:
            compressed = f.read(2) == b'\x1f\x8b'
        return gzip.open(path, 'rb') if compressed else open(path, 'rb', buffering=8*1024*1024)
    pairs, bases = 0, 0
    with open_read(r1) as a, open_read(r2) as b:
        while True:
            x, y = read(a), read(b)
            if x is None and y is None:
                break
            if x is None or y is None or x[0] != y[0]:
                raise ValueError(f'Paired FASTQ identifiers/counts differ at pair {pairs + 1}')
            pairs += 1
            bases += x[1] + y[1]
    if not pairs:
        raise ValueError('No clean read pairs')
    return dict(clean_read_pairs=pairs, clean_reads=2*pairs, clean_bases=bases)


def run_command(command, log):
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    with Path(log).open('w') as stream:
        stream.write('$ ' + ' '.join(map(str, command)) + '\n')
        stream.flush()
        subprocess.run(list(map(str, command)), stdout=stream, stderr=subprocess.STDOUT, check=True)


def tool_version(command):
    try:
        result = subprocess.run([*command, '--version'], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, timeout=30)
        return dict(command=command, exit_code=result.returncode, output=result.stdout.strip()[:2000])
    except (OSError, subprocess.TimeoutExpired) as error:
        return dict(command=command, error=str(error))


def checkpoint(root, stage, signature, outputs, action):
    marker = root / 'status' / (stage + '.json')
    signature = token(signature)
    if marker.is_file():
        state = json.loads(marker.read_text())
        if state.get('signature') == signature and all(Path(p).is_file() for p in outputs):
            if all(digest(p) == state['sha256'].get(str(Path(p).relative_to(root))) for p in outputs):
                print(f'[{root.name}] SKIP {stage}', flush=True)
                return
    marker.unlink(missing_ok=True)
    print(f'[{root.name}] START {stage}', flush=True)
    action()
    if not all(Path(p).is_file() for p in outputs):
        raise RuntimeError(f'{stage} did not produce its required outputs')
    save_json(marker, dict(signature=signature, sha256={str(Path(p).relative_to(root)): digest(p) for p in outputs}))
    print(f'[{root.name}] DONE {stage}', flush=True)


def prepare_databases(dbdir, eukdb, out, diamond):
    hashes = {}
    for relative in DATABASE_FILES:
        p = dbdir / relative
        if not p.is_file() or not p.stat().st_size:
            raise ValueError(f'Missing database file: {p}')
        hashes[relative] = digest(p)
    manifest = dbdir / 'database_manifest.json'
    if not manifest.is_file():
        raise ValueError('Missing author-supplied database_manifest.json; see README.md for the required database layout')
    release = json.loads(manifest.read_text())
    if release.get('files') != hashes:
        raise ValueError('Reference files differ from database_manifest.json; prepare a new versioned database release')
    with (dbdir / 'afr/protein_mutations.tsv').open(encoding='utf-8-sig', newline='') as stream:
        if 'engineered_model' not in (csv.DictReader(stream, delimiter='\t').fieldnames or []):
            raise ValueError('AFR reference lacks engineered_model; use the current database release')
    indices = list(eukdb.glob('*.bt2')) + list(eukdb.glob('*.bt2l'))
    if not indices:
        raise ValueError(f'No EukDetect Bowtie2 index found in {eukdb}')
    # Never modify the user's reference files; DIAMOND indices live in results.
    cache = out / 'database_cache'
    cache.mkdir(parents=True, exist_ok=True)
    previous = cache / 'reference_hashes.json'
    if previous.exists() and json.loads(previous.read_text()) != hashes:
        raise ValueError('This result directory belongs to different reference files; use a new --outdir')
    afr = ensure_diamond_db(dbdir / DATABASE_FILES[0], cache / 'afr_targets.dmnd', diamond_bin=diamond)
    vf = ensure_diamond_db(dbdir / DATABASE_FILES[3], cache / 'vf_targets.dmnd', diamond_bin=diamond)
    save_json(previous, hashes)
    euk_identity = {p.name: dict(size=p.stat().st_size, mtime_ns=p.stat().st_mtime_ns)
                    for p in sorted(eukdb.iterdir()) if p.is_file()}
    return afr, vf, dict(release=release.get('release', ''), files=hashes,
                         eukdetect_files=euk_identity, eukdetect_path=str(eukdb.resolve()))


def run_vf(row, folder, database, diamond, threads, config):
    folder.mkdir(parents=True, exist_ok=True)
    for mate in (1, 2):
        query = folder / f'R{mate}.query.fa'
        try:
            convert_fastq_to_fasta(Path(row[f'reads{mate}']), query)
            run_command([diamond, 'blastx', '-d', database, '-q', query, '-o', folder / f'R{mate}.blastx.tsv',
                         '--threads', threads, '--min-orf', config['min_orf'], '--query-cover', config['min_query_cover'],
                         '--id', config['min_pident'], '--evalue', config['evalue'], '--top', config['top_percent'],
                         '--outfmt', '6', 'qseqid', 'sseqid', 'pident', 'length', 'evalue', 'bitscore', '--quiet'],
                        folder / f'R{mate}.diamond.log')
        finally:
            query.unlink(missing_ok=True)


def integrate(root, library, config, catalog, rules):
    name = root.name
    euk = root / 'eukdetect'
    species = evidence.parse_eukdetect(euk / f'{name}_filtered_hits_eukfrac.txt',
                                       euk / f'{name}_filtered_hits_table.txt', config['eukdetect']['fungal_phyla'])
    tax = evidence.taxonomy_evidence(species, library['clean_bases'], rules, config['scoring']['priority_weights'])
    mutations, raw_afr, membership = evidence.afr_evidence(evidence.read_tsv(root / 'afr/translated_afr_hits.tsv'),
                                                        species, library['clean_read_pairs'], config['afr'])
    targets, assignments = evidence.vf_evidence([root / 'vf/R1.blastx.tsv', root / 'vf/R2.blastx.tsv'],
                                               catalog, species, library['clean_reads'], config['vf'])
    detail = root / 'evidence'
    evidence.write_tsv(detail / 'species.tsv', tax, TAX_FIELDS)
    evidence.write_tsv(detail / 'afr_mutations.tsv', mutations, AFR_FIELDS)
    evidence.write_tsv(detail / 'afr_strict_matches.tsv', raw_afr, AFR_RAW_FIELDS)
    evidence.write_tsv(detail / 'afr_fragment_membership.tsv', membership, ['mutation_group', 'fragment_id'])
    evidence.write_tsv(detail / 'vf_targets.tsv', targets, VF_FIELDS)
    evidence.write_tsv(detail / 'vf_read_assignments.tsv', assignments, ASSIGN_FIELDS)
    groups_by_fragment = defaultdict(set)
    for r in membership:
        groups_by_fragment[r['fragment_id']].add(r['mutation_group'])
    t = math.fsum(r['T_contribution'] for r in tax)
    a = math.fsum(r['A_contribution'] for r in mutations)
    v = math.log10(1 + math.fsum(r['normalized_burden'] for r in targets))
    weights = config['scoring']['component_weights']
    result = dict(sample_name=name, status='completed', fungal_positive=bool(tax), fungal_species=len(tax),
                  fungal_RPKSB=math.fsum(r['RPKSB'] for r in tax), **library, T=t, A=a, V=v,
                  evidence_score=math.fsum(weights[k]*value for k, value in [('T', t), ('A', a), ('V', v)]),
                  AFR_species_mutations=sum(r['taxonomic_compatibility'] == 'species' for r in mutations),
                  AFR_genus_only_mutations=sum(r['taxonomic_compatibility'] == 'genus_only' for r in mutations),
                  VF_scored_targets=sum(r['assigned_strict_read_ends'] > 0 for r in targets),
                  VF_assigned_read_ends=len(assignments),
                  shared_AFR_fragments=sum(len(g) > 1 for g in groups_by_fragment.values()), error='')
    save_json(root / 'score.json', result)
    return result


def run_sample(row, out, dbdir, eukdb, afr_index, vf_index, config, catalog, rules, fingerprints, threads, afr_references=None):
    root = out / 'samples' / row['sample_name']
    root.mkdir(parents=True, exist_ok=True)
    identity = input_identity(row)
    libpath = root / 'library.json'
    checkpoint(root, 'library', identity, [libpath],
               lambda: save_json(libpath, count_pair(row['reads1'], row['reads2'])))
    library = json.loads(libpath.read_text())
    euk = root / 'eukdetect'
    euk_outputs = [euk / f"{row['sample_name']}_{suffix}.txt" for suffix in ['filtered_hits_eukfrac', 'filtered_hits_table']]
    def euk_action():
        if euk.exists():
            shutil.rmtree(euk)
        euk.mkdir(exist_ok=True)
        run_command([*config['tools']['eukdetect'], 'single', '-1', row['reads1'], '-2', row['reads2'],
                     '-n', row['sample_name'], '--outdir', euk, '--database', eukdb, '--cores', threads],
                    root / 'logs/eukdetect.log')
        for expected in euk_outputs:
            matches = [p for p in euk.rglob(expected.name) if p.is_file()]
            if len(matches) != 1:
                raise ValueError(f'Expected exactly one EukDetect output: {expected.name}')
            if matches[0] != expected:
                shutil.copy2(matches[0], expected)
        evidence.parse_eukdetect(*euk_outputs, config['eukdetect']['fungal_phyla'])
    checkpoint(root, 'eukdetect', [identity, fingerprints['eukdetect'], config['tools']['eukdetect'],
                                 config['eukdetect']], euk_outputs, euk_action)
    afr = root / 'afr'
    afr_outputs = [afr / n for n in ['translated_afr_hits.tsv', 'translated_afr_summary.tsv', 'drug_summary.tsv']]
    afr_options = {k: v for k, v in config['afr'].items() if k not in
                   ('genus_weight', 'excluded_mutation_groups', 'exclude_engineered_models', 'strict_min_support_reads')}
    def afr_action():
        run_translated_afr(reads1=Path(row['reads1']), reads2=Path(row['reads2']), single=None,
                           db_dir=dbdir / 'afr', outdir=afr, sample=row['sample_name'], threads=threads,
                           diamond_bin=config['tools']['diamond'], diamond_db=afr_index,
                           references=afr_references, **afr_options)
    checkpoint(root, 'afr', [identity, fingerprints['afr'], afr_options], afr_outputs, afr_action)
    vf = root / 'vf'
    vf_outputs = [vf / f'R{m}.blastx.tsv' for m in (1, 2)]
    vf_config = {k: v for k, v in config['vf'].items() if k != 'compatibility'}
    checkpoint(root, 'vf', [identity, fingerprints['vf'], vf_config], vf_outputs,
               lambda: run_vf(row, vf, vf_index, config['tools']['diamond'], threads, config['vf']))
    # Integration is inexpensive and always rebuilt from the checked raw outputs.
    return integrate(root, library, config, catalog, rules)


def build_parser():
    parser = argparse.ArgumentParser(description='EukDetect2, AFR and VF evidence screening with component-resolved scoring.',
                                     epilog='Individual analysis commands are also available; see fungalriskmeta translated-amr --help.')
    parser.add_argument('--samples', type=Path, help='TSV: sample_name, reads1, reads2; paired quality-controlled reads.')
    parser.add_argument('--dbdir', type=Path, help='Author-provided AFR/VF database root: afr/, vf/, database_manifest.json.')
    parser.add_argument('--euk-db', type=Path, help='Official EukDetect2 marker database downloaded and installed separately.')
    parser.add_argument('--outdir', type=Path, help='Result directory; completed stages are reused after input, parameter and output checks.')
    parser.add_argument('--threads', type=int, default=4, help='Total CPU thread budget for the entire workflow (default: 4).')
    parser.add_argument('--config', type=Path, help='Optional YAML overrides for the packaged author defaults.')
    parser.add_argument('--type', choices=('envs', 'all'),
                        help='AFR model policy: envs excludes engineered_model=true; all retains flagged records under normal evidence filters. Default: envs, unless overridden in YAML.')
    parser.add_argument('--version', action='version', version=f'FungalRiskMeta {__version__}')
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    if not all((args.samples, args.dbdir, args.euk_db, args.outdir)):
        parser.error('--samples, --dbdir, --euk-db and --outdir are required')
    if args.threads < 1:
        parser.error('--threads must be positive')
    lock = None
    try:
        config = load_config(args.config)
        if args.type is not None:
            config['afr']['exclude_engineered_models'] = args.type == 'envs'
        rows = load_samples(args.samples)
        euk_command = config['tools']['eukdetect']
        diamond = shutil.which(config['tools']['diamond'])
        if not shutil.which(euk_command[0]) or not diamond:
            raise ValueError('EukDetect command and DIAMOND must be installed; see README.md for installation instructions')
        config['tools']['diamond'] = diamond
        out, dbdir, eukdb = args.outdir.resolve(), args.dbdir.resolve(), args.euk_db.resolve()
        if any(out == database_path or out in database_path.parents for database_path in (dbdir, eukdb)):
            raise ValueError('Both database directories must be outside --outdir')
        if any(out in Path(row[k]).parents for row in rows for k in ('reads1', 'reads2')):
            raise ValueError('Input FASTQ files must be outside the managed result directory')
        out.mkdir(parents=True, exist_ok=True)
        # Hold the lock until the run summary is written, including failures.
        import fcntl
        lock = (out / '.workflow.lock').open('a')
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        manifest_path = out / 'samples.tsv'
        if manifest_path.exists() and list(evidence.read_tsv(manifest_path)) != rows:
            raise ValueError('Samples/input paths differ from this result directory; use a new --outdir')
        evidence.write_tsv(manifest_path, rows, ['sample_name', 'reads1', 'reads2'])
        afr_index, vf_index, database = prepare_databases(dbdir, eukdb, out, diamond)
        afr_references = load_afr_references(dbdir / 'afr')
        catalog = evidence.load_vf_catalog(dbdir / 'vf/vf_direct_nr_catalog.tsv')
        who = json.loads((DATA / 'who_2022_operational.json').read_text())
        versions = dict(eukdetect=tool_version(euk_command), diamond=tool_version([diamond]))
        files = database['files']
        euk_executable = Path(shutil.which(euk_command[0])).resolve()
        fingerprints = dict(eukdetect=[database['eukdetect_files'], database['eukdetect_path'],
                                       str(euk_executable), digest(euk_executable), versions['eukdetect']],
                            afr=[{k: v for k, v in files.items() if k.startswith('afr/')},
                                 *[digest(Path(__file__).with_name(n)) for n in
                                   ('translated_afr.py', 'amr_evidence.py', 'engineered_model.py')], digest(Path(diamond)), versions['diamond']],
                            vf=[{k: v for k, v in files.items() if k.startswith('vf/')}, digest(Path(diamond)),
                                digest(Path(__file__))])
        jobs = min(config['execution']['parallel_samples'], args.threads, len(rows))
        per_sample = args.threads // jobs
        save_json(out / 'run_provenance.json', dict(
            workflow_method=config['method'], package_version=__version__, timestamp=datetime.now(timezone.utc).isoformat(),
            analysis_type='envs' if config['afr']['exclude_engineered_models'] else 'all',
            python_version=sys.version, tools=versions,
            resolved_config=config, default_config_sha256=digest(DATA / 'workflow_defaults.yaml'),
            WHO_rule_sha256=digest(DATA / 'who_2022_operational.json'), database=database,
            samples_sha256=digest(manifest_path), input_identity='Resolved paths, file sizes and mtimes; full FASTQ checksums are not computed',
            execution=dict(total_threads=args.threads, parallel_samples=jobs, threads_per_sample=per_sample),
            source_sha256={p.name: digest(p) for p in [Path(__file__), Path(__file__).with_name('paper_evidence.py'),
                                                    Path(__file__).with_name('translated_afr.py'), Path(__file__).with_name('amr_evidence.py'),
                                                    Path(__file__).with_name('engineered_model.py')]}))
        print(f'FungalRiskMeta: {len(rows)} samples; {jobs} parallel samples x {per_sample} threads', flush=True)
        completed = {}
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            pending = {pool.submit(run_sample, row, out, dbdir, eukdb, afr_index, vf_index, config, catalog, who['rules'],
                                   fingerprints, per_sample, afr_references): row['sample_name'] for row in rows}
            for future in as_completed(pending):
                name = pending[future]
                try:
                    completed[name] = future.result()
                except Exception as error:
                    # Do not leave a prior successful sample score looking current.
                    (out / 'samples' / name / 'score.json').unlink(missing_ok=True)
                    completed[name] = dict.fromkeys(SCORE_FIELDS, '')
                    completed[name].update(sample_name=name, status='failed', error=str(error))
                    print(f'[{name}] FAILED: {error}', file=sys.stderr, flush=True)
                evidence.write_tsv(out / 'scores.tsv', [completed[r['sample_name']] for r in rows if r['sample_name'] in completed], SCORE_FIELDS)
        failed = [name for name, row in completed.items() if row['status'] == 'failed']
        save_json(out / 'summary.json', dict(requested=len(rows), completed=len(rows)-len(failed), failed=failed,
                                           score_definition='Relative evidence score; not a calibrated clinical risk probability'))
        print(f'Results: {out / "scores.tsv"}; completed {len(rows)-len(failed)}/{len(rows)}', flush=True)
        return 1 if failed else 0
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError) as error:
        print(f'FungalRiskMeta: {error}', file=sys.stderr)
        return 1
    finally:
        if lock is not None:
            lock.close()


if __name__ == '__main__':
    raise SystemExit(main())
