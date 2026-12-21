"""Taxonomic and functional evidence integration for the EukDetect2 workflow.

Taxonomic compatibility describes same-run co-occurrence, not physical read-host
assignment. AFR fragments are deduplicated within canonical mutation groups;
one fragment may support multiple genuinely different mutation sites. VF read
ends are assigned once after filtering to species-compatible reference targets.
"""
from __future__ import annotations

import csv
import io
import math
import re
from collections import defaultdict
from pathlib import Path

from .amr_evidence import resistance_evidence_weight
from .engineered_model import normalize_engineered_model

EMPTY_EUK = {
    'No taxa passing filter requirements.',
    'Empty read count file. Likely no aligned reads in sample.',
}


def read_tsv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream, delimiter='\t')


def write_tsv(path, rows, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.tmp')
    with temporary.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows({key: str(value).lower() if key in
                          {'engineered_model', 'excluded_engineered_model'} and isinstance(value, bool)
                          else value for key, value in row.items()} for row in rows)
    temporary.replace(path)


def normal_name(value):
    return re.sub(r'\s+', '_', str(value).replace('_', ' ').strip()).casefold()


def fragment_id(value):
    return re.sub(r'/[12]$', '', str(value).split()[0])


def names(value):
    return {normal_name(x) for x in str(value).split(';') if x.strip()}


def lineage_rank(lineage, rank):
    prefix = rank + '-'
    return {normal_name(x[len(prefix):]) for x in lineage.split('|') if x.startswith(prefix)}


def parse_eukdetect(eukfrac, filtered_table, phyla):
    """Read only official final species detections, including valid negatives."""
    a = Path(eukfrac).read_text(encoding='utf-8-sig').strip()
    b = Path(filtered_table).read_text(encoding='utf-8-sig').strip()
    if a in EMPTY_EUK:
        if a != b:
            raise ValueError('EukDetect final negative outputs disagree')
        return []
    if not a.startswith('Lineage\t') or not b.startswith('Name\t'):
        raise ValueError('Unrecognised EukDetect final output; missing results are not negative calls')
    rows = [r for r in csv.DictReader(io.StringIO(a), delimiter='\t') if r['Rank'] == 'species']
    table = [r for r in csv.DictReader(io.StringIO(b), delimiter='\t') if r['Rank'] == 'species']
    by_id = {r.get('Taxid', r.get('TaxID')): r for r in table}
    if len(by_id) != len(table) or len({r['TaxID'] for r in rows}) != len(rows):
        raise ValueError('Duplicate species TaxID in EukDetect final output')
    if {r['TaxID'] for r in rows} != set(by_id):
        raise ValueError('EukDetect final tables have different species sets')
    fungal = []
    for r in rows:
        abundance = float(r['RPKS'])
        other = by_id[r['TaxID']]
        length = float(other['Total_marker_length'])
        if not math.isfinite(abundance) or abundance <= 0 or length <= 0:
            raise ValueError('Invalid positive species abundance or marker length')
        tolerance = 1e-4 + .005 * 1000 / length + 1e-10
        if abs(abundance - float(other['RPKS'])) > tolerance:
            raise ValueError('EukDetect RPKS differs beyond the printed-read rounding bound')
        if any('phylum-' + p in r['Lineage'].split('|') for p in phyla):
            fungal.append(r)
    return fungal


def support_context(species):
    exact = {normal_name(r['Name']) for r in species}
    genera = set().union(*(lineage_rank(r['Lineage'], 'genus') for r in species)) if species else set()
    return exact, genera


def compatibility(references, context):
    exact, genera = context
    matched_species = references & exact
    matched_genus = {n for n in references if n in matched_species or n.split('_')[0] in genera}
    return ('species' if matched_species else 'genus_only' if matched_genus else 'unsupported',
            matched_species, matched_genus)


def taxonomy_evidence(species, total_bases, rules, weights):
    if total_bases <= 0:
        raise ValueError('Clean bases must be positive')
    rows = []
    seen = set()
    for r in species:
        if r['TaxID'] in seen:
            raise ValueError('One T contribution is allowed per species TaxID')
        seen.add(r['TaxID'])
        priority, entry = 'Non-listed', ''
        # Match taxonomic scope explicitly: a WHO order is not an entire phylum.
        for rule in rules:
            if not rule['quantified']:
                continue
            rank = rule['match_rank']
            match = ((r['TaxID'] in rule.get('taxids', []) or normal_name(r['Name']) in names(';'.join(rule['names']))) if rank == 'species'
                     else bool(lineage_rank(r['Lineage'], rank) & names(';'.join(rule['names']))))
            if match:
                if entry and weights[rule['priority']] <= weights[priority]:
                    continue
                priority, entry = rule['priority'], rule['entry']
        abundance = float(r['RPKS']) * 1e9 / total_bases
        weight = float(weights[priority])
        rows.append(dict(TaxID=r['TaxID'], species=r['Name'], lineage=r['Lineage'],
                         RPKS=float(r['RPKS']), RPKSB=abundance, WHO_entry=entry,
                         WHO_priority=priority, priority_weight=weight,
                         T_contribution=weight * math.log10(1 + abundance)))
    return rows


def afr_evidence(hits, species, total_pairs, config):
    context = support_context(species)
    groups, raw = defaultdict(list), []
    compatibility_cache, weight_cache = {}, {}
    excluded_groups = set(config['excluded_mutation_groups'])
    exclude_models = config.get('exclude_engineered_models', True)
    if not isinstance(exclude_models, bool):
        raise ValueError('AFR exclude_engineered_models must be a boolean')
    for h in hits:
        if str(h['strict_filter_pass']) != '1':
            continue
        if not (str(h['near_best_pass']) == '1' and float(h['pident']) >= config['strict_min_pident']
                and int(h['alignment_length']) >= config['strict_min_alignment_aa']
                and float(h['bitscore']) >= config['strict_min_bitscore']
                and h['observed_aa'] == h['aa_alt']):
            raise ValueError('AFR strict flag conflicts with its supporting evidence')
        fid = fragment_id(h['read_id'])
        if fid != h['fragment_id']:
            raise ValueError('AFR fragment identifier differs from its read identifier')
        reference = h['species']
        if reference not in compatibility_cache:
            compatibility_cache[reference] = compatibility({normal_name(reference)}, context)[0]
        level = compatibility_cache[reference]
        categories = (h['resistance_score'], h['susceptibility_score'])
        if categories not in weight_cache:
            weight_cache[categories] = resistance_evidence_weight(*categories)
        evidence_weight = weight_cache[categories]
        excluded = h['mutation_group'] in excluded_groups
        model = normalize_engineered_model(h.get('engineered_model'))
        excluded_model = exclude_models and model
        eligible = not (excluded or excluded_model) and level != 'unsupported' and evidence_weight is not None
        r = dict(mutation_group=h['mutation_group'], target_id=h['target_id'],
                 reference_species=h['species'], original_mutation=f"{h['gene']}:{h['aa_ref']}{h['aa_position']}{h['aa_alt']}",
                 fragment_id=fid, drug=h['drug'], taxonomic_compatibility=level,
                 curated_evidence_weight=evidence_weight, excluded_mutation_group=excluded,
                 engineered_model=model, excluded_engineered_model=excluded_model,
                 eligible=eligible)
        raw.append(r)
        if eligible:
            groups[h['mutation_group']].append(r)
    mutations, membership = [], []
    if total_pairs <= 0:
        raise ValueError('Clean read pairs must be positive')
    for mutation, entries in sorted(groups.items()):
        exact = [r for r in entries if r['taxonomic_compatibility'] == 'species']
        selected = exact or entries
        level = selected[0]['taxonomic_compatibility']
        fragments = {r['fragment_id'] for r in selected}
        if len(fragments) < config['strict_min_support_reads']:
            continue
        weight = max(r['curated_evidence_weight'] for r in selected)
        tax_weight = 1.0 if level == 'species' else config['genus_weight']
        rpm = len(fragments) * 1e6 / total_pairs
        mutations.append(dict(mutation_group=mutation, taxonomic_compatibility=level,
                              strict_support_fragments=len(fragments), fragment_RPM=rpm,
                              taxonomic_weight=tax_weight, curated_evidence_weight=weight,
                              A_contribution=tax_weight * weight * math.log10(1 + rpm),
                              reference_species=';'.join(sorted({r['reference_species'] for r in selected})),
                              original_mutations=';'.join(sorted({r['original_mutation'] for r in selected})),
                              engineered_model=all(r['engineered_model'] for r in selected),
                              drugs=';'.join(sorted({r['drug'] for r in selected}))))
        membership.extend(dict(mutation_group=mutation, fragment_id=f) for f in sorted(fragments))
    return mutations, raw, membership


def load_vf_catalog(path):
    records = list(read_tsv(path))
    result = {r['nr_target_id']: r for r in records}
    if len(result) != len(records) or not result:
        raise ValueError('VF catalogue must contain unique nonempty NR target IDs')
    for r in records:
        if int(r['sequence_length']) <= 0:
            raise ValueError('VF protein length must be positive')
    return result


def vf_evidence(alignment_paths, catalog, species, total_reads, config):
    """Filter compatibility before assigning each read end to one NR target."""
    if config['compatibility'] not in ('species', 'species_and_genus'):
        raise ValueError('Invalid VF compatibility policy')
    if total_reads <= 0:
        raise ValueError('Clean reads must be positive')
    context = support_context(species)
    support = {t: compatibility(names(r['species']), context) for t, r in catalog.items()}
    observed, candidates = defaultdict(set), defaultdict(dict)
    for mate, path in enumerate(alignment_paths, 1):
        with Path(path).open() as stream:
            for line in stream:
                if not line.strip():
                    continue
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 6:
                    raise ValueError(f'Invalid VF DIAMOND row in {path}')
                read, target, pi, length, ev, bit = fields
                pi, length, ev, bit = float(pi), int(length), float(ev), float(bit)
                if target not in catalog:
                    raise ValueError(f'Unknown VF NR target: {target}')
                if pi < config['min_pident'] or length < config['min_alignment_aa'] or ev > float(config['evalue']) or bit < config['min_bitscore']:
                    continue
                key = fragment_id(read), mate
                observed[target].add(key)
                level = support[target][0]
                eligible = level == 'species' or (level == 'genus_only' and config['compatibility'] == 'species_and_genus')
                if eligible:
                    score = bit, pi, length
                    candidates[key][target] = max(score, candidates[key].get(target, score))
    assigned, assignments = defaultdict(set), []
    for key, choices in sorted(candidates.items()):
        best = max(choices.values())
        tied = [t for t in choices if choices[t] == best]
        def contribution(target):
            return (1.0 if support[target][0] == 'species' else .5) / (3 * int(catalog[target]['sequence_length']))
        chosen = min(tied, key=lambda t: (contribution(t), t))
        assigned[chosen].add(key)
        assignments.append(dict(fragment_id=key[0], mate=f'R{key[1]}', nr_target_id=chosen,
                                bitscore=best[0], pident=best[1], alignment_aa=best[2],
                                exact_best_score_ties=len(tied)))
    targets = []
    for t, reads in sorted(observed.items()):
        ref = catalog[t]
        level, exact, genus = support[t]
        selected = assigned[t]
        weight = 1.0 if level == 'species' else .5 if level == 'genus_only' else 0.0
        cds = 3 * int(ref['sequence_length'])
        burden = len(selected) * 1e6 * weight / (total_reads * (cds / 1000))
        targets.append(dict(nr_target_id=t, genes=ref['genes'], reference_species=ref['species'],
                            taxonomic_compatibility=level, species_matched_taxa=';'.join(sorted(exact)),
                            genus_matched_taxa=';'.join(sorted(genus)), coding_length_nt=cds,
                            raw_strict_fragments=len({f for f, _ in reads}), raw_strict_read_ends=len(reads),
                            assigned_strict_fragments=len({f for f, _ in selected}), assigned_strict_read_ends=len(selected),
                            taxonomic_weight=weight, normalized_burden=burden))
    return targets, assignments
