#!/usr/bin/env python3
"""Row 2413: the LRGASP Challenge 1 measures from a SQANTI3 classification table (consortium format or SQANTI3 6.1).
A port of github.com/LRGASP/lrgasp-challenge-1-evaluation utilities/LRGASP_functions.R, LRGASP_calculations.R and
LRGASP_calculations.simulation.R: same sets, same thresholds (ends within 50 nt, intra-priming at >= 60 % A).
score.py --selftest"""
import csv, re, sys, collections
csv.field_size_limit(10 ** 9)

CAT = {'full-splice_match': 'FSM', 'incomplete-splice_match': 'ISM', 'novel_in_catalog': 'NIC', 'novel_not_in_catalog': 'NNC'}
SIRV_IDS = ('SIRV10001 SIRV10002 SIRV10003 SIRV101 SIRV102 SIRV103 SIRV105 SIRV106 SIRV107 SIRV108 SIRV109 SIRV12001 SIRV12002 SIRV12003 SIRV201 SIRV202 '
            'SIRV203 SIRV204 SIRV205 SIRV206 SIRV301 SIRV302 SIRV303 SIRV304 SIRV305 SIRV306 SIRV307 SIRV308 SIRV309 SIRV310 SIRV311 SIRV4001 SIRV4002 SIRV4003 '
            'SIRV403 SIRV404 SIRV405 SIRV406 SIRV408 SIRV409 SIRV410 SIRV501 SIRV502 SIRV503 SIRV504 SIRV505 SIRV506 SIRV507 SIRV508 SIRV509 SIRV510 SIRV511 '
            'SIRV512 SIRV6001 SIRV6002 SIRV6003 SIRV601 SIRV602 SIRV603 SIRV604 SIRV605 SIRV606 SIRV607 SIRV608 SIRV609 SIRV610 SIRV611 SIRV612 SIRV613 SIRV614 '
            'SIRV615 SIRV616 SIRV617 SIRV618 SIRV701 SIRV702 SIRV703 SIRV704 SIRV705 SIRV706 SIRV708 SIRV8001 SIRV8002 SIRV8003').split()   # utilities/SIRVs_ids.txt
LONG = re.compile(r'SIRV[0-9][0-9]0')            # the code's pattern for the long unspliced SIRVs (contig and transcript names)
NA = ('NA', '', 'nan', 'None')

# arm (folder / file name of the runs), name on the page: u = without, g = with the annotation
ARMS = [(a, n) for g, x in (('u', ''), ('g', ', guided')) for a, n in ((g, 'Rustle' + x), ('st_' + g, 'StringTie' + x), ('fl_' + g, 'FLAIR' + x), ('iq_' + g, 'IsoQuant' + x))]
def c1_table(run, sample, arm, kind='classification'):
    """SQANTI3 table of one arm on a scorecard sample. WTC11: same-sample CAGE peaks, mouse ES: the mm10 file, both as in the published tables."""
    d = f'{run}/tools/{sample}/sq_{arm}' if '_' in arm else f"{run}/c1/{sample}/sq_{arm}" + {'wtc': '_cage', 'es': '_mm10'}.get(sample, '2' if arm == 'g' else '')
    return f'{d}/x_{kind}.txt'

def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None
def near(x): return x is not None and abs(x) <= 50
def true(x): return str(x).strip().lower() == 'true'

def load(path):
    """rows as dicts with lower-case keys and the class shortened to FSM / ISM / NIC / NNC / other names"""
    out = []
    with open(path, newline='') as f:
        r = csv.reader(f, delimiter='\t'); head = [h.lower() for h in next(r)]
        for row in r:
            d = dict(zip(head, row)); c = d['structural_category']; d['cat'] = CAT.get(c, c)
            d['tss'], d['tts'], d['gtss'], d['gtts'] = (num(d.get(k)) for k in ('diff_to_tss', 'diff_to_tts', 'diff_to_gene_tss', 'diff_to_gene_tts'))
            d['rm'] = near(d['tss']) and near(d['tts'])                                   # TP_function
            d['cage'] = true(d.get('within_cage_peak')); d['motif'] = d.get('polya_motif', 'NA') not in NA; d['quant'] = true(d.get('within_polya_site'))
            d['e5'] = near(d['gtss']) or d['cage']; d['e3'] = near(d['gtts']) or d['motif']  # allTP_function: the motif, not QuantSeq, as coded
            mc = num(d.get('min_cov')); d['sj'] = mc is not None and mc > 0
            pa = num(d.get('perc_a_downstream_tts')); d['intra'] = pa is not None and pa >= 60
            d['spike'] = 'SIRV' in d['chrom'] or 'ERCC' in d['chrom']
            out.append(d)
    return out

def share(a, b): return round(a / b, 4) if b else None

def classes(rows):
    """Box 1 measures on the models outside the spike-in contigs"""
    g = [d for d in rows if not d['spike']]; by = collections.defaultdict(list)
    for d in g: by[d['cat']].append(d)
    m = {'models': len(g)}
    for c in ('FSM', 'ISM', 'NIC', 'NNC'): m[c] = len(by[c])
    m['other'] = len(g) - sum(m[c] for c in ('FSM', 'ISM', 'NIC', 'NNC'))
    known, novel = by['FSM'] + by['ISM'], by['NIC'] + by['NNC']
    m['known_genes'] = len({d['associated_gene'] for d in g if d['cat'] in ('FSM', 'ISM', 'NIC', 'NNC') and not d['associated_gene'].startswith('novel')})
    m['ref_transcripts_fsm'] = len({d['associated_transcript'] for d in by['FSM']})
    m['RM'] = sum(d['rm'] for d in by['FSM']); m['RM_share_fsm'] = share(m['RM'], m['FSM'])
    m['SRTM'] = sum(d['e5'] and d['e3'] for d in known); m['SRTM_share'] = share(m['SRTM'], len(known))
    m['SNTM'] = sum(d['e5'] and d['e3'] and d['sj'] for d in novel); m['SNTM_share'] = share(m['SNTM'], len(novel))
    for k, sel in (('known', known), ('novel', novel)):
        m[f'end5_{k}'] = share(sum(d['e5'] for d in sel), len(sel)); m[f'end3_{k}'] = share(sum(d['e3'] for d in sel), len(sel))
        m[f'cage_{k}'] = share(sum(d['cage'] for d in sel), len(sel)); m[f'quant_{k}'] = share(sum(d['quant'] for d in sel), len(sel))
    multi = [d for d in g if num(d['exons']) and num(d['exons']) > 1]
    m['multi_exon'] = len(multi); m['mono_share'] = share(len(g) - len(multi), len(g))
    m['sj_full'] = share(sum(d['sj'] for d in multi), len(multi)); m['sj_full_novel'] = share(sum(d['sj'] for d in novel), len(novel))
    m['noncanonical'] = share(sum(d.get('all_canonical') == 'non_canonical' for d in multi), len(multi))
    m['intra_priming'] = share(sum(d['intra'] for d in g), len(g)); m['rt_switching'] = share(sum(true(d.get('rts_stage')) for d in multi), len(multi))
    m['coding'] = share(sum(d.get('coding') == 'coding' for d in g), len(g)); m['fsm_redundancy'] = share(m['FSM'], m['ref_transcripts_fsm'])
    m['median_length'] = sorted(num(d['length']) or 0 for d in g)[len(g) // 2] if g else None
    return m

def truth_set(n_models, rows, ids, fsm_only):
    """the code's sensitivity / precision block. rows = models associated with a truth id (spike-ins: FSM or ISM only); n_models = denominator of precision."""
    ids = set(ids); hit = [d for d in rows if d['associated_transcript'] in ids]
    tp_rows = [d for d in hit if d['rm'] and (d['cat'] == 'FSM' or not fsm_only)]
    tp = {d['associated_transcript'] for d in tp_rows}; found = {d['associated_transcript'] for d in hit}
    m = {'truth': len(ids), 'models': n_models, 'TP': len(tp), 'RM_models': len(tp_rows), 'PTP': len(found - tp), 'FN': len(ids - found), 'FP': n_models - len(hit)}
    m['sensitivity'] = share(m['TP'], len(ids)); m['precision'] = share(m['RM_models'], n_models); m['nr_precision'] = share(m['TP'], n_models)
    m['pos_detection'] = share(len(found), len(ids)); m['false_discovery'] = share(m['FP'] + m['PTP'], n_models); m['false_detection'] = share(m['FP'], n_models)
    m['redundancy'] = share(len(hit), len(found)); s, p = m['sensitivity'], m['precision']; m['F1'] = round(2 * s * p / (s + p), 4) if s and p else 0.0
    return m

def spikes(rows):
    sirv = [d for d in rows if 'SIRV' in d['chrom']]; out = {}
    for k, sel, ids in (('spliced', [d for d in sirv if not LONG.search(d['chrom'])], [i for i in SIRV_IDS if not re.search(LONG.pattern + '[0-9]', i)]),
                        ('long', [d for d in sirv if LONG.search(d['chrom'])], [i for i in SIRV_IDS if re.search(LONG.pattern + '[0-9]', i)])):
        out[k] = truth_set(len(sel), [d for d in sel if d['cat'] in ('FSM', 'ISM')], ids, True)
    return out

def simulation(rows, counts, novel):
    """counts = {transcript: TPM} of the simulated transcripts (the code cuts on the TPM column), novel = ids hidden from the annotation participants had"""
    novel = set(novel); out = {}
    for k, ids in (('all', set(counts)), ('known', set(counts) - novel), ('known_1', {t for t, n in counts.items() if n >= 1} - novel), ('known_5', {t for t, n in counts.items() if n >= 5} - novel), ('novel', novel), ('novel_5', {t for t in novel if counts.get(t, 0) >= 5})):
        out[k] = truth_set(len(rows), rows, ids, False)
    # precision for novel transcripts (not in the code, which gives sensitivity only): of the models not associated with a known simulated transcript, the share that reference-match a novel one
    known = set(counts) - novel; rest = [d for d in rows if d['associated_transcript'] not in known]
    out['novel']['precision_novel'] = share(sum(d['rm'] and d['associated_transcript'] in novel for d in rest), len(rest)); out['novel']['models_not_known'] = len(rest)
    return out

def chains(junctions_path):
    """{isoform: 'chrom_strand_a_b_...'} = the consortium's LRGASP_id without the class prefix, from a SQANTI3 junction table"""
    j = collections.defaultdict(list); where = {}
    with open(junctions_path, newline='') as f:
        r = csv.reader(f, delimiter='\t'); h = [x.lower() for x in next(r)]; i, c, s, a, b = (h.index(k) for k in ('isoform', 'chrom', 'strand', 'genomic_start_coord', 'genomic_end_coord'))
        for row in r: j[row[i]].append((int(row[a]), int(row[b]))); where[row[i]] = (row[c], row[s])
    return {t: '_'.join([*where[t], *(f'{a}_{b}' for a, b in sorted(v))]) for t, v in j.items()}

def selftest():
    def row(**k):
        d = dict(chrom='chr1', cat='FSM', associated_transcript='T1', associated_gene='G1', rm=True, e5=True, e3=True, sj=True, cage=False, quant=False, intra=False, spike=False, exons='3', length='900', all_canonical='canonical', coding='coding'); d.update(k); return d
    r = [row(), row(associated_transcript='T1', rm=False), row(cat='ISM', associated_transcript='T2', e3=False), row(cat='NIC', associated_transcript='novel'), row(cat='NNC', associated_transcript='novel', sj=False)]
    m = classes(r); assert (m['FSM'], m['RM'], m['SRTM'], m['SNTM'], m['SRTM_share'], m['SNTM_share'], m['fsm_redundancy']) == (2, 1, 2, 1, 0.6667, 0.5, 2.0), m
    s = [row(chrom='SIRV1', associated_transcript='SIRV101', spike=True), row(chrom='SIRV1', associated_transcript='SIRV102', rm=False, spike=True), row(chrom='SIRV1', cat='NNC', associated_transcript='novel', spike=True),
         row(chrom='SIRV4001', associated_transcript='SIRV4001', spike=True), row(chrom='SIRV1', cat='ISM', associated_transcript='SIRV101', spike=True)]
    k = spikes(s); a, b = k['spliced'], k['long']
    assert (a['truth'], a['models'], a['TP'], a['PTP'], a['FP'], a['FN'], a['precision'], a['redundancy']) == (69, 4, 1, 1, 1, 67, 0.25, 1.5), a   # an ISM with good ends is no reference match
    assert (b['truth'], b['models'], b['TP'], b['sensitivity'], b['precision']) == (15, 1, 1, 0.0667, 1.0), b
    q = simulation([row(associated_transcript='K1'), row(associated_transcript='N1', cat='NIC'), row(associated_transcript='novel', cat='NNC', rm=False)], {'K1': 9, 'K2': 1, 'N1': 2}, ['N1'])
    assert (q['known']['sensitivity'], q['novel']['sensitivity'], q['all']['precision'], q['novel']['precision_novel'], q['novel_5']['truth']) == (0.5, 1.0, 0.6667, 0.5, 0), q
    assert load.__doc__ and near(-50) and not near(None) and not near(51)
    print('score selftest ok')

if __name__ == '__main__':
    selftest() if sys.argv[1:] == ['--selftest'] else print(classes(load(sys.argv[1])), spikes(load(sys.argv[1])))
