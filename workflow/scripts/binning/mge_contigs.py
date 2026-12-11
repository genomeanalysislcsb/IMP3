#!/usr/bin/env python3
"""Mobile genetic elements as bins of their own (IMP3 binning: mge: genomad).

split: reads the geNomad virus and plasmid summaries (and the CheckV quality summary), assigns every whole virus or
       plasmid contig to an MGE bin and writes the assembly and depth table without them for the binners.
       A contig called both virus and plasmid goes to the class with the higher geNomad score. Proviruses
       (seq_name contig|provirus_start_end) stay in their host contig and are listed separately.
merge: after MetaWrap, one table of MAG and MGE bins (contig, bin, type) and the proviruses per MAG.

Standard library only.
"""
import argparse
import csv
import gzip
import sys
from collections import Counter, defaultdict


def open_in(path):
    with open(path, 'rb') as f:
        magic = f.read(2)
    return gzip.open(path, 'rt') if magic == b'\x1f\x8b' else open(path)


def read_tsv(path):
    if not path:
        return []
    with open_in(path) as f:
        return list(csv.DictReader(f, delimiter='\t'))


def fnum(x, default=float('nan')):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def read_fasta(path):
    name, seq = None, []
    with open_in(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(seq)
                name, seq = line[1:].strip().split()[0], []
            else:
                seq.append(line.strip())
    if name is not None:
        yield name, ''.join(seq)


def write_fa(fh, name, seq, width=80):
    fh.write('>%s\n' % name)
    for i in range(0, len(seq), width):
        fh.write(seq[i:i + width] + '\n')


def split(a):
    checkv = {r['contig_id']: r for r in read_tsv(a.checkv)}
    calls = {}       # contig -> dict
    proviruses = []
    for r in read_tsv(a.virus):
        name = r['seq_name']
        if '|provirus' in name or r.get('topology', '') == 'Provirus':
            host = name.split('|provirus')[0]
            q = checkv.get(name, {})
            proviruses.append({'provirus': name, 'contig': host, 'coordinates': r.get('coordinates', ''),
                               'length': r.get('length', ''), 'virus_score': r.get('virus_score', ''),
                               'taxonomy': r.get('taxonomy', ''), 'checkv_quality': q.get('checkv_quality', ''),
                               'completeness': q.get('completeness', '')})
            continue
        calls[name] = {'contig': name, 'type': 'virus', 'length': r.get('length', ''),
                       'topology': r.get('topology', ''), 'virus_score': r.get('virus_score', ''), 'plasmid_score': '',
                       'n_hallmarks': r.get('n_hallmarks', ''), 'taxonomy': r.get('taxonomy', ''),
                       'conjugation_genes': '', 'amr_genes': ''}
    for r in read_tsv(a.plasmid):
        name = r['seq_name']
        p = {'contig': name, 'type': 'plasmid', 'length': r.get('length', ''), 'topology': r.get('topology', ''),
             'virus_score': '', 'plasmid_score': r.get('plasmid_score', ''), 'n_hallmarks': r.get('n_hallmarks', ''),
             'taxonomy': '', 'conjugation_genes': r.get('conjugation_genes', ''), 'amr_genes': r.get('amr_genes', '')}
        if name in calls:
            v = calls[name]
            v['plasmid_score'] = p['plasmid_score']
            v['conjugation_genes'], v['amr_genes'] = p['conjugation_genes'], p['amr_genes']
            if fnum(p['plasmid_score'], 0) > fnum(v['virus_score'], 0):
                v['type'] = 'plasmid'
                v['topology'], v['n_hallmarks'] = p['topology'], p['n_hallmarks']
            v['also_called'] = 'plasmid' if v['type'] == 'virus' else 'virus'
        else:
            calls[name] = p
    # short contigs stay with the binners (they are below every binner's cutoff anyway)
    short = [c for c, v in calls.items() if fnum(v['length'], 0) < a.min_length]
    for c in short:
        del calls[c]

    seqs = {'virus': open(a.virus_fa, 'w'), 'plasmid': open(a.plasmid_fa, 'w')}
    counter = Counter()
    n_in, n_out, bp_out = 0, 0, 0
    with open(a.out_assembly, 'w') as out:
        for name, seq in read_fasta(a.assembly):
            n_in += 1
            if name in calls:
                v = calls[name]
                counter[v['type']] += 1
                v['bin'] = '%s.%d' % (v['type'], counter[v['type']])
                v['length'] = len(seq)
                write_fa(seqs[v['type']], name, seq)
                n_out += 1
                bp_out += len(seq)
            else:
                write_fa(out, name, seq)
    for fh in seqs.values():
        fh.close()
    missing = [c for c, v in calls.items() if 'bin' not in v]
    if missing:
        sys.exit('geNomad contigs not in the assembly: %s' % ', '.join(missing[:5]))

    n_depth = 0
    with open_in(a.depth) as f, open(a.out_depth, 'w') as out:
        for line in f:
            if line.split('\t', 1)[0].strip() not in calls:
                out.write(line)
                n_depth += 1

    cols = ['contig', 'bin', 'type', 'length', 'topology', 'virus_score', 'plasmid_score', 'also_called',
            'n_hallmarks', 'taxonomy', 'conjugation_genes', 'amr_genes', 'checkv_quality', 'miuvig_quality',
            'completeness', 'contamination', 'checkv_provirus']
    with open(a.table, 'w') as out:
        out.write('\t'.join(cols) + '\n')
        for v in sorted(calls.values(), key=lambda v: (v['type'], int(v['bin'].split('.')[1]))):
            q = checkv.get(v['contig'], {})
            v.update({'checkv_quality': q.get('checkv_quality', ''), 'miuvig_quality': q.get('miuvig_quality', ''),
                      'completeness': q.get('completeness', ''), 'contamination': q.get('contamination', ''),
                      'checkv_provirus': q.get('provirus', '')})
            out.write('\t'.join(str(v.get(c, '')) for c in cols) + '\n')
    pcols = ['contig', 'provirus', 'coordinates', 'length', 'virus_score', 'taxonomy', 'checkv_quality', 'completeness']
    with open(a.proviruses, 'w') as out:
        out.write('\t'.join(pcols) + '\n')
        for p in proviruses:
            out.write('\t'.join(str(p.get(c, '')) for c in pcols) + '\n')
    print('contigs: %d; to MGE bins: %d (%d virus, %d plasmid; %.1f Mbp); proviruses kept in their contig: %d; '
          'shorter than %d nt left to the binners: %d; depth rows kept: %d'
          % (n_in, n_out, counter['virus'], counter['plasmid'], bp_out / 1e6, len(proviruses), a.min_length,
             len(short), n_depth))


def merge(a):
    mge = read_tsv(a.table)
    mge_contigs = {r['contig'] for r in mge}
    mags = []
    with open_in(a.mags) as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) >= 2 and p[0]:
                mags.append((p[0], p[1]))
    clash = [c for c, _ in mags if c in mge_contigs]
    if clash:
        sys.exit('contigs both in a MAG and an MGE bin: %s' % ', '.join(clash[:5]))
    contig2mag = dict(mags)
    with open(a.all_bins, 'w') as out:
        out.write('contig\tbin\ttype\n')
        for c, b in mags:
            out.write('%s\t%s\tMAG\n' % (c, b))
        for r in mge:
            out.write('%s\t%s\t%s\n' % (r['contig'], r['bin'], r['type']))
    prov = read_tsv(a.proviruses)
    per_mag = defaultdict(list)
    with open(a.mag_proviruses, 'w') as out:
        out.write('bin\tcontig\tprovirus\tcoordinates\tlength\tvirus_score\ttaxonomy\tcheckv_quality\tcompleteness\n')
        for p in prov:
            b = contig2mag.get(p['contig'], 'unbinned')
            per_mag[b].append(p)
            out.write('\t'.join([b, p['contig'], p['provirus'], p['coordinates'], p['length'], p['virus_score'],
                                 p['taxonomy'], p['checkv_quality'], p['completeness']]) + '\n')
    # one line per bin class: count, total length, CheckV quality (virus)
    quality = Counter(r['checkv_quality'] or 'NA' for r in mge if r['type'] == 'virus')
    n = Counter(r['type'] for r in mge)
    bp = Counter()
    for r in mge:
        bp[r['type']] += int(fnum(r['length'], 0))
    with open(a.stats, 'w') as out:
        out.write('class\tbins\tbp\tdetail\n')
        out.write('MAG\t%d\t\t%d contigs\n' % (len(set(contig2mag.values())), len(contig2mag)))
        out.write('virus\t%d\t%d\t%s\n' % (n['virus'], bp['virus'],
                  '; '.join('%s: %d' % (k, v) for k, v in sorted(quality.items()))))
        out.write('plasmid\t%d\t%d\t\n' % (n['plasmid'], bp['plasmid']))
        out.write('provirus\t%d\t\tin %d MAGs, %d in unbinned contigs\n'
                  % (len(prov), len([b for b in per_mag if b != 'unbinned']), len(per_mag.get('unbinned', []))))
    print('MAG contigs: %d; MGE bins: %d; proviruses: %d' % (len(contig2mag), len(mge), len(prov)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('split')
    s.add_argument('--assembly', required=True)
    s.add_argument('--depth', required=True)
    s.add_argument('--virus', required=True, help='geNomad <stem>_virus_summary.tsv')
    s.add_argument('--plasmid', required=True, help='geNomad <stem>_plasmid_summary.tsv')
    s.add_argument('--checkv', default='', help='CheckV quality_summary.tsv')
    s.add_argument('--min-length', type=int, default=1000)
    for o in ['--table', '--proviruses', '--virus-fa', '--plasmid-fa', '--out-assembly', '--out-depth']:
        s.add_argument(o, required=True)
    m = sub.add_parser('merge')
    for o in ['--mags', '--table', '--proviruses', '--all-bins', '--stats', '--mag-proviruses']:
        m.add_argument(o, required=True)
    a = ap.parse_args()
    split(a) if a.cmd == 'split' else merge(a)


if __name__ == '__main__':
    main()
