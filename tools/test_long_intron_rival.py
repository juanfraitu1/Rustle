"""long_intron_rival.py on a tiny BAM (audit 2026-12-21: one samtools call now fetches the reads of every long intron at once).
Two introns > 200 kb on one contig: the first has two primary reads, one with a near-tied secondary elsewhere (a rival) -> half
the reads have a rival -> doubtful, its transcript is dropped; the second has one read and no rival -> kept."""
import os, shutil, subprocess, sys
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SEQ = 'A' * 20

def rec(name, flag, pos, cigar, score, seq=SEQ):
    return '\t'.join([name, str(flag), 'chr1', str(pos), '60', cigar, '*', '0', '0', seq, '*', f'AS:i:{score}'])

@pytest.mark.skipif(shutil.which('samtools') is None, reason='needs samtools')
def test_doubtful_long_intron_is_dropped_and_the_other_kept(tmp_path):
    d = str(tmp_path)
    sam = ['@HD\tVN:1.6\tSO:coordinate', '@SQ\tSN:chr1\tLN:600000',
           rec('r1', 0, 100, '10M250000N10M', 100), rec('r2', 0, 100, '10M250000N10M', 100),
           rec('r1', 256, 1000, '20M', 95, '*'), rec('r2', 256, 2000, '20M', 50, '*'),
           rec('r3', 0, 300000, '10M250000N10M', 100)]
    open(f'{d}/a.sam', 'w').write('\n'.join(sam) + '\n')
    subprocess.run(f'samtools sort -o {d}/a.bam {d}/a.sam && samtools index {d}/a.bam', shell=True, check=True)
    gtf = ''
    for t, ex in (('t1', [(100, 109), (250110, 250119)]), ('t2', [(300000, 300009), (550010, 550019)])):
        at = f'gene_id "g{t}"; transcript_id "{t}";'
        gtf += f'chr1\tR\ttranscript\t{ex[0][0]}\t{ex[-1][1]}\t.\t+\t.\t{at}\n' + ''.join(f'chr1\tR\texon\t{a}\t{b}\t.\t+\t.\t{at}\n' for a, b in ex)
    open(f'{d}/f.gtf', 'w').write(gtf)
    subprocess.run([sys.executable, f'{HERE}/long_intron_rival.py', f'{d}/a.bam', f'{d}/f.gtf', f'{d}/o.gtf', f'{d}/o.tsv', '10', '2'], check=True)
    rows = [l.split('\t') for l in open(f'{d}/o.tsv').read().split('\n')[1:] if l]
    assert [r[1:3] + r[5:] for r in rows] == [['109', '250110', '2', '1', '1'], ['300009', '550010', '1', '0', '0']], rows
    kept = {l.split('transcript_id "')[1].split('"')[0] for l in open(f'{d}/o.gtf')}
    assert kept == {'t2'}
