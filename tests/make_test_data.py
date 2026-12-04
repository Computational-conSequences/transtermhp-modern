#!/usr/bin/env python3
"""Generate the synthetic test data in tests/data.

A random 200 kb "genome" with 142 genes, a terminator-like hairpin planted
after the 3' end of each gene, written as the same annotation in every input
format TransTermHP reads. Needs Biopython (for the GenBank/EMBL files).
The generated files are committed, so this only needs to be re-run if the
test data must change.
"""
import gzip, os, random
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, SimpleLocation, CompoundLocation

D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(D, exist_ok=True)
P = lambda n: os.path.join(D, n)
ACC, L = "NC_999999.1", 200000
comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
rc = lambda s: ''.join(comp[c] for c in reversed(s))

random.seed(1)
seq = [random.choice('ACGT') for _ in range(L)]
genes, pos, i = [], 500, 0
while pos < L - 3000:
    glen = random.randint(300, 2000) // 3 * 3
    strand = random.choice('+-')
    genes.append((pos + 1, pos + glen, strand, f"b{i:04d}", f"gen{i}", f"protein {i}, putative"))
    gap = random.randint(60, 300)
    stem = ''.join(random.choice('GC') for _ in range(8))
    term = stem + 'TTCG' + rc(stem) + 'TTTTTTTT'
    tpos = pos + glen + 15
    if strand == '-':
        term = rc(term); tpos = pos - len(term) - 15
    if tpos > 0:
        seq[tpos:tpos + len(term)] = list(term)
    pos += glen + gap; i += 1
S = ''.join(seq)
trna = (genes[3][1] + 30, genes[3][1] + 105)

def gzw(name, text):
    with gzip.GzipFile(P(name), 'wb', mtime=0) as f:
        f.write(text.encode())

fasta = f">{ACC} synthetic\n" + '\n'.join(S[j:j + 70] for j in range(0, L, 70)) + "\n"
gzw("g.fna.gz", fasta)

# .ptt: chrom id is the file name without extension
ptt = "synthetic\n%d proteins\nLocation\tStrand\tLength\tPID\tGene\tSynonym\tCode\tCOG\tProduct\n" % len(genes)
ptt += ''.join(f"{a}..{b}\t{s}\t{(b-a+1)//3-1}\t-\t{g}\t{lt}\t-\t-\t{p}\n" for a, b, s, lt, g, p in genes)
open(P(f"{ACC}.ptt"), 'w').write(ptt)
open(P("g.coords"), 'w').write(''.join(
    f"{g} {a if s == '+' else b} {b if s == '+' else a} {ACC}\n" for a, b, s, lt, g, p in genes))
open(P("g.bed"), 'w').write("track name=genes\n" + ''.join(
    f"{ACC}\t{a-1}\t{b}\t{g}\t0\t{s}\n" for a, b, s, lt, g, p in genes))
open(P("g.gtf"), 'w').write(''.join(
    f'{ACC}\tsyn\tCDS\t{a}\t{b}\t.\t{s}\t0\tgene_id "{lt}"; transcript_id "{lt}.t1"; gene_name "{g}";\n'
    for a, b, s, lt, g, p in genes))

# GFF3 in NCBI style: gene + CDS lines, a CDS split over two lines,
# an origin-spanning CDS, a tRNA, %-escaped values
gff = "##gff-version 3\n##sequence-region %s 1 %d\n" % (ACC, L)
gff += f"{ACC}\tRefSeq\tregion\t1\t{L}\t.\t+\t.\tID={ACC}:1..{L};Is_circular=true\n"
for k, (a, b, s, lt, g, p) in enumerate(genes):
    gff += f"{ACC}\tRefSeq\tgene\t{a}\t{b}\t.\t{s}\t.\tID=gene-{lt};Name={g};gene={g};locus_tag={lt}\n"
    pe = p.replace(',', '%2C')
    segs = [(a, a + 99), (a + 99, b)] if k == 5 else [(a, b)]
    for x, y in segs:
        gff += f"{ACC}\tRefSeq\tCDS\t{x}\t{y}\t.\t{s}\t0\tID=cds-X{k};Parent=gene-{lt};gene={g};locus_tag={lt};product={pe}\n"
gff += f"{ACC}\tRefSeq\tCDS\t{L-100}\t{L}\t.\t+\t0\tID=cds-wrap;gene=wrapG\n"
gff += f"{ACC}\tRefSeq\tCDS\t1\t200\t.\t+\t0\tID=cds-wrap;gene=wrapG\n"
gff += f"{ACC}\tRefSeq\ttRNA\t{trna[0]}\t{trna[1]}\t.\t+\t.\tID=rna-1;gene=thrW;product=tRNA-Thr\n"
gzw("g.gff.gz", gff)
gzw("prokka.gff.gz", gff + "##FASTA\n" + fasta)   # single-file GFF

# GenBank / EMBL built from the GFF
def record(acc, S, features, desc):
    r = SeqRecord(Seq(S), id=acc, name=acc.split('.')[0], description=desc)
    r.annotations = {'molecule_type': 'DNA', 'topology': 'circular',
                     'accessions': [acc.split('.')[0]], 'sequence_version': 1}
    r.features = features
    return r

feats = {}
for line in gff.splitlines():
    if line.startswith('#'): continue
    c = line.split('\t')
    if c[2] == 'region': continue
    a = dict(kv.split('=', 1) for kv in c[8].split(';'))
    st = -1 if c[6] == '-' else 1
    loc = SimpleLocation(int(c[3]) - 1, int(c[4]), strand=st)
    feats.setdefault((c[2], a['ID']), [[], c[2], a])[0].append(loc)
F = []
for locs, typ, a in feats.values():
    if locs[0].strand == -1: locs = locs[::-1]
    loc = CompoundLocation(locs) if len(locs) > 1 else locs[0]
    q = {k: [a[k]] for k in ('gene', 'locus_tag') if k in a}
    if 'product' in a:
        q['product'] = [a['product'].replace('%2C', ',') +
                        (" with an extra long description so that the qualifier value wraps over several lines of the flat file" if typ == 'CDS' else '')]
    F.append(SeqFeature(loc, type=typ, qualifiers=q))
r1 = record(ACC, S, F, "synthetic test genome, with a long definition line that wraps across lines")
Pl = S[50000:80000]
r2 = record("NC_999998.1", Pl, [
    SeqFeature(SimpleLocation(999, 2500, 1), type='CDS', qualifiers={'gene': ['repA'], 'product': ['replication protein']}),
    SeqFeature(SimpleLocation(5000, 6200, -1), type='CDS', qualifiers={'locus_tag': ['pX_02']})], "plasmid")

def gz_seqio(recs, name, fmt):
    import io
    h = io.StringIO(); SeqIO.write(recs, h, fmt); gzw(name, h.getvalue())
gz_seqio([r1], "g.gbff.gz", "genbank")
gz_seqio([r1], "g.embl.gz", "embl")
gz_seqio([r1, r2], "two.gbff.gz", "genbank")
# fasta + GFF equivalent of two.gbff
gzw("two.fna.gz", f">{ACC}\n{S}\n>NC_999998.1\n{Pl}\n")
gzw("two.gff.gz", gff + "NC_999998.1\tx\tCDS\t1000\t2500\t.\t+\t0\tID=a;gene=repA;product=replication protein\n"
                       "NC_999998.1\tx\tCDS\t5001\t6200\t.\t-\t0\tID=b;locus_tag=pX_02\n")

# hand-written NCBI-style GenBank record with awkward syntax
random.seed(3)
Q = ''.join(random.choice('acgt') for _ in range(3000))
origin = ''.join(f"{i+1:>9} " + ' '.join(Q[j:j+10] for j in range(i, min(i+60, len(Q)), 10)) + "\n"
                 for i in range(0, len(Q), 60))
hdr = '''LOCUS       NZ_TEST01            3000 bp    DNA     circular CON 01-JAN-2026
DEFINITION  Testus bacterium strain X chromosome, complete genome.
ACCESSION   NZ_TEST01
VERSION     NZ_TEST01.2
DBLINK      BioProject: PRJNA1
KEYWORDS    RefSeq.
SOURCE      Testus bacterium
  ORGANISM  Testus bacterium
            Bacteria; Pseudomonadota.
REFERENCE   1  (bases 1 to 3000)
  AUTHORS   Someone,A.
  TITLE     Direct Submission
COMMENT     ##Genome-Annotation-Data-START##
            Annotation Pipeline :: NCBI PGAP
            ##Genome-Annotation-Data-END##
FEATURES             Location/Qualifiers
     source          1..3000
                     /organism="Testus bacterium"
                     /mol_type="genomic DNA"
     gene            <1..>300
                     /locus_tag="T_0001"
     CDS             <1..>300
                     /locus_tag="T_0001"
                     /note="partial; a note containing ""quoted"" words and
                     a / slash"
                     /translation="MKKLLLAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA
                     AAAAAA"
     CDS             complement(order(400..500,
                     600..700))
                     /locus_tag="T_0002"
                     /product="split onto two lines"
     CDS             join(OTHER01.1:1..50,900..1000)
                     /gene="remX"
     CDS             join(1100..1200,complement(1300..1400))
                     /gene="transX"
     CDS             complement(1500..1800)
                     /pseudo
                     /locus_tag="T_0005"
     misc_feature    1900..1950
                     /note="ignored by default"
'''
open(P("quirky.gbk"), 'w').write(hdr + "BASE COUNT      750 a    750 c    750 g    750 t\nORIGIN      \n" + origin + "//\n")
open(P("noseq.gbk"), 'w').write(hdr + "CONTIG      join(NZ_TEST01:1..3000)\n//\n")
print("test data written to", D)
