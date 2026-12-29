"""Makes small, repeatable input files for tests/run.sh."""
import os
import random
import sys

out = sys.argv[1]
os.makedirs(out, exist_ok=True)
rng = random.Random(7)


def write(name, lines):
    with open(os.path.join(out, name), "w") as f:
        f.writelines(line + "\n" for line in lines)


def profile_rows(names, samples, programs=8, blocks=False):
    """One row per name. With `blocks`, names that are close together in the
    list also have similar profiles."""
    base = [[rng.gammavariate(1.5, 2) for _ in range(samples)] for _ in range(programs)]
    rows = []
    for i, name in enumerate(names):
        program = base[i * programs // len(names)] if blocks else rng.choice(base)
        scale = rng.gammavariate(2, 1)
        values = [0 if rng.random() < 0.15 else v * scale * rng.gammavariate(5, 0.2) for v in program]
        rows.append(name + "\t" + "\t".join("%.4f" % v for v in values))
    return rows


# Genes on three chromosomes, some near the start of one and some past 2^24.
chroms = {"chr1": 60_000_000, "chr2": 9_000_000, "chrX": 3_000_000}
genes = []
gtf = ["#!test"]
for i in range(900):
    chrom = rng.choice(list(chroms))
    start = rng.randrange(1000, chroms[chrom])
    strand = rng.choice("+-")
    ensembl, name = "ENSG%06d" % i, "Gene%d" % i
    genes.append((ensembl, name))
    for transcript in ("protein_coding", "retained_intron") if i % 5 == 0 else ("protein_coding",):
        for exon in range(rng.randrange(1, 4)):
            a = start + exon * 700 - (0 if transcript == "protein_coding" else 5000)
            if a < 1:
                continue
            gtf.append("\t".join([chrom, "test", "exon", str(a), str(a + 200), ".", strand, ".",
                                  'gene_id "%s.%d"; gene_type "protein_coding"; gene_name "%s"; transcript_type "%s";'
                                  % (ensembl, i % 3 + 1, name, transcript)]))
write("genes.gtf", gtf)
write("rna.tsv", profile_rows([name for _, name in genes], 11))
write("rna_ensembl.tsv", profile_rows(["%s.2" % e for e, _ in genes], 11, blocks=True))
write("rna_samples.txt", ["sample%d" % i for i in range(11)])

regions = []
for _ in range(750):
    chrom = rng.choice(list(chroms))
    start = rng.randrange(0, chroms[chrom])
    stop = start + rng.randrange(150, 90_000)
    regions.append("%s:%d-%d" % (chrom, start, stop))
    regions.append("%s:%d-%d" % (chrom, stop + 1, stop + 500))
write("atac.tsv", profile_rows(regions, 9, programs=40, blocks=True))
write("atac_samples.txt", ["cell%d" % i for i in range(9)])

# GO: a small tree of terms, and genes that carry them in blocks.
obo = ["format-version: 1.2", ""]
for t in range(60):
    obo += ["[Term]", "id: GO:%07d" % t, "name: process %d" % t, "namespace: test"]
    if t:
        obo.append("is_a: GO:%07d ! parent" % ((t - 1) // 3))
    obo.append("")
write("go.obo", obo)
write("gene_info", ["#tax_id\tGeneID\tSymbol\tLocusTag\tSynonyms\tdbXrefs"] +
      ["9606\t%d\t%s\t-\t-\tMIM:%d|Ensembl:%s" % (i + 1000, name, i, e) for i, (e, name) in enumerate(genes)])
write("gene2go", ["#tax_id\tGeneID\tGO_ID"] +
      ["9606\t%d\tGO:%07d" % (i + 1000, (i // 20 + rng.randrange(3)) % 60) for i in range(len(genes)) for _ in range(2)])

# Peaks and reads.
peak_files, sam_files = [], []
for s in range(3):
    peaks = []
    for _ in range(400):
        chrom = rng.choice(list(chroms))
        start = rng.randrange(0, chroms[chrom])
        peaks.append("%s\t%d\t%d" % (chrom, start, start + 400))
    write("peaks%d.bed" % s, peaks)
    peak_files.append(os.path.join(out, "peaks%d.bed" % s))
    reads = ["@SQ\tSN:chr1\tLN:60000000"]
    for r in range(4000):
        chrom = rng.choice(list(chroms) + ["*", "chrM"])
        position = 0 if chrom == "*" else rng.randrange(1, chroms.get(chrom, 16000))
        reads.append("r%d\t0\t%s\t%d\t30\t36M\t*\t0\t0\t%s\t*" % (r, chrom, position, "A" * 36))
    write("reads%d.sam" % s, reads)
    sam_files.append(os.path.join(out, "reads%d.sam" % s))
write("peaks.list", peak_files)
write("sams.list", sam_files)
