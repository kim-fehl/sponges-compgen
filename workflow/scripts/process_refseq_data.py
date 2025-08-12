import re
from flashtext import KeywordProcessor
from Bio import SeqIO
import gzip

# Snakemake variables
faa_in      = snakemake.input.faa
gff_in      = snakemake.input.gff
map_tsv     = snakemake.output.name_mapping
gff_out     = snakemake.output.gff_renamed
faa_out     = snakemake.output.faa
log_file    = snakemake.log[0]
sample      = snakemake.wildcards['sample']

# Buffers and mappings
records = []
mrna_info = {}          # tid -> (gene_id, iso, product)
mapping   = []         # list of (old_tid, protein_id, new_tid, product)
seen      = set()      # track protein_ids written

# 1) Single-pass read: buffer all lines, collect mRNA info & CDS mappings
with open(gff_in) as gf:
    for line in gf:
        records.append(line)
        if line.startswith('#') or not line.strip():
            continue
        cols = line.rstrip('\n').split('\t', 8)
        seqid, src, feature, start, end, score, strand, phase, attrs = cols
        # parse attributes without leading semicolons
        attr = {}
        for kv in attrs.split(';'):
            if not kv:
                continue
            key, val = kv.split('=', 1)
            attr[key] = val
        # collect mRNA data
        if feature == 'mRNA':
            tid = attr.get('transcript_id')
            gene_id = re.sub(r".*GeneID:(\d+).*", r"\1", attrs)
            prod = attr.get('product', '').replace('%2C', ',').replace('%25', '%')
            iso = 'X0'
            m = re.search(r'variant X(\d+)', prod)
            if m:
                iso = 'X' + m.group(1)
            mrna_info[tid] = (gene_id, iso, prod)
        # collect CDS mapping if mRNA info exists
        elif feature == 'CDS':
            pid = attr.get('protein_id')
            parent = attr.get('Parent', '')
            if parent.startswith('rna-'):
                parent = parent[4:]
            if pid and parent in mrna_info and pid not in seen:
                gene_id, iso, prod = mrna_info[parent]
                base = re.sub(r"\.\d+$", '', pid)
                new_tid = f"{sample}.{base}.{gene_id}.{iso}"
                mapping.append((parent, pid, new_tid, prod))
                seen.add(pid)

# 2) Write mapping TSV
with open(map_tsv, 'w') as mf:
    mf.write("transcript_id\tprotein_id\tnew_transcript_ID\tprotein_descr\n")
    for old_tid, pid, new_tid, prod in mapping:
        mf.write(f"{old_tid}\t{pid}\t{new_tid}\t{prod}\n")

# 3) Build FlashText replacer including exon contexts
kp = KeywordProcessor(case_sensitive=True)
for old_tid, pid, new_tid, _ in mapping:
    # replace attribute tags
    for tag in ('ID', 'Parent', 'Name', 'transcript_id'):
        kp.add_keyword(f"{tag}={old_tid}", f"{tag}={new_tid}")
        kp.add_keyword(f"{tag}=rna-{old_tid}", f"{tag}=rna-{new_tid}")
    # generic replace to catch exon-<old_tid>-<n>
    kp.add_keyword(old_tid, new_tid)
    kp.add_keyword(f"rna-{old_tid}", f"rna-{new_tid}")

# 4) Write filtered & renamed GFF (gzipped)
with gzip.open(gff_out, 'wt') as outf:
    for line in records:
        if line.startswith('#') or not line.strip():
            outf.write(line)
            continue
        parts = line.rstrip('\n').split('\t', 8)
        if parts[2] == 'cDNA_match':
            continue
        parts[8] = kp.replace_keywords(parts[8])
        outf.write("\t".join(parts) + "\n")

# 5) Rename FASTA headers
fmap = {pid: new_tid for _, pid, new_tid, _ in mapping}
with open(faa_in) as inf, open(faa_out, 'w') as outf:
    for rec in SeqIO.parse(inf, 'fasta'):
        orig = rec.id.split()[0]
        if orig in fmap:
            rec.id = fmap[orig]
            rec.description = ''
        SeqIO.write(rec, outf, 'fasta')

# 6) Log completion
with open(log_file, 'a') as lg:
    lg.write('processed successfully\n')
