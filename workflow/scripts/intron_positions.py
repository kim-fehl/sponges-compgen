#!/usr/bin/env python
# coding: utf-8

# # Intron Impact and Evolutionary Mapping Pipeline
# 
# This pipeline processes genomic and transcriptomic data to analyze introns and their impact on coding sequences. The pipeline:
# * Parses a GFF file to extract exon, CDS, and UTR information
# * Calculates intron positions, lengths, and frameshifts relative to transcription start sites (TSS) and coding sequences (CDS). 
# * Derives amino acid sequences by removing alignment gaps from a protein multiple-sequence alignment (FASTA),  
#   mapping each transcript to its gapless sequence using a fuzzy ID matching approach.  
# * Outputs dataframe with intron metadata, amino acid properties (e.g., length, affected residue),  
#   and cross-species alignment mappings to human sequences, enabling downstream evolutionary and functional analyses.

# In[1]:


from Bio import SeqIO
from collections import namedtuple
import pandas as pd
import re
import gzip
from io import StringIO  


# # 1. Splitting to exons/introns segments (helper functions)

# In[2]:


#
# 1. Split an exon into sub-segments (CDS vs non-CDS)
#
def split_exon_into_subsegments(exon_start, exon_end, cds_exons, exon_index):
    """
    Splits a single exon into contiguous sub-segments that are either
    in-CDS or out-of-CDS. Returns a list of dicts with segment info.

    Each dict has keys:
        - start
        - end
        - type          (always 'exon' here)
        - in_cds        (bool)
        - exon_index
        - length
        - cds_len_start (will be filled later, 0 for now)
        - cds_len_end   (will be filled later, 0 for now)
    """
    start, end = sorted([exon_start, exon_end])  # ensure start < end
    positions = {start, end + 1}

    # Collect internal CDS breakpoints that overlap [start, end]
    for (cs, ce) in cds_exons:
        cs, ce = sorted([cs, ce])
        if ce < start or cs > end:
            continue
        positions.update([max(start, cs), min(end + 1, ce + 1)])
    
    positions = sorted(positions)

    segments = []
    for i in range(len(positions) - 1):
        seg_start = positions[i]
        seg_end   = positions[i+1] - 1
        if seg_start > seg_end:
            continue

        # Check overlap with any CDS region
        in_cds = any(
            not (ce0 < seg_start or cs0 > seg_end)
            for (cstart, cend) in cds_exons
            for (cs0, ce0) in [(min(cstart, cend), max(cstart, cend))]
        )

        segments.append({
            'start':         seg_start,
            'end':           seg_end,
            'type':          'exon',
            'in_cds':        in_cds,
            'exon_index':    exon_index,
            'length':        seg_end - seg_start + 1,
            'cds_len_start': 0,  # updated later
            'cds_len_end':   0   # updated later
        })
    return segments


#
# 2. Build a DataFrame of segments (exons + introns) with CDS lengths.
#
def build_segments_with_introns(dna_exons, dna_cds, strand):
    """
    Splits all exons by CDS, sorts them according to transcript direction,
    inserts introns, re-sorts, and computes cumulative CDS lengths.

    Returns a pd.DataFrame with columns:
        [start, end, type, in_cds, exon_index, length,
         cds_len_start, cds_len_end]
    """
    # Normalize exons/CDS
    norm_exons = [tuple(sorted([s,e])) for (s,e) in dna_exons]
    norm_cds   = [tuple(sorted([s,e])) for (s,e) in dna_cds]

    # 1. Split exons into in-CDS / out-of-CDS subsegments
    all_segments = []
    for exon_idx, (ex_start, ex_end) in enumerate(norm_exons):
        segs = split_exon_into_subsegments(ex_start, ex_end, norm_cds, exon_idx)
        all_segments.extend(segs)
    
    # 2. Sort in transcription order
    reverse_order = (strand == '-')
    all_segments.sort(key=lambda d: d['start'], reverse=reverse_order)

    # 3. Insert introns between exons from different exon_index
    segments_with_introns = []
    for i, seg in enumerate(all_segments):
        segments_with_introns.append(seg)
        if i < len(all_segments) - 1:
            nxt = all_segments[i+1]
            # If next segment is from a different exon => there's an intron
            if seg['exon_index'] != nxt['exon_index']:
                if not reverse_order:
                    intron_start = seg['end'] + 1
                    intron_end   = nxt['start'] - 1
                else:
                    intron_start = nxt['end'] + 1
                    intron_end   = seg['start'] - 1

                intron_s, intron_e = sorted([intron_start, intron_end])
                if intron_s <= intron_e:
                    segments_with_introns.append({
                        'start':         intron_s,
                        'end':           intron_e,
                        'type':          'intron',
                        'in_cds':        seg['in_cds'] and nxt['in_cds'],
                        'exon_index':    None,
                        'length':        intron_e - intron_s + 1,
                        'cds_len_start': 0,
                        'cds_len_end':   0
                    })

    # 4. Re-sort after adding introns
    segments_with_introns.sort(key=lambda d: d['start'], reverse=reverse_order)

    # 5. Calculate cumulative CDS length
    cds_length = 0
    for seg in segments_with_introns:
        if seg['type'] == 'exon' and seg['in_cds']:
            seg['cds_len_start'] = cds_length
            cds_length += seg['length']
            seg['cds_len_end'] = cds_length
        else:
            seg['cds_len_start'] = cds_length
            seg['cds_len_end']   = cds_length

    return pd.DataFrame(segments_with_introns)


#
# 3. Extract intron data (frameshifts, positions) from the segments
#
def extract_intron_data(segments_df, strand):
    """
    Given a DataFrame of segments (exons & introns) with cumulative CDS lengths,
    compute intron frameshift data. Returns a list of dicts with:
        - intron_number
        - intron_start, intron_end
        - intron_length
        - in_cds
        - aa_pos
        - frameshift
    Note: intron_start > intron_end if strand == '-'.
    """
    intron_number = 0
    results = []

    # We walk segments in DataFrame order
    for i in range(len(segments_df)):
        seg = segments_df.iloc[i]
        if seg['type'] != 'intron':
            continue

        intron_number += 1
        intron_start, intron_end = seg['start'], seg['end']

        # Frameshift (if in_cds = True)
        aa_pos = None
        frshft = None
        if seg['in_cds']:
            cds_pos = 0
            if strand == '+':
                # find previous in-CDS exon in the table
                for j in range(i-1, -1, -1):
                    if (segments_df.iloc[j]['type'] == 'exon' and 
                        segments_df.iloc[j]['in_cds']):
                        cds_pos = segments_df.iloc[j]['cds_len_end']
                        break
            else:
                # find next in-CDS exon in the table
                for j in range(i+1, len(segments_df)):
                    if (segments_df.iloc[j]['type'] == 'exon' and
                        segments_df.iloc[j]['in_cds']):
                        cds_pos = segments_df.iloc[j]['cds_len_start']
                        break

            aa_pos = (cds_pos // 3) + 1
            frshft = cds_pos % 3

        # If strand == '-' => flip so intron_start > intron_end
        if strand == '-' and intron_start < intron_end:
            intron_start, intron_end = intron_end, intron_start

        results.append({
            'intron_number':  intron_number,
            'intron_start':   intron_start,
            'intron_end':     intron_end,
            'intron_length':  seg['length'],
            'in_cds':         seg['in_cds'],
            'aa_pos':    aa_pos,
            'frameshift':     frshft
        })
    return results


# # 2. Calculating amino acid impact of introns 

# In[13]:


#
# 4. Main function to compute introns & frameshifts from exons/CDS
#
def compute_intron_frameshifts(dna_exons, dna_cds, strand):
    """
    Given exon/CDS definitions and strand, returns a list of intron data dicts:
      - intron_number
      - intron_start, intron_end (final genomic orientation)
      - intron_length
      - in_cds
      - aa_pos
      - frameshift
    """
    segments_df = build_segments_with_introns(dna_exons, dna_cds, strand)
    return extract_intron_data(segments_df, strand)

def process_gff_and_annotate_introns(gff_file, ids, id_type='mrna'):
    """
    Processes a GFF file by filtering lines based on a list of query id substrings and then
    parsing and annotating introns. It also computes a transcript-to-protein mapping from CDS
    lines that contain a 'protein_id' attribute.

    Parameters:
      gff_file: Path to the GFF file.
      ids: List of id substrings to search for (e.g. ['XM_064549638', 'XM_064549637'] for transcripts,
           or ['XP_064405708', 'XP_064405707'] for proteins).
      id_type: Either 'mrna' or 'protein'. This controls the filtering logic.
      
    Returns:
      A pandas DataFrame with columns:
         - seqid             (chrom/contig)
         - transcript_id
         - strand
         - intron_number
         - intron_start, intron_end
         - intron_length
         - in_cds
         - aa_pos, frameshift
         - rel_coord_tss
         - rel_coord_cds
         - transcript_length (full transcript length, including 5' UTR + exons)
         - protein_id        (if available, derived from the CDS records)
    """
    if not isinstance(ids, list):
        raise ValueError("ids should be a list of strings")
    
    # --- Internal helper functions ---
    def parse_attributes(attr_str):
        """Parses a semicolon-separated GFF attributes string into a dictionary."""
        attrs = {}
        for item in attr_str.split(";"):
            if "=" in item:
                key, value = item.split("=", 1)
                attrs[key.strip()] = value.strip()
        return attrs

    def parse_line(line):
        """Splits a line into fields and returns the fields and parsed attributes."""
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9:
            return None, None
        return fields, parse_attributes(fields[8])

    # --- Load all non-comment lines from the file into memory (support gzipped files) ---
    if gff_file.endswith('.gz'):
        opener = lambda f: gzip.open(f, 'rt')
    else:
        opener = open
    with opener(gff_file) as f:
        all_lines = [line for line in f if not (line.startswith("#") or not line.strip())]

    # --- Step 1. Compute transcript-to-protein mapping (always computed) ---
    transcript_to_protein = {}
    for line in all_lines:
        fields, attrs = parse_line(line)
        if not fields:
            continue
        # For CDS lines that contain both protein_id and Parent, record mapping(s)
        if fields[2] == "CDS" and "protein_id" in attrs and "Parent" in attrs:
            for tid in attrs["Parent"].split(","):
                if tid not in transcript_to_protein:
                    transcript_to_protein[tid] = attrs["protein_id"]

    # --- Step 2. Filter GFF lines according to id_type ---
    def filter_by_mrna():
        matching_genes = set()
        results = []
        # First pass: record gene IDs from mRNA lines that fuzzy-match any given transcript id.
        for line in all_lines:
            fields, attrs = parse_line(line)
            if not fields:
                continue
            raw_attr = fields[8]
            if any(q in raw_attr for q in ids) and fields[2] == "mRNA" and "Parent" in attrs:
                matching_genes.update(attrs["Parent"].split(","))
        # Second pass: include any line that either directly contains one of the transcript id substrings
        # or is linked (via Parent or ID) to one of the recorded gene ids.
        for line in all_lines:
            fields, attrs = parse_line(line)
            if not fields:
                continue
            raw_attr = fields[8]
            if any(q in raw_attr for q in ids):
                results.append(line.rstrip("\n"))
            else:
                if "Parent" in attrs:
                    for gene in attrs["Parent"].split(","):
                        if gene in matching_genes:
                            results.append(line.rstrip("\n"))
                            break
                elif "ID" in attrs:
                    if attrs["ID"] in matching_genes:
                        results.append(line.rstrip("\n"))
        return results

    def filter_by_protein():
        matching_mrnas = set()
        matching_genes = set()
        results = []
        # First pass: scan CDS lines that fuzzy-match a protein id substring.
        for line in all_lines:
            fields, attrs = parse_line(line)
            if not fields:
                continue
            raw_attr = fields[8]
            if fields[2] == "CDS" and any(q in raw_attr for q in ids) and "Parent" in attrs:
                matching_mrnas.update(attrs["Parent"].split(","))
        # Second pass: from mRNA lines corresponding to matching transcripts, record gene IDs.
        for line in all_lines:
            fields, attrs = parse_line(line)
            if not fields:
                continue
            if fields[2] == "mRNA" and "ID" in attrs and attrs["ID"] in matching_mrnas and "Parent" in attrs:
                matching_genes.update(attrs["Parent"].split(","))
        # Third pass: include any line that either directly contains one of the protein id substrings
        # or is linked via Parent/ID to one of the collected transcript or gene IDs.
        for line in all_lines:
            fields, attrs = parse_line(line)
            if not fields:
                continue
            raw_attr = fields[8]
            if any(q in raw_attr for q in ids):
                results.append(line.rstrip("\n"))
            else:
                if "Parent" in attrs:
                    for par in attrs["Parent"].split(","):
                        if par in matching_mrnas or par in matching_genes:
                            results.append(line.rstrip("\n"))
                            break
                elif "ID" in attrs:
                    if attrs["ID"] in matching_mrnas or attrs["ID"] in matching_genes:
                        results.append(line.rstrip("\n"))
        return results

    if id_type == 'mrna':
        filtered_lines = filter_by_mrna()
    elif id_type == 'protein':
        filtered_lines = filter_by_protein()
    else:
        raise ValueError("id_type must be either 'mrna' or 'protein'")

    # --- Step 3. Parse the filtered GFF lines and annotate introns ---
    df = pd.read_csv(
        StringIO('\n'.join(filtered_lines)), sep='\t', comment='#', header=None,
        names=['seqid', 'source', 'feature_type', 'start', 'end',
               'score', 'strand', 'phase', 'attributes']
    )

    # Helper: extract transcript id from a Parent attribute.
    def get_parent_id(attr):
        m = re.search(r'Parent=([^;]+)', str(attr))
        return m.group(1) if m else None

    exon_df = df[df.feature_type == 'exon'].copy()
    cds_df  = df[df.feature_type == 'CDS'].copy()
    utr5_df = df[df.feature_type == 'five_prime_UTR'].copy()

    exon_df['transcript_id'] = exon_df['attributes'].apply(get_parent_id)
    cds_df['transcript_id']  = cds_df['attributes'].apply(get_parent_id)
    utr5_df['transcript_id'] = utr5_df['attributes'].apply(get_parent_id)
    
    # print(exon_df)
    records = []
    for tid, exon_group in exon_df.groupby('transcript_id'):
        strand = exon_group.iloc[0]['strand']
        seqid  = exon_group.iloc[0]['seqid']

        # Exon coordinates.
        dna_exons = [(row.start, row.end) for _, row in exon_group.iterrows()]
        # CDS coordinates.
        this_cds = cds_df[cds_df['transcript_id'] == tid]
        if this_cds.empty:
            continue  # Skip non-coding transcripts.
        dna_cds = [(row.start, row.end) for _, row in this_cds.iterrows()]
        # 5' UTR coordinates.
        this_utr5 = utr5_df[utr5_df['transcript_id'] == tid]
        dna_utr5 = [(r.start, r.end) for _, r in this_utr5.iterrows()]

        # Determine TSS.
        exon_starts = [min(a, b) for (a, b) in dna_exons]
        exon_ends   = [max(a, b) for (a, b) in dna_exons]
        utr5_starts = [min(a, b) for (a, b) in dna_utr5] if dna_utr5 else []
        utr5_ends   = [max(a, b) for (a, b) in dna_utr5] if dna_utr5 else []
        if strand == '+':
            tss = min(exon_starts + utr5_starts) if utr5_starts else min(exon_starts)
        else:
            tss = max(exon_ends + utr5_ends) if utr5_ends else max(exon_ends)

        # Determine CDS start.
        cds_starts = [min(a, b) for (a, b) in dna_cds]
        cds_ends   = [max(a, b) for (a, b) in dna_cds]
        cds_start  = min(cds_starts) if strand == '+' else max(cds_ends)

        # Full transcript length (exons + 5' UTR).
        all_starts = exon_starts + (utr5_starts if utr5_starts else [])
        all_ends   = exon_ends   + (utr5_ends if utr5_ends else [])
        transcript_start = min(all_starts)
        transcript_end   = max(all_ends)
        transcript_length = abs(transcript_end - transcript_start) + 1

        # Compute introns (assumes compute_intron_frameshifts is defined elsewhere).
        intron_list = compute_intron_frameshifts(dna_exons, dna_cds, strand)
        for intr in intron_list:
            istart, iend = intr['intron_start'], intr['intron_end']
            if strand == '+':
                rel_tss = istart - tss + 1
                rel_cds = istart - cds_start + 1
            else:
                rel_tss = tss - iend + 1
                rel_cds = cds_start - iend + 1

            records.append({
                'transcript_id':  tid,
                'seqid':          seqid,
                'intron_number':  intr['intron_number'],
                'intron_start':   istart,
                'intron_end':     iend,
                'strand':         strand,
                'intron_length':  intr['intron_length'],
                'in_cds':         intr['in_cds'],
                'frameshift':     intr['frameshift'],
                'rel_coord_tss':  rel_tss,
                'rel_coord_cds':  rel_cds,
                'aa_pos':         intr['aa_pos'],
                'transcript_length': transcript_length
            })

    df_introns = pd.DataFrame(records)
    # Add protein_id column using the transcript_to_protein mapping.
    # print(df_introns)
    df_introns['protein_id'] = df_introns['transcript_id'].map(transcript_to_protein)
    return df_introns


# # 3. Adding human info

# In[4]:


# #
# # 6. Add amino-acid info and sequence lengths from the transcript FASTA

# def add_amino_acid_info(
#     introns_df,
#     alignment_fasta,
#     transcript_col="transcript_id",
#     aa_col="aa_pos"
# ):
#     """
#     This function:
#       - Uses the *full* transcript ID as the dictionary key, e.g. 'Em0002g412a.t1'.
#       - For matching in the alignment FASTA, we take the substring before the first dot.

#     We then build columns:
#       - 'aa'         : the amino acid at position aa_col (1-based)
#       - 'aa_length'  : length of the dealigned sequence
#       - 'cds_length' : 3 * aa_length
#     """
#     # 1) Build a list of original transcript IDs and the prefix (before first dot)
#     #    Example: "Em0002g412a.t1" => prefix "Em0002g412a"
#     #    We'll keep a dictionary mapping: full_id -> prefix
#     full_to_prefix = {}
#     for tid in introns_df[transcript_col].unique():
#         prefix = tid.split(".")[0]
#         full_to_prefix[tid] = prefix

#     # 2) Parse alignment and build a map: prefix -> gapless sequence
#     #    The logic is: if prefix is in rec.id, store the gapless seq.
#     prefix_seq_map = {}
#     all_records = list(SeqIO.parse(alignment_fasta, "fasta"))
#     for rec in all_records:
#         gapless_seq = str(rec.seq).replace('-', '')
#         for prefix in set(full_to_prefix.values()):
#             if prefix in rec.id:
#                 prefix_seq_map[prefix] = gapless_seq
#                 # Break if you expect only one record per prefix
#                 # but remove break if multiple possible matches
#                 break
                
#     # 3) For each row, we use the *full* transcript ID as a key in introns_df,
#     #    but we retrieve from prefix_seq_map via the stored prefix.

#     def get_aa(row):
#         if not row.get('in_cds', False) or pd.isna(row.get(aa_col)):
#             return None
#         full_id = row[transcript_col]
#         prefix = full_to_prefix[full_id]
#         seq = prefix_seq_map.get(prefix, '')
#         pos = int(row[aa_col])
#         return seq[pos - 1] if 1 <= pos <= len(seq) else None

#     def get_aa_length(row):
#         full_id = row[transcript_col]
#         prefix = full_to_prefix[full_id]
#         return len(prefix_seq_map.get(prefix, ''))

#     # 4) Create new columns in introns_df
#     introns_df["aa_length"] = introns_df.apply(get_aa_length, axis=1)
#     introns_df["cds_length"] = introns_df["aa_length"] * 3
#     introns_df["aa"] = introns_df.apply(get_aa, axis=1)

#     return introns_df



# #
# # 7. Build mapper from 'self' protein to human alignment
# #
# def build_self_to_human_position_mapper(alignment_fasta, self_substring):
#     """
#     Reads an alignment FASTA (Biopython). 
#     - The first record is 'human'.
#     - The 'self' record is located by matching 'self_substring' in rec.id.

#     Returns a dict: self_pos (1-based, ignoring self gaps) -> (human_pos, human_aa)
#     or (None, None) if unmappable.
#     """
#     records = list(SeqIO.parse(alignment_fasta, "fasta"))
#     if len(records) < 2:
#         raise ValueError("Alignment must have at least 2 sequences (human + self).")

#     # First is human
#     human_aln = str(records[0].seq)

#     # Find self
#     self_aln = None
#     for rec in records[1:]:
#         if self_substring in rec.id:
#             self_aln = str(rec.seq)
#             break
#     if not self_aln:
#         raise ValueError(f"No record found with id containing '{self_substring}'.")

#     if len(human_aln) != len(self_aln):
#         raise ValueError("Human alignment length != self alignment length.")

#     # Identify region from first 'M' to last non-gap in human
#     first_M_idx = None
#     last_res_idx = None
#     for i, aa in enumerate(human_aln):
#         if aa == 'M' and first_M_idx is None:
#             first_M_idx = i
#         if aa != '-':
#             last_res_idx = i
#     if first_M_idx is None:
#         first_M_idx = len(human_aln)
#     if last_res_idx is None:
#         last_res_idx = -1

#     # Map alignment column -> human's ungapped position
#     human_pos_counter = 0
#     aln_col_to_human_pos = {}
#     for i, hres in enumerate(human_aln):
#         if hres != '-':
#             human_pos_counter += 1
#             aln_col_to_human_pos[i] = human_pos_counter
#         else:
#             aln_col_to_human_pos[i] = None

#     # Map self's ungapped position -> alignment column
#     self_pos_counter = 0
#     self_pos_to_aln_col = {}
#     for i, sres in enumerate(self_aln):
#         if sres != '-':
#             self_pos_counter += 1
#             self_pos_to_aln_col[self_pos_counter] = i

#     # Build final mapper
#     mapper = {}
#     for self_pos in range(1, self_pos_counter + 1):
#         col_idx = self_pos_to_aln_col[self_pos]
#         if col_idx < first_M_idx or col_idx > last_res_idx:
#             mapper[self_pos] = (None, None)
#             continue
#         hres = human_aln[col_idx]
#         if hres == '-':
#             mapper[self_pos] = (None, None)
#             continue
#         human_pos = aln_col_to_human_pos[col_idx]
#         mapper[self_pos] = (human_pos, hres)
    
#     return mapper


# #
# # 8. Add columns for human alignment (for all rows in a single DataFrame)
# #
# def add_human_info(df, alignment_fasta,
#                                         transcript_col="transcript_id",
#                                         aa_col="aa_pos"):
#     """
#     For each unique "stripped" transcript ID in df, build a self->human mapper,
#     then map all df[aa_col] to (human_aa_pos, human_aa). Adds columns:
#         - human_aa_pos
#         - human_aa
#     """
#     df["human_aa_pos"] = None
#     df["human_aa"] = None

#     # Stripped ID (e.g. remove ".t1" suffix)
#     df["stripped_id"] = df[transcript_col].apply(
#         lambda x: x.split('.')[0]
#     )

#     # Build a mapper for each unique stripped_id
#     unique_ids = df["stripped_id"].unique()
#     id_to_mapper = {}
#     for sid in unique_ids:
#         try:
#             id_to_mapper[sid] = build_self_to_human_position_mapper(
#                 alignment_fasta, sid
#             )
#         except ValueError:
#             # Could log a warning
#             id_to_mapper[sid] = {}

#     # Apply
#     for sid, group in df.groupby("stripped_id"):
#         mapper = id_to_mapper.get(sid, {})
#         human_pos_list = []
#         human_aa_list  = []
#         for idx, row in group.iterrows():
#             aa_pos = row[aa_col]
#             if pd.isna(aa_pos) or aa_pos < 1:
#                 human_pos_list.append(None)
#                 human_aa_list.append(None)
#             else:
#                 human_pos, human_aa = mapper.get(int(aa_pos), (None, None))
#                 human_pos_list.append(human_pos)
#                 human_aa_list.append(human_aa)

#         df.loc[group.index, "human_aa_pos"] = human_pos_list
#         df.loc[group.index, "human_aa"]         = human_aa_list

#     # Optional: drop stripped_id if desired
#     df.drop(columns=["stripped_id"], inplace=True)
#     return df

def add_alignment_info(introns_df, alignment_fasta, id_column="protein_id", aa_col="aa_pos", actb_tsv=None):
    """
    Updates the given introns DataFrame with amino acid and human alignment information,
    and—if provided with an actb TSV file (from a human alignment of ACTB)—adds extra columns:
       - id_with_human_actb
       - sim_with_human_actb
       - annotation

    The function assumes that each row in introns_df has a full identifier in the column given by id_column,
    e.g. "Em0002g412a.t1". For matching the alignment FASTA records, we use the substring before the first dot.

    It performs the following tasks:

      1. Amino Acid Info:  
         - For each unique id in introns_df[id_column], derive its "prefix" (the part before the dot).
         - Parse the alignment FASTA and, for each prefix, store the gapless sequence (i.e. with '-' removed).
         - Add columns:
              "aa"         : the amino acid at the position indicated by aa_col (1-based), if in CDS.
              "aa_length"  : length of the gapless (dealigned) sequence.
              "cds_length" : computed as 3 * aa_length.

      2. Human Alignment Info:  
         - The alignment FASTA is assumed to contain at least two sequences, with the first being the human sequence.
         - For each unique prefix (derived from id_column), build a mapper from the self sequence’s
           (ungapped) amino acid positions to the human positions and residue.
         - Add columns:
              "human_aa_pos": human amino acid position (or None if unmappable).
              "human_aa"    : the corresponding human amino acid.

      3. ACTB Alignment Info (optional):  
         If actb_tsv is provided (a TSV file produced from comparing self to human ACTB),
         then for each row a fuzzy lookup is performed using the id_column value as a substring.
         When a match is found, add the following columns:
              "id_with_human_actb" : the matched TSV record’s seq_id.
              "sim_with_human_actb": the matched TSV record’s similarity value.
              "annotation"         : derived from the TSV seq_id by taking the part after the last "__"
                                     and replacing underscores with spaces.
                                     (e.g. "Ar_B__Daphnia_pulex__EFX73805.1__cytoplasmatic_actin" 
                                     becomes "cytoplasmatic actin").

    Parameters:
      introns_df     : pandas DataFrame containing intron data. Must include at least the columns given by id_column and aa_col.
      alignment_fasta: Path to an alignment FASTA file. The FASTA should have at least two sequences, with the first being human.
      id_column      : The column in introns_df to use when looking up the aligned sequence. Default is "protein_id".
      aa_col         : The column in introns_df containing the 1-based amino acid position. Default is "aa_pos".
      actb_tsv       : Optional path to a TSV file with ACTB alignment info (with columns like "seq_id" and "similarity").

    Returns:
      The updated DataFrame with new columns:
         - aa, aa_length, cds_length, human_aa_pos, human_aa,
           and if actb_tsv is provided: id_with_human_actb, sim_with_human_actb, annotation.
    """
    # --- Part A. Build mapping from full id -> prefix ---
    full_to_prefix = {}
    for full_id in introns_df[id_column].unique():
        prefix = full_id.split(".")[0]
        full_to_prefix[full_id] = prefix

    # --- Part B. Parse the alignment FASTA and build a mapping: prefix -> gapless sequence ---
    prefix_seq_map = {}
    all_records = list(SeqIO.parse(alignment_fasta, "fasta"))
    for rec in all_records:
        gapless_seq = str(rec.seq).replace('-', '')
        for prefix in set(full_to_prefix.values()):
            if prefix in rec.id:
                prefix_seq_map[prefix] = gapless_seq
                break

    # --- Part C. Add amino acid info columns ---
    def get_aa(row):
        if not row.get('in_cds', False) or pd.isna(row.get(aa_col)):
            return None
        full_id = row[id_column]
        prefix = full_to_prefix.get(full_id)
        seq = prefix_seq_map.get(prefix, '')
        try:
            pos = int(row[aa_col])
        except (TypeError, ValueError):
            return None
        return seq[pos - 1] if 1 <= pos <= len(seq) else None

    def get_aa_length(row):
        full_id = row[id_column]
        prefix = full_to_prefix.get(full_id)
        return len(prefix_seq_map.get(prefix, '')) if prefix in prefix_seq_map else 0

    introns_df["aa_length"] = introns_df.apply(get_aa_length, axis=1)
    introns_df["cds_length"] = introns_df["aa_length"] * 3
    introns_df["aa"] = introns_df.apply(get_aa, axis=1)

    # --- Part D. Build human alignment mapping for each unique prefix ---
    if len(all_records) < 2:
        raise ValueError("Alignment FASTA must contain at least 2 records (human and self).")
    human_aln = str(all_records[0].seq)

    def build_self_to_human_mapper(self_substring):
        self_aln = None
        for rec in all_records[1:]:
            if self_substring in rec.id:
                self_aln = str(rec.seq)
                break
        if not self_aln:
            return {}
        if len(human_aln) != len(self_aln):
            raise ValueError("Human alignment length does not match self alignment length.")
        first_M_idx = None
        last_res_idx = None
        for i, aa in enumerate(human_aln):
            if aa == 'M' and first_M_idx is None:
                first_M_idx = i
            if aa != '-':
                last_res_idx = i
        if first_M_idx is None:
            first_M_idx = len(human_aln)
        if last_res_idx is None:
            last_res_idx = -1
        human_pos_counter = 0
        aln_col_to_human_pos = {}
        for i, hres in enumerate(human_aln):
            if hres != '-':
                human_pos_counter += 1
                aln_col_to_human_pos[i] = human_pos_counter
            else:
                aln_col_to_human_pos[i] = None
        self_pos_counter = 0
        self_pos_to_aln_col = {}
        for i, sres in enumerate(self_aln):
            if sres != '-':
                self_pos_counter += 1
                self_pos_to_aln_col[self_pos_counter] = i
        mapper = {}
        for self_pos in range(1, self_pos_counter + 1):
            col_idx = self_pos_to_aln_col[self_pos]
            if col_idx < first_M_idx or col_idx > last_res_idx:
                mapper[self_pos] = (None, None)
            else:
                hres = human_aln[col_idx]
                if hres == '-':
                    mapper[self_pos] = (None, None)
                else:
                    human_pos = aln_col_to_human_pos[col_idx]
                    mapper[self_pos] = (human_pos, hres)
        return mapper

    introns_df["stripped_id"] = introns_df[id_column].apply(lambda x: x.split('.')[0])
    id_to_mapper = {}
    for sid in introns_df["stripped_id"].unique():
        try:
            id_to_mapper[sid] = build_self_to_human_mapper(sid)
        except ValueError:
            id_to_mapper[sid] = {}

    # --- Part E. Add human alignment info to each row ---
    def get_human_info(row):
        try:
            pos = int(row[aa_col])
        except (TypeError, ValueError):
            return (None, None)
        sid = row["stripped_id"]
        mapper = id_to_mapper.get(sid, {})
        return mapper.get(pos, (None, None))

    human_aa_pos_list = []
    human_aa_list = []
    for _, row in introns_df.iterrows():
        human_pos, human_aa = get_human_info(row)
        human_aa_pos_list.append(human_pos)
        human_aa_list.append(human_aa)

    introns_df["human_aa_pos"] = human_aa_pos_list
    introns_df["human_aa"] = human_aa_list

    # --- Part F. Add ACTB alignment info if provided ---
    if actb_tsv is None:
        actb_tsv = alignment_fasta + "_id_sim.tsv"
        
    actb_df = pd.read_csv(actb_tsv, sep='\t')
    # Assumes actb_df has at least columns "seq_id" and "similarity".
    def get_actb_info(prot_id):
        # Look for a row where prot_id is a substring of the TSV's seq_id.
        matches = actb_df[actb_df['seq_id'].str.contains(prot_id, na=False)]
        if not matches.empty:
            row = matches.iloc[0]
            seqid = row["seq_id"]
            id_with_human_actb = row['identity']
            sim_with_human_actb = row["similarity"]
            # Annotation is taken as the part after the last "__", then underscores are replaced by spaces.
            parts = seqid.split("__")
            annotation = parts[-1].replace("_", " ") if len(parts) > 1 else None
            return id_with_human_actb, sim_with_human_actb, annotation
        else:
            return None, None, None
    actb_ids = []
    actb_sims = []
    annotations = []
    for _, row in introns_df.iterrows():
        prot_id = row.get(id_column)
        aid, sim, annot = get_actb_info(prot_id)
        actb_ids.append(aid)
        actb_sims.append(sim)
        annotations.append(annot)
    introns_df["id_with_human_actb"] = actb_ids
    introns_df["sim_with_human_actb"] = actb_sims
    introns_df["annotation"] = annotations

    # Optionally drop the temporary "stripped_id" column.
    introns_df.drop(columns=["stripped_id"], inplace=True)
    return introns_df


# In[5]:


import os
import tempfile
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Emboss.Applications import NeedleCommandline

def compute_identity_similarity(alignment_fasta, gapopen=10, gapextend=0.5, tsv_out=None):
    """
    Compute sequence identity and similarity for each sequence (after dealigning)
    in an alignment FASTA file with the first (human) sequence. Returns a pandas
    DataFrame with columns: 'seq_id', 'identity', 'similarity'.
    
    Optionally writes the DataFrame to a TSV file if tsv_out is provided.
    
    Parameters:
      alignment_fasta : Path to the alignment FASTA file.
      gapopen         : Gap opening penalty (for EMBOSS needle).
      gapextend       : Gap extension penalty (for EMBOSS needle).
      tsv_out         : Optional path to output the DataFrame as a TSV file.
      
    Returns:
      A pandas DataFrame with columns:
         - seq_id    : the non-human sequence identifier.
         - identity  : percent identity (float).
         - similarity: percent similarity (float).
    """
    # Read all records from the alignment FASTA.
    records = list(SeqIO.parse(alignment_fasta, "fasta"))
    if len(records) < 2:
        raise ValueError("Alignment FASTA must contain at least 2 sequences (human + others).")
    
    # Dealign: remove gaps from sequences.
    # Assume the first record is human.
    human = records[0]
    human.seq = Seq(str(human.seq).replace("-", ""))
    
    results = {}
    # Write the human sequence to a temporary file.
    with tempfile.NamedTemporaryFile(mode="w+", delete=False) as human_tmp:
        SeqIO.write(human, human_tmp, "fasta")
        human_file = human_tmp.name

    try:
        # Process each non-human record.
        for rec in records[1:]:
            # Dealign the sequence.
            rec.seq = Seq(str(rec.seq).replace("-", ""))
            with tempfile.NamedTemporaryFile(mode="w+", delete=False) as rec_tmp:
                SeqIO.write(rec, rec_tmp, "fasta")
                rec_file = rec_tmp.name
            with tempfile.NamedTemporaryFile(mode="w+", delete=False) as out_tmp:
                out_file = out_tmp.name

            # Run EMBOSS needle via the NeedleCommandline wrapper.
            needle_cline = NeedleCommandline(
                asequence=human_file,
                bsequence=rec_file,
                gapopen=gapopen,
                gapextend=gapextend,
                outfile=out_file,
                aformat="pair"  # Output includes summary info.
            )
            stdout, stderr = needle_cline()  # Execute the command.

            identity = None
            similarity = None
            # Parse the needle output for identity and similarity percentages.
            with open(out_file, "r") as handle:
                for line in handle:
                    if line.startswith("# Identity:"):
                        # Format example: "# Identity:      112/234 (47.9%)"
                        for part in line.split():
                            if part.startswith("(") and part.endswith("%)"):
                                try:
                                    identity = float(part.strip("()%"))
                                except ValueError:
                                    identity = None
                    if line.startswith("# Similarity:"):
                        for part in line.split():
                            if part.startswith("(") and part.endswith("%)"):
                                try:
                                    similarity = float(part.strip("()%"))
                                except ValueError:
                                    similarity = None
            results[rec.id] = {"seq_id": rec.id, "identity": identity, "similarity": similarity}
            # Clean up temporary files for this record.
            os.remove(rec_file)
            os.remove(out_file)
    finally:
        # Clean up the human temporary file.
        os.remove(human_file)
    
    # Convert the results dictionary to a DataFrame.
    df = pd.DataFrame.from_dict(results, orient='index')
    df.reset_index(drop=True, inplace=True)
    
    # Optionally write the DataFrame to a TSV file.
    if tsv_out is not None:
        df.to_csv(tsv_out, sep="\t", index=False)
    
    return df


# In[6]:


def convert_intron_df_to_wide(introns_df):
    """
    Transforms a long-form introns DataFrame into a simplified wide format.
    
    The output DataFrame will have one row per transcript with the following common columns:
      ['seqid', 'transcript_id', 'protein_id', 'annotation', 'transcript_length', 'aa_length',
       'id_with_human_actb', 'sim_with_human_actb']
       
    For each intron (even those outside CDS), new columns are added in the form:
      ['intron_length1', 'in_cds1', 'aa1', 'human_aa1', 'frameshift1',
       'intron_length2', 'in_cds2', 'aa2', 'human_aa2', 'frameshift2', ...]
       
    The "aaN" column is constructed by concatenating the amino acid letter (from column "aa")
    and its position (from column "aa_pos") (e.g. "M51").
    
    Parameters:
      introns_df: pandas DataFrame in long form, where each row represents an intron.
                  It is assumed that the DataFrame contains at least the following columns:
                    - Common columns: 'seqid', 'transcript_id', 'protein_id', 'annotation',
                      'transcript_length', 'aa_length', 'id_with_human_actb', 'sim_with_human_actb'
                    - Intron-specific columns: 'intron_length', 'in_cds', 'aa', 'aa_pos',
                      'human_aa', 'frameshift'
    
    Returns:
      A wide-form pandas DataFrame with one row per transcript.
    """
    import numpy as np
    import pandas as pd
    
    # Define the common columns that should appear once per transcript.
    common_cols = [
        'species', 'seqid', 'transcript_id', 'protein_id', 'annotation', 
        'transcript_length', 'aa_length', 'id_with_human_actb', 'sim_with_human_actb'
    ]
    
    # Group by transcript (each transcript may have multiple intron rows)
    grouped = introns_df.groupby('transcript_id', as_index=False)
    wide_rows = []
    
    for transcript_id, group in grouped:
        # For the common columns, we take the first non-null value in the group.
        common_data = {}
        for col in common_cols:
            if col in group.columns:
                vals = group[col].dropna().unique()
                common_data[col] = vals[0] if len(vals) > 0 else np.nan
            else:
                common_data[col] = np.nan
        
        # Sort the introns in a group by intron_number if available; otherwise use the natural order.
        if 'intron_number' in group.columns:
            group_sorted = group.sort_values('intron_number')
        else:
            group_sorted = group
        
        # For each intron in the group, create new columns with a suffix number (starting at 1).
        intron_data = {}
        for idx, (_, row) in enumerate(group_sorted.iterrows(), start=1):
            # Define column names for this intron.
            col_intron_length = f"intron_length{idx}"
            col_in_cds = f"in_cds{idx}"
            col_aa = f"aa{idx}"
            col_human_aa = f"human_aa{idx}"
            col_frameshift = f"frameshift{idx}"
            
            # Directly take the values from the row.
            intron_data[col_intron_length] = row.get("intron_length", np.nan)
            intron_data[col_in_cds] = row.get("in_cds", np.nan)
            intron_data[col_frameshift] = row.get("frameshift", np.nan)
            # For the aa column, combine the letter (if any) and the aa position.
            aa_letter = row.get("aa")
            try:
                aa_position = int(row.get("aa_pos")) if not pd.isna(row.get("aa_pos")) else None
            except Exception:
                aa_position = None
            if aa_letter is not None and aa_position is not None:
                intron_data[col_aa] = f"{aa_letter}{aa_position}"
            else:
                intron_data[col_aa] = None
            # human_aa
            human_aa_letter = row.get("human_aa")
            try:
                human_aa_position = int(row.get("human_aa_pos")) if not pd.isna(row.get("human_aa_pos")) else None
            except Exception:
                human_aa_position = None
            if human_aa_letter is not None and human_aa_position is not None:
                intron_data[col_human_aa] = f"{human_aa_letter}{human_aa_position}"
            else:
                intron_data[col_human_aa] = None
        
        # Merge the common data and the intron-specific data.
        row_dict = {**common_data, **intron_data}
        wide_rows.append(row_dict)
    
    wide_df = pd.DataFrame(wide_rows)
    return wide_df


# In[27]:


alignment_fasta = "inv_actins_v3_2.aln.faa"
tsv_file = alignment_fasta + "_id_sim.tsv"     # Output TSV filename.
df_scores = compute_identity_similarity(alignment_fasta, tsv_out=tsv_file)


# In[18]:


col_order = ['seqid', 'transcript_id', 'protein_id', 'annotation', 'id_with_human_actb', 'sim_with_human_actb', 'aa_length', 'transcript_length', 
    'intron_number', 'intron_length', 'in_cds',  'intron_start', 'intron_end', 'strand',  'rel_coord_tss', 'rel_coord_cds', 'frameshift', 'aa', 'aa_pos', 'human_aa', 'human_aa_pos']

def get_intron_data_v1(ann, aln):
    # 1) Parse GFF and compute introns/frameshifts
    df_introns = parse_gff_and_annotate_introns(ann)
    
    
    # 2) Add amino-acid info from the transcript FASTA
    df_introns = add_amino_acid_info(df_introns, aln)

    # 3) Map each intron position to human alignment
    df_introns = add_human_info(
        df_introns, 
        alignment_fasta=aln,
        transcript_col="transcript_id",
        aa_col="aa_pos"
    )

    return df_introns[col_order]

def get_intron_data_v2(ids, ann, aln, id_type_ann='protein', id_col_aln='protein_id'):
    # 1) Parse GFF and compute introns/frameshifts
    df_introns = process_gff_and_annotate_introns(ann, ids, id_type_ann)
    
    # 2) Add amino-acid info from the transcript FASTA
    df_introns = add_alignment_info(df_introns, aln, id_column=id_col_aln)

    return df_introns[col_order]


# # 4. Dataset filling

# In[23]:


df_introns = dict()


# ## Sponges

ids = ('XP_636088.1 XP_643865.1 XP_636192.1 XP_646924.1 XP_636193.1 XP_644247.1 XP_636187.1 XP_646389.1 XP_636191.1').split()
ann = '/home/kim/idb/Data/unicellular_euk/Amoebozoa/Dictyostelium_discoideum/GCF_000004695.1_dicty_2.7_genomic.gff.gz'
aln = "inv_actins_v3_2.aln.faa"
species = 'Dictyostelium_discoideum'
df_introns[species] = get_intron_data_v2(ids, ann, aln)
df_introns[species].to_csv(f'actin_introns_{species}.tsv', sep='\t', index=False)
df_introns[species]


# In[32]:


df = pd.concat(df_introns)
df.index = df.index.droplevel(-1)
df.reset_index(names=['species'], inplace=True)
df.to_csv(f'actin_introns_raw_v2.tsv', sep='\t', index=False)
df.head()


# In[33]:


df_wide = convert_intron_df_to_wide(df)
df_wide.to_csv(f'actin_introns_wide_v2.tsv', sep='\t', index=False)
df_wide.head()


# In[ ]:




