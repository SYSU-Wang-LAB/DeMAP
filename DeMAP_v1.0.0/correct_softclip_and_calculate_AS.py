#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Zehong Wu Wang_lab, Sun Yat-sen University"""
"""Feb, 2025"""
"""Email: wuzh93@mail2.sysu.edu.cn"""
"""Usage: This program is used to correct soft-clipping."""

import argparse
import pysam
import numpy as np
from collections import Counter, deque
from itertools import islice
from contextlib import ExitStack
import os
import tempfile
import multiprocessing as mp
import copy
import time
import re

parser = argparse.ArgumentParser(description = "Correct the softclip due to high C to U mutataion",formatter_class=argparse.RawTextHelpFormatter)
parser.add_argument("-insam", "--insam", nargs="?", type=str, default="none", help = "samfile of read mapping to AG/TC converted genome")
parser.add_argument("-outname", "--outname", nargs="?", type=str, default="none", help = "output file name")
parser.add_argument("-genome", "--genome", nargs="?", type=str, default="none", help = "unconverted genome")
parser.add_argument("-gtf", "--gtf", nargs="?", type=str, default="none", help = "GTF file from gencode")
parser.add_argument("-p", "--Threads", type=int, default=1, help="Number of correction processes (default: 1)")
parser.add_argument("-bz", "--batchsize", nargs="?", type=int, default=100000, help = "The number of reads processed in a batch. (default:100000)")
parser.add_argument("--c2u_rate_threshold", type=float, default=0.05,help="Background C-to-U rate threshold for half-weighted mismatches (default: 0.05).")
parser.add_argument("-SC_pval", "--SC_pval", nargs="?", type=float, default=0.001, help = "P-value for the cutoff of LLR test. (default:0.001)")
parser.add_argument("-match_ratio", "--match_ratio", nargs="?", type=float, default=0.7, help = "The minimum ratio of bases match to reference in softclip region. (default:0.7)")
parser.add_argument("-minSC", "--min_softclip", nargs="?", type=int, default=5, help = "The minimum softclip length included in correction. (default:5)")
parser.add_argument("--bootstrap_n", type=int, default=100000, help="H0 simulations per reference condition. (default:100000)")
parser.add_argument("--bam", action="store_true", help="If specified, output file as bam.")

args = parser.parse_args()


insam = args.insam
outname = args.outname
genomefile = args.genome
gtffile = args.gtf
Threads = int(args.Threads)
pvalue = args.SC_pval
match_ratio = args.match_ratio
min_softclip = args.min_softclip
chunk_size = args.batchsize
C2Ulevel = args.c2u_rate_threshold
outbam = args.bam

BASE_TO_IDX = {'A': 0, 'T': 1, 'C': 2, 'G': 3}
EPSILON = 1e-5
BOOTSTRAP_N_SIM = args.bootstrap_n  # Set --bootstrap_n 10000 to reduce simulation count.
BOOTSTRAP_BATCH_SIZE = 2000  # Simulate in small batches to limit temporary memory.
BOOTSTRAP_CACHE_SIZE = 1000  # Maximum cached reference conditions per chunk and strand.

if Threads < 1 or not chunk_size or chunk_size < 1 or BOOTSTRAP_N_SIM < 1:
    parser.error("-p, -bz and --bootstrap_n must be positive")
if not 1 / (BOOTSTRAP_N_SIM + 1) <= pvalue < 1:
    parser.error(f"--SC_pval must be >= 1/({BOOTSTRAP_N_SIM}+1) and < 1")

def load_splice_sites(gtf_file):
    """Map boundaries directly to adjacent exons in transcript encounter order."""
    exons_by_transcript = {}
    splice_sites = {}
    if gtf_file == "none":
        return splice_sites

    tid_pattern = re.compile(r'transcript_id[\s\t]+(?:\"([^\"]+)\"|([^;\s\t]+))')

    with open(gtf_file, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue

            fields = line.strip().split('\t', 8)

            if len(fields) < 9 or fields[2] != 'exon':
                continue

            chrom = fields[0]
            start = int(fields[3]) - 1  # 1-based to 0-based
            end = int(fields[4])        # exclusive end in 0-based coordinates
            strand = fields[6]
            info = fields[8]

            match = tid_pattern.search(info)
            if not match:
                continue

            transcript_id = match.group(1) if match.group(1) else match.group(2)

            if transcript_id not in exons_by_transcript:
                exons_by_transcript[transcript_id] = []
            exons_by_transcript[transcript_id].append((chrom, start, end, strand))


    for tid, exons in exons_by_transcript.items():
        if len(exons) < 2:
            continue
        exons.sort(key=lambda x: x[1])
        sites = splice_sites.setdefault(exons[0][0], {})
        strand = exons[0][3]
        # Retain the first neighbor per transcript and boundary, even for
        # repeated exon coordinates in the annotation.
        donors, acceptors = set(), set()
        for left, right in zip(exons, exons[1:]):
            donor, acceptor = left[2], right[1]
            if donor not in donors:
                sites.setdefault(donor, []).append((strand, tid, False, right[1], right[2]))
                donors.add(donor)
            if acceptor not in acceptors:
                sites.setdefault(acceptor, []).append((strand, tid, True, left[1], left[2]))
                acceptors.add(acceptor)
        exons.clear()
    return splice_sites


# Encode an aligned (reference, read) pair as 4 * ref + read.
# An unknown base on either side places the pair outside bins 0..15.
_REF_CODES = bytes(4 * BASE_TO_IDX.get(chr(i).upper(), 4) for i in range(256))
_READ_CODES = bytes(BASE_TO_IDX.get(chr(i), 16) for i in range(256))
_COUNT_BLOCK = 1 << 20
_CONVERSION_MASKS = tuple(
    (bytes(int(i == ord(ref)) for i in range(256)),
     bytes(int(i == ord(query)) for i in range(256)))
    for ref, query in (('C', 'T'), ('G', 'A'))
)


def _aligned_blocks(read, ref_fasta, seq, cigar, *, skip_missing=False):
    """Yield matched sequence slices, without fetching intervening introns."""
    chrom = read.reference_name
    r = read.reference_start
    q = 0
    if len(cigar) > 1 and any(op == 6 or op > 8 for op, _ in cigar):
        # Preserve pysam's handling of padding and uncommon CIGARs.
        ref_by_pos = {}
        for start, end in read.get_blocks():
            try:
                bases = ref_fasta.fetch(chrom, start, end).upper()
            except (KeyError, ValueError, OSError):
                if skip_missing:
                    continue
                raise
            ref_by_pos.update(enumerate(bases, start))
        for qp, rp in read.get_aligned_pairs(matches_only=True):
            if qp is None or rp is None:
                continue
            if skip_missing and (rp not in ref_by_pos or qp >= len(seq)):
                continue
            yield ref_by_pos[rp], seq[qp]
        return

    for op, length in cigar:
        if op in (0, 7, 8):  # M, =, X
            try:
                ref = ref_fasta.fetch(chrom, r, r + length).upper()
            except (KeyError, ValueError, OSError):
                if not skip_missing:
                    raise
            else:
                query = seq[q:q + length]
                if len(ref) != length or len(query) != length:
                    if not skip_missing:
                        raise ValueError(f"Incomplete alignment block at {chrom}:{r}")
                    n = min(len(ref), len(query))
                    ref, query = ref[:n], query[:n]
                yield ref, query
            q += length
            r += length
        elif op in (1, 4):  # I, S
            q += length
        elif op in (2, 3):  # D, N
            r += length
        # H consumes neither sequence.


def count_conversions(read, ref_fasta, seq, cigar, is_reverse):
    """Count C/T on + or G/A on - for the original AS adjustment."""
    target = 'A' if is_reverse else 'T'
    if target not in seq:
        return 0
    ref_mask, query_mask = _CONVERSION_MASKS[is_reverse]
    count = 0
    for ref, query in _aligned_blocks(read, ref_fasta, seq, cigar):
        if target not in query:
            continue
        # Byte masks contain only 0 and 1, so each matching pair sets one bit.
        a = int.from_bytes(ref.encode('ascii').translate(ref_mask), 'little')
        b = int.from_bytes(query.encode('ascii').translate(query_mask), 'little')
        both = a & b
        count += both.bit_count() if hasattr(int, 'bit_count') else bin(both).count('1')
    return count


class _StrandCounts:
    """Accumulate aligned pairs in bounded buffers before counting in NumPy."""
    def __init__(self):
        self.clipped = {b: 0 for b in 'ATCG'}
        self.counts = np.zeros((4, 4), dtype=np.int64)
        self.refs = bytearray()
        self.queries = bytearray()

    def add_block(self, ref, query):
        self.refs.extend(ref.encode('ascii'))
        self.queries.extend(query.encode('ascii'))
        if len(self.refs) >= _COUNT_BLOCK:
            self.flush()

    def flush(self):
        if not self.refs:
            return
        codes = np.frombuffer(self.refs.translate(_REF_CODES), dtype=np.uint8)
        codes += np.frombuffer(self.queries.translate(_READ_CODES), dtype=np.uint8)
        self.counts += np.bincount(codes, minlength=16)[:16].reshape(4, 4)
        self.refs.clear()
        self.queries.clear()

    def parameters(self):
        self.flush()
        total = sum(self.clipped.values())
        theta = {b: n / total if n else EPSILON for b, n in self.clipped.items()}
        norm = sum(theta.values())
        theta = {b: v / norm for b, v in theta.items()}
        log_theta = {b: np.log(v) for b, v in theta.items()}
        sums = self.counts.sum(axis=1, keepdims=True)
        matrix = self.counts / np.maximum(sums, 1)
        return theta, log_theta, matrix, np.log(np.maximum(matrix, EPSILON))


def estimate_parameters(sam_path, ref_fasta_path, n_reads=10000000):
    """Estimate H0 and H1 in one pass over the same first n input records."""
    strands = (_StrandCounts(), _StrandCounts())
    with pysam.FastaFile(ref_fasta_path) as fasta, pysam.AlignmentFile(sam_path) as sam:
        for read in islice(sam, n_reads):
            cigar = read.cigartuples
            if not cigar:
                continue
            seq = read.query_sequence
            if not seq:
                continue
            strand = strands[read.is_reverse]

            # H0 includes clips from all records, before the H1 filters.
            q = 0
            for op, length in cigar:
                if op == 4:
                    frag = seq[q:q + length]
                    for base in 'ATCG':
                        strand.clipped[base] += frag.count(base)
                if op in (0, 1, 4, 7, 8):
                    q += length

            if (read.is_unmapped or read.is_secondary or read.is_supplementary
                    or read.get_tag('AS') < 40):
                continue
            for ref, query in _aligned_blocks(read, fasta, seq, cigar, skip_missing=True):
                strand.add_block(ref, query)

    pos, neg = (strand.parameters() for strand in strands)
    return (pos[0], neg[0], pos[1], neg[1], pos[2], neg[2], pos[3], neg[3])


def calculate_log_likelihood_ratio(seq, ref, bg_log_freq, log_trans_mat):
    """Calculate the LLR for the complete soft-clipped fragment."""
    if len(seq) != len(ref):
        raise ValueError("Read and reference fragments must have the same length")

    seq = seq.upper()
    ref = ref.upper()
    log_lr = 0.0
    for base, ref_base in zip(seq, ref):
        if base in BASE_TO_IDX and ref_base in BASE_TO_IDX:
            log_lr += (log_trans_mat[BASE_TO_IDX[ref_base], BASE_TO_IDX[base]]
                       - bg_log_freq[base])
    return float(log_lr)


def _simulate_cutoff(ref, bg_log_freq, log_trans_mat, alpha):
    """Use the original RandomState stream, drawing one uniform per position."""
    bg_logs = np.array([bg_log_freq[b] for b in 'ATCG'])
    probs = np.array([float(np.exp(x)) for x in bg_logs], dtype=float)
    probs /= probs.sum()
    # RandomState.choice(p=...) normalizes its cumulative probabilities again.
    cdf = probs.cumsum()
    cdf /= cdf[-1]
    scores = np.vstack((log_trans_mat - bg_logs, np.zeros((1, 4)))).ravel()
    offsets = np.array([4 * BASE_TO_IDX.get(b, 4) for b in ref], dtype=np.uint8)
    simulated = np.empty(BOOTSTRAP_N_SIM)
    for start in range(0, BOOTSTRAP_N_SIM, BOOTSTRAP_BATCH_SIZE):
        end = min(start + BOOTSTRAP_BATCH_SIZE, BOOTSTRAP_N_SIM)
        draws = np.random.random_sample((end - start, len(ref)))
        # Equivalent to searchsorted(cdf, draws, side='right') for four bases.
        # Keep draws for N positions too, with their original score of zero.
        idx = (draws >= cdf[0]).astype(np.uint8)
        idx += draws >= cdf[1]
        idx += draws >= cdf[2]
        idx += offsets
        simulated[start:end] = scores[idx].sum(axis=1)

    rank = int(alpha * (BOOTSTRAP_N_SIM + 1))
    simulated.partition(-rank)
    return float(simulated[-rank])


def bootstrap_supports_alignment(seq, ref, bg_log_freq, log_trans_mat, cache,
                                 alpha, observed_llr=None, stats=None):
    """Test the whole fragment; cache one cutoff per reference composition."""
    if len(seq) != len(ref) or not seq:
        return False
    seq = seq.upper()
    ref = ref.upper()
    # Ignore the same non-ATCG positions in both observation and simulation.
    fixed_ref = ''.join(r if r in BASE_TO_IDX and b in BASE_TO_IDX else 'N'
                        for b, r in zip(seq, ref))
    if all(b == 'N' for b in fixed_ref):
        return False
    if observed_llr is None:
        observed_llr = calculate_log_likelihood_ratio(
            seq, ref, bg_log_freq, log_trans_mat)

    # Whole-fragment sums have the same null distribution for the same base counts.
    ref_key = tuple(fixed_ref.count(b) for b in 'ATCG')
    key = (ref_key, alpha, BOOTSTRAP_N_SIM)

    if stats is not None:
        stats['tests'] += 1
    if key not in cache:
        started = time.perf_counter()
        cutoff = _simulate_cutoff(fixed_ref, bg_log_freq, log_trans_mat, alpha)
        if stats is not None:
            stats['misses'] += 1
            stats['simulation_s'] += time.perf_counter() - started
        if len(cache) >= BOOTSTRAP_CACHE_SIZE:
            cache.clear()
        cache[key] = cutoff

    return observed_llr > cache[key]


def calculate_mismatch(seq1, seq2, is_reverse,tolerate_c2u=False):
    """
    calculate mismatch number
    '+' strand allow A→G mismatch; '-' allow T→C mismatch
    """
    if len(seq1) != len(seq2) or len(seq1) == 0:
        return 0

    mismatches = 0
    C2U_count = 0
    for a, b in zip(seq1, seq2):
        if a != b:
            if not is_reverse and a == 'A' and b == 'G':
                continue
            elif is_reverse and a == 'T' and b == 'C':
                continue
            else:
                mismatches += 1
                if not is_reverse and a == 'C' and b == 'T':
                    C2U_count += 1
                if is_reverse and a == 'G' and b == 'A':
                    C2U_count += 1
    if tolerate_c2u:
        return mismatches - (C2U_count/2)
    else:
        return mismatches


def terminal_clip_length(seq, ref, is_reverse, is_5_end, tolerate_c2u=False):
    """Count outermost consecutive mismatches, retaining permitted conversions."""
    seq, ref = seq.upper(), ref.upper()
    positions = range(len(seq)) if is_5_end else range(len(seq) - 1, -1, -1)
    clipped = 0
    for i in positions:
        if seq[i] in BASE_TO_IDX and ref[i] in BASE_TO_IDX:
            if calculate_mismatch(ref[i], seq[i], is_reverse, False) < 1:
                break
        clipped += 1
    return clipped


def create_shifted_read(read, is_5_end, ref_fasta, tolerate_c2u):
    """Move one boundary match into S; its previous AS contribution is +1."""
    cigar = list(read.cigartuples)
    s_idx, m_idx = (0, 1) if is_5_end else (len(cigar) - 1, len(cigar) - 2)

    cigar[s_idx] = (4, cigar[s_idx][1] + 1)
    cigar[m_idx] = (0, cigar[m_idx][1] - 1)

    shifted = copy.copy(read)
    shifted.cigartuples = cigar
    if is_5_end:
        shifted.reference_start += 1

    return shifted, 1

def process_softclip_from_splice(read, ref_fasta, sites, softclip_len, is_5_end, tolerate_c2u):
    """Choose the first highest-scoring transcript, as in the original GTF scan."""
    junction = read.reference_start if is_5_end else read.reference_end
    candidates = sites.get(junction)
    best = (0.0, None, 0, 0, '')
    if not candidates:
        return best
    is_reverse = read.is_reverse
    strand = '-' if is_reverse else '+'
    seq = read.query_sequence
    clip = seq[:softclip_len] if is_5_end else seq[-softclip_len:]
    seen = set()
    for site_strand, tid, acceptor, start, end in candidates:
        if site_strand != strand or acceptor != is_5_end or end - start < softclip_len:
            continue
        exon_start = end - softclip_len if is_5_end else start
        # Identical reference intervals tie; the first transcript wins.
        if exon_start in seen:
            continue
        seen.add(exon_start)
        ref = ref_fasta.fetch(read.reference_name, exon_start, exon_start + softclip_len).upper()
        if len(ref) != softclip_len:
            raise ValueError("Read and reference fragments must have the same length")
        mm = calculate_mismatch(ref, clip, is_reverse, tolerate_c2u)
        match = (len(ref) - mm) / len(ref)
        if match > best[0]:
            intron = junction - end if is_5_end else start - junction
            best = match, tid, intron, exon_start, ref
            if match == 1:
                break
    # Compute the LLR only if the winner actually needs a bootstrap test.
    return best


def process_softclip_from_genome(read, ref_fasta,tolerate_c2u):
    regions = []
    cigar_tuples = read.cigartuples
    read_seq = read.query_sequence
    chrom = read.reference_name
    is_reverse = read.is_reverse

    # 1. softclip (5'S)
    if cigar_tuples[0][0] == 4 and cigar_tuples[0][1] >= min_softclip:  # 4 = BAM_CSOFT_CLIP
        length = cigar_tuples[0][1]
        ref_start = read.reference_start
        soft_ref_start = max(0, ref_start - length)
        soft_ref_end = ref_start
        mismatch_count = 0
        try:
            ref_seq = ref_fasta.fetch(chrom, soft_ref_start, soft_ref_end).upper()
            read_seq_clip = read_seq[:length]

            if len(ref_seq) == length and len(read_seq_clip) == length:
                mismatch_count = calculate_mismatch(ref_seq, read_seq_clip, is_reverse,tolerate_c2u)
                matchratio = round(1 - (mismatch_count - 1)/(length - 1), 3) if mismatch_count - 1 > 0 else 1
                if matchratio >= 0.5: 
                    regions.append((read_seq_clip,ref_seq,mismatch_count,matchratio,'5prime'))

        except:
            pass

    # 2. softclip (3'S)
    if cigar_tuples[-1][0] == 4 and cigar_tuples[-1][1] >= min_softclip:  # 4 = BAM_CSOFT_CLIP
        length = cigar_tuples[-1][1]
        ref_end = read.reference_end
        soft_ref_start = ref_end
        soft_ref_end = ref_end + length
        mismatch_count = 0
        try:
            ref_seq = ref_fasta.fetch(chrom, soft_ref_start, soft_ref_end).upper()
            read_seq_clip = read_seq[-length:]

            if len(ref_seq) == length and len(read_seq_clip) == length:
                mismatch_count = calculate_mismatch(ref_seq, read_seq_clip, is_reverse,tolerate_c2u)
                matchratio = round(1 - (mismatch_count - 1)/(length - 1), 3) if mismatch_count - 1 > 0 else 1
                if matchratio >= 0.5:
                    regions.append((read_seq_clip,ref_seq,mismatch_count,matchratio,'3prime'))
        except:
            pass

    return regions


def merge_cigar_tuples(cigar_tuples):
    """Merge adjacent operations of the same type."""
    merged = []
    for op, length in cigar_tuples:
        if merged and merged[-1][0] == op:
            merged[-1] = (op, merged[-1][1] + length)
        else:
            merged.append((op, length))
    return merged

def correct_softclip_chunk(reads, ref_fasta,
                          pos_log_theta, neg_log_theta,
                          pos_log_transfer_matrix, neg_log_transfer_matrix,
                          splice_sites, tolerate_c2u, alpha, stats):
    bootstrap_cache_plus, bootstrap_cache_minus = {}, {}
    total_processed_reads = []
    process_in_splice = []

    for read in reads:
        chrome = read.reference_name
        seq = read.query_sequence
        cigar_tuples = read.cigartuples
        AS = read.get_tag('AS')
        is_reverse = read.is_reverse
        log_theta = neg_log_theta if is_reverse else pos_log_theta
        log_transfer_matrix = neg_log_transfer_matrix if is_reverse else pos_log_transfer_matrix
        bootstrap_cache = bootstrap_cache_minus if is_reverse else bootstrap_cache_plus


        # Adjust AS for the converted-genome mapping strategy.

        if ('A' in seq and not is_reverse) or ('T' in seq and is_reverse):
            if tolerate_c2u:
                AS += count_conversions(read, ref_fasta, seq, cigar_tuples, is_reverse)
            if AS < 0:
                AS = 0

        read.set_tag('AS', AS, value_type='i')

        # Test annotated splice junctions before contiguous genomic rescue.
        softclip_5 = 0
        softclip_3 = 0
        if cigar_tuples[0][0] == 4:  # 5' softclip
            softclip_5 = cigar_tuples[0][1]
        if cigar_tuples[-1][0] == 4:  # 3' softclip
            softclip_3 = cigar_tuples[-1][1]

        # require softclip length >= min_softclip
        if softclip_5 < min_softclip and softclip_3 < min_softclip:
            read.set_tag('SC', "NO_short")
            total_processed_reads.append(read)
            continue

        shift_5 = shift_3 = 0
        old_score_5 = old_score_3 = 0
        trim_5 = trim_3 = 0
        sites = splice_sites.get(chrome, {})

        # A one-base shift is allowed only at an unannotated boundary.
        empty = (0.0, None, 0, 0, '')
        best_5 = best_3 = empty
        if sites and softclip_5 >= min_softclip:
            best_5 = process_softclip_from_splice(
                read, ref_fasta, sites, softclip_5, True, tolerate_c2u)
            if (best_5[1] is None and read.reference_start not in sites
                    and read.reference_start + 1 in sites):
                shifted, moved_score = create_shifted_read(read, True, ref_fasta, tolerate_c2u)
                candidate = process_softclip_from_splice(
                    shifted, ref_fasta, sites, softclip_5 + 1, True, tolerate_c2u)
                if candidate[1] is not None and candidate[0] > 0.5:
                    best_5 = candidate
                    shift_5, old_score_5 = 1, moved_score

        if sites and softclip_3 >= min_softclip:
            best_3 = process_softclip_from_splice(
                read, ref_fasta, sites, softclip_3, False, tolerate_c2u)
            if (best_3[1] is None and read.reference_end not in sites
                    and read.reference_end - 1 in sites):
                shifted, moved_score = create_shifted_read(read, False, ref_fasta, tolerate_c2u)
                candidate = process_softclip_from_splice(
                    shifted, ref_fasta, sites, softclip_3 + 1, False, tolerate_c2u)
                if candidate[1] is not None and candidate[0] > 0.5:
                    best_3 = candidate
                    shift_3, old_score_3 = 1, moved_score

        best_5_match, best_5_tid, best_5_intron_len, best_5_exon_start, best_5_ref_seq = best_5
        best_3_match, best_3_tid, best_3_intron_len, _, best_3_ref_seq = best_3

        # only correct read with soft-clipped bases >= min_softclip
        candidate_len_5 = softclip_5 + shift_5
        candidate_len_3 = softclip_3 + shift_3
        if softclip_5 >= min_softclip:
            modify_5 = best_5_match == 1 or (
                best_5_match >= match_ratio and bootstrap_supports_alignment(
                    seq[:candidate_len_5], best_5_ref_seq, log_theta, log_transfer_matrix,
                    bootstrap_cache, alpha, stats=stats))
        else:
            modify_5 = False

        if softclip_3 >= min_softclip:
            modify_3 = best_3_match == 1 or (
                best_3_match >= match_ratio and bootstrap_supports_alignment(
                    seq[-candidate_len_3:], best_3_ref_seq, log_theta, log_transfer_matrix,
                    bootstrap_cache, alpha, stats=stats))
        else:
            modify_3 = False

        # Clip terminal errors only AFTER the complete candidate has passed its test.
        if modify_5:
            trim_5 = terminal_clip_length(seq[:candidate_len_5], best_5_ref_seq,
                                          is_reverse, True, tolerate_c2u=False)
            kept_5 = candidate_len_5 - trim_5
            modify_5 = kept_5 >= min_softclip and kept_5 > shift_5
            if modify_5:
                mm = calculate_mismatch(best_5_ref_seq[trim_5:], seq[trim_5:candidate_len_5],
                                        is_reverse, tolerate_c2u)
                best_5_delta_AS = kept_5 - 2 * mm - old_score_5
        if modify_3:
            trim_3 = terminal_clip_length(seq[-candidate_len_3:], best_3_ref_seq,
                                          is_reverse, False, tolerate_c2u=False)
            kept_3 = candidate_len_3 - trim_3
            modify_3 = kept_3 >= min_softclip and kept_3 > shift_3
            if modify_3:
                mm = calculate_mismatch(best_3_ref_seq[:kept_3], seq[-candidate_len_3:][:kept_3],
                                        is_reverse, tolerate_c2u)
                best_3_delta_AS = kept_3 - 2 * mm - old_score_3

        max_str = str(round(max(best_5_match,best_3_match),3))

        if not modify_5 and not modify_3:
            read.set_tag('SC', "NO_splice_"+max_str)
            process_in_splice.append(read)
            continue

        if modify_5 and modify_3:
            if best_5_tid != best_3_tid:
                if best_5_match > best_3_match:
                    modify_3 = False
                elif best_3_match > best_5_match:
                    modify_5 = False
                else:
                    if softclip_5 > softclip_3:
                        modify_3 = False
                    elif softclip_3 > softclip_5:
                        modify_5 = False
                    else:
                        modify_5 = False
                        modify_3 = False

        if not modify_5 and not modify_3:
            read.set_tag('SC', "diff_transcript")
            total_processed_reads.append(read)
            continue

        # Both shifts may consume the same short M block; keep at least one base in it.
        if modify_5 and modify_3 and shift_5 and shift_3 and len(cigar_tuples) == 3:
            if cigar_tuples[1][1] <= 2:
                if best_3_match > best_5_match:
                    modify_5 = False
                else:
                    modify_3 = False

        corrected_5_bp = softclip_5 - trim_5 if modify_5 else 0
        corrected_3_bp = softclip_3 - trim_3 if modify_3 else 0

        # correct CIGAR
        new_cigar = list(cigar_tuples)
        new_pos = read.reference_start

        if modify_5:
            new_cigar.pop(0)
            if shift_5:
                new_cigar[0] = (0, new_cigar[0][1] - 1)
            new_cigar[0:0] = [(0, kept_5), (3, best_5_intron_len)]
            if trim_5:
                new_cigar.insert(0, (4, trim_5))
            new_pos = best_5_exon_start + trim_5
            current_AS = read.get_tag('AS')
            read.set_tag('AS', int(current_AS + best_5_delta_AS) - 8, value_type='i')

        if modify_3:
            new_cigar.pop()
            if shift_3:
                new_cigar[-1] = (0, new_cigar[-1][1] - 1)
            new_cigar.extend([(3, best_3_intron_len), (0, kept_3)])
            if trim_3:
                new_cigar.append((4, trim_3))
            current_AS = read.get_tag('AS')
            read.set_tag('AS', int(current_AS + best_3_delta_AS) - 8, value_type='i')

        # update read information
        read.cigartuples = new_cigar
        read.reference_start = new_pos

        shift_tag = "shift_" if (modify_5 and shift_5) or (modify_3 and shift_3) else ""
        if modify_5 and modify_3:
            read.set_tag('SC', "YES_53_" + shift_tag + max_str + "_CORR_" + str(corrected_5_bp + corrected_3_bp) + "bp")
            total_processed_reads.append(read)
            continue

        elif modify_5:
            read.set_tag('SC', "YES_5_" + shift_tag + max_str + "_CORR_" + str(corrected_5_bp) + "bp")

        elif modify_3:
            read.set_tag('SC', "YES_3_" + shift_tag + max_str + "_CORR_" + str(corrected_3_bp) + "bp")
        process_in_splice.append(read)


    # Rescue soft clips in the adjacent genomic sequence.
    for read in process_in_splice:
        chrome = read.reference_name
        seq = read.query_sequence
        cigar_tuples = read.cigartuples
        is_reverse = read.is_reverse
        log_theta = neg_log_theta if is_reverse else pos_log_theta
        log_transfer_matrix = neg_log_transfer_matrix if is_reverse else pos_log_transfer_matrix
        bootstrap_cache = bootstrap_cache_minus if is_reverse else bootstrap_cache_plus

        soft_regions = process_softclip_from_genome(read, ref_fasta,tolerate_c2u)

        if not soft_regions:
            sctag = read.get_tag('SC')
            if 'YES' in sctag:
                total_processed_reads.append(read)
                continue
            else:
                read.set_tag('SC', "NO")
                total_processed_reads.append(read)
                continue


        AS_changes = 0
        corrected = False
        corrected_bp = 0
        new_cigar = list(cigar_tuples)
        result_record = []

        for (soft_seq, ref_seq,mismatch_count,matchratio, sc_type) in soft_regions:
            soft_len = len(soft_seq)

            if soft_len < min_softclip:
                continue

            # Keep the existing full-fragment acceptance rules.
            accepted = matchratio >= 0.95
            if not accepted and matchratio >= match_ratio:
                accepted = bootstrap_supports_alignment(
                    soft_seq, ref_seq, log_theta, log_transfer_matrix, bootstrap_cache, alpha, stats=stats)
            if not accepted:
                result_record.append((False, matchratio))
                continue

            trim = terminal_clip_length(soft_seq, ref_seq, is_reverse,
                                        sc_type == '5prime', tolerate_c2u=False)
            kept = soft_len - trim
            if kept < min_softclip:
                result_record.append((False, matchratio))
                continue
            if sc_type == '5prime':
                kept_seq, kept_ref = soft_seq[trim:], ref_seq[trim:]
                new_cigar[:1] = ([(4, trim)] if trim else []) + [(0, kept)]
                read.reference_start -= kept
            else:
                kept_seq, kept_ref = soft_seq[:kept], ref_seq[:kept]
                new_cigar[-1:] = [(0, kept)] + ([(4, trim)] if trim else [])
            kept_mm = calculate_mismatch(kept_ref, kept_seq, is_reverse, tolerate_c2u)
            AS_changes += kept - 2 * kept_mm
            corrected = True
            corrected_bp += kept
            result_record.append((True, matchratio))

        if corrected:
            # rebuild cigar
            read.cigartuples = merge_cigar_tuples(new_cigar)

            # re-score
            current_AS = read.get_tag('AS')
            read.set_tag('AS', int(current_AS + AS_changes), value_type='i')

        if result_record:
            splicetag = read.get_tag('SC')
            if any(r[0] for r in result_record):
                best_match = max([r[1] for r in result_record if r[0]])
                read.set_tag('SC', splicetag + "_YES_" + str(best_match) + "_CORR_" + str(corrected_bp) + "bp")
            else:
                best_match = max([r[1] for r in result_record])
                read.set_tag('SC', splicetag + "_NO_" +  str(best_match))
        total_processed_reads.append(read)

    total_processed_reads.sort(key=_read_sort_key)
    return total_processed_reads


def _read_sort_key(read):
    name = read.query_name
    first = int(name[2:].partition('_')[0])
    return first, int(name.split('_', 2)[1]) if '_' in name else 0


def _batches(sam, size):
    records = iter(sam)
    while True:
        batch = list(islice(records, size))
        if not batch:
            break
        yield batch


def _correct_batch(chunk_id, reads, fasta, params):
    # Re-seed and restart both strand caches even when reusing a worker.
    np.random.seed((22 + chunk_id) % (2 ** 32))
    stats = Counter(reads=len(reads))
    started = time.perf_counter()
    result = correct_softclip_chunk(reads, fasta, *params, stats=stats)
    stats['correction_s'] = time.perf_counter() - started
    return result, stats


def _init_worker(fasta_path, header_dict, params):
    global _worker_fasta, _worker_header, _worker_params
    _worker_header = pysam.AlignmentHeader.from_dict(header_dict)
    _worker_fasta = pysam.FastaFile(fasta_path)
    _worker_params = params


def _worker_batch(chunk_id, lines):
    reads = [pysam.AlignedSegment.fromstring(line, _worker_header) for line in lines]
    lines.clear()
    result, stats = _correct_batch(chunk_id, reads, _worker_fasta, _worker_params)
    return [read.tostring() for read in result], stats


def _write_result(future, outfile, header):
    lines, stats = future.get()
    for line in lines:
        outfile.write(pysam.AlignedSegment.fromstring(line, header))
    return stats


def _process_records(sam, outfile, fasta_path, params, batch_size, processes):
    total = Counter()
    if processes == 1:
        # Keep AlignedSegment objects in-process, avoiding two SAM round trips.
        with pysam.FastaFile(fasta_path) as fasta:
            for chunk_id, reads in enumerate(_batches(sam, batch_size)):
                corrected, stats = _correct_batch(chunk_id, reads, fasta, params)
                total.update(stats)
                for read in corrected:
                    outfile.write(read)
                del corrected, reads
        return total

    header = sam.header
    pending = deque()
    with mp.Pool(processes, initializer=_init_worker,
                 initargs=(fasta_path, header.to_dict(), params)) as pool:
        for chunk_id, reads in enumerate(_batches(sam, batch_size)):
            lines = [read.tostring() for read in reads]
            reads.clear()
            pending.append(pool.apply_async(_worker_batch, (chunk_id, lines)))
            # Bound memory and preserve batch order without polling or sleeps.
            if len(pending) >= 2 * processes:
                total.update(_write_result(pending.popleft(), outfile, header))
        while pending:
            total.update(_write_result(pending.popleft(), outfile, header))
    return total


def main(sam_input, reference_fasta, output_sam, chunk_size=chunk_size, alpha=pvalue, n_processes=Threads):
    final_path = os.path.splitext(output_sam)[0] + ".bam" if outbam else output_sam
    if os.path.exists(final_path):
        for source in (sam_input, reference_fasta, gtffile):
            if source != 'none' and os.path.exists(source) and os.path.samefile(source, final_path):
                raise ValueError(f"Output would overwrite an input file: {final_path}")

    started = time.perf_counter()
    splice_sites = load_splice_sites(gtffile)
    print(f"Loaded annotations in {time.perf_counter() - started:.2f} s", flush=True)
    started = time.perf_counter()
    print("Estimating strand parameters from the first 10,000,000 records in one pass...", flush=True)
    (pos_theta, neg_theta, pos_log_theta, neg_log_theta,
     pos_transfer_matrix, neg_transfer_matrix, pos_log_transfer_matrix,
     neg_log_transfer_matrix) = estimate_parameters(sam_input, reference_fasta)
    print(f"Estimated parameters in {time.perf_counter() - started:.2f} s", flush=True)
    print(f"\nPositive strand softclip region base frequencies (H0): {pos_theta}")
    print(f"Negative strand softclip region base frequencies (H0): {neg_theta}")

    print("\nPositive strand transfer matrix (H1:ref → read):")
    print("       A      T      C      G")
    for i, ref_base in enumerate('ATCG'):
        row = pos_transfer_matrix[i]
        print(f"{ref_base}  {row[0]:.4f}  {row[1]:.4f}  {row[2]:.4f}  {row[3]:.4f}")

    print("\nNegative strand transfer matrix (H1:ref → read):")
    print("       A      T      C      G")
    for i, ref_base in enumerate('ATCG'):
        row = neg_transfer_matrix[i]
        print(f"{ref_base}  {row[0]:.4f}  {row[1]:.4f}  {row[2]:.4f}  {row[3]:.4f}")


    tolerate_c2u = pos_transfer_matrix[BASE_TO_IDX['C']][BASE_TO_IDX['T']] > C2Ulevel or neg_transfer_matrix[BASE_TO_IDX['G']][BASE_TO_IDX['A']] > C2Ulevel


    print(f"\nWhole-fragment conditional H0 bootstrap: {BOOTSTRAP_N_SIM} simulations per reference condition")
    params = (pos_log_theta, neg_log_theta, pos_log_transfer_matrix,
              neg_log_transfer_matrix, splice_sites,
              tolerate_c2u, alpha)
    print(f"\nCorrecting in batches of {chunk_size} with {n_processes} process(es)...", flush=True)
    started = time.perf_counter()
    with ExitStack() as stack:
        # Use a private intermediate for --bam so sorting never reads its own output.
        destination, mode = output_sam, "w"
        if outbam:
            bam_path = final_path
            tmpdir = stack.enter_context(tempfile.TemporaryDirectory(
                dir=os.path.dirname(os.path.abspath(bam_path))))
            destination, mode = os.path.join(tmpdir, "unsorted.bam"), "wb0"

        with pysam.AlignmentFile(sam_input) as sam:
            with pysam.AlignmentFile(destination, mode, header=sam.header) as outfile:
                total = _process_records(sam, outfile, reference_fasta, params, chunk_size, n_processes)
        elapsed = time.perf_counter() - started
        print(f"Processed {total['reads']} reads in {elapsed:.2f} s including I/O", flush=True)
        # Multiple processes overlap. Compare sums over the same batches.
        fraction = total['simulation_s'] / total['correction_s'] if total['correction_s'] else 0
        print(f"Ran {total['tests']} bootstrap tests and simulated {total['misses']} cutoffs. "
              f"Simulation took {fraction:.1%} of summed batch correction time.", flush=True)
        if outbam:
            started = time.perf_counter()
            pysam.sort("-o", bam_path, "-@", "8", destination)
            pysam.index(bam_path)
            print(f"Sorted and indexed BAM in {time.perf_counter() - started:.2f} s", flush=True)
            destination = bam_path

    print(f"\nDone! Corrected softclips written to {destination}")

if __name__ == "__main__":
    if outname == "none":
        output_sam = insam[:-4] + "_correct.sam"
    else:
        output_sam = outname

    start_time = time.time()
    main(insam, genomefile, output_sam)
    print(f"Total execution time: {time.time() - start_time:.2f} seconds")

