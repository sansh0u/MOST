import gzip
import math
import numpy as np
import matplotlib.pyplot as plt
from collections import Counter

base2int = {"A": 0, "C": 1, "G": 2, "T": 3}


def encode_kmer(seq):
    code = 0
    for c in seq:
        if c not in base2int:
            return None
        code = code * 4 + base2int[c]
    return code


def read_fastq_head(path, n):
    seqs = []
    with gzip.open(path, "rt") as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                seqs.append(line.strip().upper())
                if len(seqs) >= n:
                    break
    return seqs


def load_barcodes(path):
    bc_set = set()
    bc_len = None
    with open(path) as f:
        for line in f:
            parts = line.strip().split()
            if not parts:
                continue
            seq = parts[0].upper()
            if bc_len is None:
                bc_len = len(seq) // 2
            if len(seq) != bc_len * 2:
                continue
            bc = seq[bc_len:]
            code = encode_kmer(bc)
            if code is not None:
                bc_set.add(code)
    if bc_len is None:
        raise ValueError(f"No valid barcodes found in {path}")
    return bc_set, bc_len


def scan_positions_hash(seqs, bc_set, bc_len):
    L = min(map(len, seqs))
    bc_hits = np.zeros(L)
    mask = (4 ** (bc_len - 1)) - 1
    for seq in seqs:
        if len(seq) < bc_len:
            continue
        code = encode_kmer(seq[:bc_len])
        if code is None:
            continue
        for i in range(L - bc_len + 1):
            if code in bc_set:
                bc_hits[i] += 1
            if i < L - bc_len:
                next_base = seq[i + bc_len]
                if next_base not in base2int:
                    break
                code = (code & mask) * 4 + base2int[next_base]
    return bc_hits


def calc_entropy(column):
    counts = Counter(column)
    total = len(column)
    return -sum((count / total) * math.log2(count / total)
                for count in counts.values())


def global_entropy_profile(seqs):
    L = min(len(s) for s in seqs)
    entropy_list = []
    consensus = []
    for i in range(L):
        column = [s[i] for s in seqs if s[i] in "ACGT"]
        if not column:
            entropy_list.append(0)
            consensus.append("N")
            continue
        entropy_list.append(calc_entropy(column))
        consensus.append(Counter(column).most_common(1)[0][0])
    return entropy_list, "".join(consensus)


def convert_range(r):
    r = r.strip("()")
    start, end = map(int, r.split("-"))
    if start < 1 or end < start:
        raise ValueError(f"Invalid coordinate range: {r}")
    return start - 1, end - start + 1


def parse_pair(s):
    s = s.strip("()")
    r1, r2 = s.split(",")
    bc2_start, bc_len1 = convert_range(r1)
    bc1_start, bc_len2 = convert_range(r2)
    if bc_len1 != bc_len2:
        raise ValueError("BC1 and BC2 length are different")
    return bc2_start, bc1_start, bc_len1


def find_umi_window(entropy, bc1_loc, bc2_loc, bc_len, linker1_len, umi_len):
    stop = min(len(entropy), bc1_loc + bc_len + linker1_len + umi_len)
    entropy = np.asarray(entropy, dtype=float)
    candidates = []
    for start in range(stop - umi_len + 1):
        end = start + umi_len
        if any(start < b + bc_len and end > b for b in (bc2_loc, bc1_loc)):
            continue
        rmse = float(np.sqrt(np.mean((2 - entropy[start:end]) ** 2)))
        candidates.append((rmse, start))
    if not candidates:
        raise ValueError("No valid UMI window. Check BC and UMI length.")
    candidates.sort()
    for err, pos in candidates[:5]:
        print(f"UMI {pos + 1}-{pos + umi_len}: RMSE={err:.5f}")
    err, start = candidates[0]
    if err == 2 or (len(candidates) > 1 and math.isclose(err, candidates[1][0])):
        raise ValueError("Ambiguous UMI window. Set advanced.umi manually.")
    return start, start + umi_len, 2 - err


def hamming(s1, s2):
    if len(s1) != len(s2):
        raise ValueError("Sequences must have same length")
    return sum(c1 != c2 for c1, c2 in zip(s1, s2))


def scan_adapter_positions(seqs, query, max_mismatch, window):
    query = query.upper()
    k = len(query)
    L = len(seqs[0])
    hits = np.zeros(L)
    for seq in seqs:
        if len(seq) < k:
            continue
        max_i = min(window, len(seq) - k + 1)
        for i in range(max_i):
            if hamming(seq[i:i + k], query) <= max_mismatch:
                hits[i] += 1
    return hits


def scan(cfg, method):
    adv = cfg.advanced
    umi_len, umi_start = adv.umi_len, 0
    if adv.umi:
        umi_start, length = convert_range(adv.umi)
        if "umi_len" in adv.model_fields_set and length != umi_len:
            raise ValueError(f"UMI length {length} conflicts with umi_len={umi_len}")
        umi_len = length
    if not umi_len and method in ("RNA", "ZUMIS"):
        raise ValueError(f"{method} requires umi_len > 0")

    auto_umi = umi_len > 0 and not adv.umi
    n = 100000 if not adv.bc or auto_umi else 1
    seqs = read_fastq_head(cfg.sequence_file.file2, n)
    if not seqs:
        raise ValueError("No reads found in R2")
    read_len = min(map(len, seqs))
    if umi_start + umi_len > read_len:
        raise ValueError(f"UMI exceeds R2 length ({read_len})")

    if adv.bc:
        bc2, bc1, size = parse_pair(adv.bc)
    else:
        whitelist, size = load_barcodes(cfg.reference.barcode_file)
        hits = scan_positions_hash(seqs, whitelist, size)
        peaks = [int(i) for i in np.argsort(hits)[::-1] if hits[i] > 0]
        if not peaks or not any(abs(i - peaks[0]) >= size for i in peaks):
            raise ValueError("Cannot detect two separate barcodes. Set advanced.bc.")
        second = next(i for i in peaks if abs(i - peaks[0]) >= size)
        bc2, bc1 = sorted((peaks[0], second))
    if bc2 + size > bc1 or bc1 + size > read_len:
        raise ValueError("BC2 and BC1 must be ordered, non-overlapping and within R2")
    print(f"BC({bc2+1}-{bc2+size},{bc1+1}-{bc1+size})")

    if auto_umi:
        entropy, _ = global_entropy_profile(seqs)
        umi_start, _, score = find_umi_window(
            entropy, bc1, bc2, size, len(adv.linker1), umi_len)
        print(f"UMI score={score:.5f}")
    if umi_len:
        end = umi_start + umi_len
        if any(umi_start < b + size and end > b for b in (bc2, bc1)):
            raise ValueError("UMI overlaps BC2 or BC1. Check R2 coordinates.")
        print(f"UMI({umi_start+1}-{end})")
    return dict(bc2=bc2, bc1=bc1, bc_len=size, read_len=read_len,
                umi_start=umi_start, umi_len=umi_len)


def check_adapter(fastq, Adapter, mismatch):
    MAX_READS = 100000
    seqs1 = read_fastq_head(fastq, MAX_READS)
    if not seqs1:
        raise ValueError("No reads found in FASTQ")
    if Adapter:
        hits = scan_adapter_positions(seqs1, Adapter, mismatch, 50)
        ratio = hits / len(seqs1)
        sub = ratio[:50]
        pos = sub.argmax()
        score = sub.max()
        print("\n=== Adapter result ===")
        print(f"position\t{pos}")
        print(f"ratio\t{score:.4f}")
    else:
        score = 0.0
        print("\n=== Adapter skipped (no Adapter in config) ===")
    return score


def scan_len(cfg):
    fastq = cfg.sequence_file.file2
    seqs = read_fastq_head(fastq, 1)
    if not seqs:
        raise ValueError("No reads found in FASTQ")
    print(f"reads loaded: {len(seqs)}")
    return len(seqs[0])