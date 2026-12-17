"""Blind Zero-Flag Single-Cell Chemistry & Geometry Auto-Detection.

Infers barcode spans, UMI spans, stream roles (handling R1/R2 swaps), phasing stagger,
combinatorial split-pool linkers (Parse/SPLiT-seq), Smart-seq/bulk paired-end mode,
and PacBio Kinnex / ONT long-read concatemer layouts directly from raw FASTQ reads
using PCR-error-proof Cross-Locus Pairwise Agreement A^neq_W(t) and positional entropy.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
import gzip
from pathlib import Path
from typing import Sequence
import numpy as np


@dataclass
class ChemistrySpec:
    mode: str
    cb_stream: int | None = None
    cdna_stream: int | str | None = None
    cb_spans: list[tuple[int, int]] = field(default_factory=list)
    umi_span: tuple[int, int] | None = None
    cb_len: int = 0
    umi_len: int = 0
    anchor_seq: str = ""
    anchor_spec: str = ""
    anchor_relative: bool = False
    concatemer: int = 1
    strand: str = "auto"
    pilot_reads: int = 0
    map_rates: list[float] = field(default_factory=list)

    def to_dict(self) -> dict:
        return {
            "mode": self.mode,
            "cb_stream": self.cb_stream,
            "cdna_stream": self.cdna_stream,
            "cb_spans": [list(x) for x in self.cb_spans],
            "umi_span": list(self.umi_span) if self.umi_span else None,
            "cb_len": self.cb_len,
            "umi_len": self.umi_len,
            "anchor_seq": self.anchor_seq,
            "anchor_spec": self.anchor_spec,
            "anchor_relative": self.anchor_relative,
            "concatemer": self.concatemer,
            "strand": self.strand,
            "pilot_reads": self.pilot_reads,
            "map_rates": [round(x, 4) for x in self.map_rates],
        }


def _open_fq(path: str | Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def _read_fq_sample(path: str | Path, max_reads: int = 15000) -> list[str]:
    seqs = []
    with _open_fq(path) as f:
        while len(seqs) < max_reads:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip().upper()
            f.readline()
            f.readline()
            if s:
                seqs.append(s)
    return seqs


def _is_clean_read(s: str) -> bool:
    return bool(s) and (s.count("N") * 5 <= len(s))


def _read_fq_paired_sample(p0: str | Path, p1: str | Path, max_reads: int = 15000) -> tuple[list[str], list[str], bool]:
    """Read up to max_reads clean paired pilot sequences, skipping Illumina edge-tile >20% N bursts."""
    clean0: list[str] = []
    clean1: list[str] = []
    raw0: list[str] = []
    raw1: list[str] = []
    scan_limit = max(200000, max_reads * 5)
    scanned = 0
    with _open_fq(p0) as f0, _open_fq(p1) as f1:
        while len(clean0) < max_reads and scanned < scan_limit:
            h0 = f0.readline()
            h1 = f1.readline()
            if not h0 or not h1:
                break
            s0 = f0.readline().strip().upper()
            s1 = f1.readline().strip().upper()
            f0.readline(); f0.readline()
            f1.readline(); f1.readline()
            if not s0 or not s1:
                continue
            scanned += 1
            if len(raw0) < max_reads:
                raw0.append(s0)
                raw1.append(s1)
            if _is_clean_read(s0) and _is_clean_read(s1):
                clean0.append(s0)
                clean1.append(s1)
    if len(clean0) >= min(500, len(raw0)):
        skipped_head = len(clean0) < scanned
        return clean0, clean1, skipped_head
    return raw0, raw1, False


def _pos_entropy_and_cov(seqs: Sequence[str], max_len: int) -> tuple[np.ndarray, np.ndarray]:
    counts = np.zeros((max_len, 4), dtype=np.float64)
    seq_tot = np.zeros(max_len, dtype=np.float64)
    if seqs and all(len(s) >= max_len for s in seqs):
        mat = np.frombuffer("".join(s[:max_len] for s in seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), max_len)
        for bi, code in enumerate((65, 67, 71, 84)):
            counts[:, bi] = np.sum(mat == code, axis=0)
        seq_tot[:] = float(len(seqs))
        # Ambiguous IUPAC bases ('N') carry maximum-entropy uniform prior (0.25 over A/C/G/T)
        n_ambig = np.maximum(0.0, seq_tot - counts.sum(axis=1))
        counts += 0.25 * n_ambig[:, None]
    else:
        bmap = {"A": 0, "C": 1, "G": 2, "T": 3}
        for s in seqs:
            L = min(len(s), max_len)
            for i in range(L):
                seq_tot[i] += 1.0
                v = bmap.get(s[i], -1)
                if v >= 0:
                    counts[i, v] += 1.0
                else:
                    counts[i, :] += 0.25
    cov = seq_tot / max(1.0, float(len(seqs)))
    p = np.divide(counts, np.maximum(seq_tot[:, None], 1.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        H = -np.sum(np.where(p > 0, p * np.log2(p), 0.0), axis=1)
    return H, cov


def _trim_umi_span_pcr_dup(
    st_cb: Sequence[str],
    st_cdna: Sequence[str],
    cb_spans: Sequence[tuple[int, int]],
    u0: int,
    u1: int,
) -> tuple[int, int]:
    """Trim a candidate UMI span [u0, u1) from first principles using same-molecule PCR-duplicate
    agreement A_dup(t) (conditioned on same CB + same cDNA locus + same 4-bp UMI anchor adjacent to CB).

    A true UMI base is reproducible across PCR duplicates of the same molecule (A_dup ~ 0.95-1.00)
    yet independent across different molecules of the same cell (A_cell ~ 0.25). On untrimmed
    101-151 bp R1 reads sequenced on 2-color SBS platforms (e.g. NovaSeq), poly-T homopolymer
    de-phasing keeps positional entropy H(t) near 1.9 bits past the UMI end while collapsing
    PCR-duplicate reproducibility A_dup(t) to ~0.35-0.55 at the exact base where the UMI ends.
    """
    span_len = u1 - u0
    if span_len <= 6 or not cb_spans:
        return u0, u1
    cb_min, cb_max = cb_spans[0][0], cb_spans[-1][1]
    grow_right = (u0 >= cb_max) or (abs(u0 - cb_max) <= abs(u1 - cb_min))

    bkt: dict[tuple[str, str, str], list[str]] = defaultdict(list)
    for x, y in zip(st_cb, st_cdna):
        if len(x) < u1 or len(y) < 30:
            continue
        cb_s = "".join(x[a:b] for a, b in cb_spans)
        if "N" in cb_s:
            continue
        loc_s = y[8:28]
        if "N" in loc_s:
            continue
        u_seed = x[u0 : u0 + 4] if grow_right else x[u1 - 4 : u1]
        if "N" in u_seed:
            continue
        bkt[(cb_s, loc_s, u_seed)].append(x)

    same = np.zeros(span_len, dtype=np.float64)
    tot = np.zeros(span_len, dtype=np.float64)
    n_pairs = 0
    for xs in bkt.values():
        if len(xs) < 2:
            continue
        m = min(len(xs), 10)
        for i in range(m):
            for j in range(i + 1, m):
                a, b = xs[i], xs[j]
                n_pairs += 1
                for k in range(span_len):
                    ca, cb_c = a[u0 + k], b[u0 + k]
                    if ca in "ACGT" and cb_c in "ACGT":
                        tot[k] += 1.0
                        if ca == cb_c:
                            same[k] += 1.0
                if n_pairs >= 4000:
                    break
            if n_pairs >= 4000:
                break
        if n_pairs >= 4000:
            break

    if n_pairs < 20:
        return u0, u1
    a_dup = np.where(tot > 0, same / np.maximum(1.0, tot), 0.25)
    if grow_right:
        hi = float(np.median(a_dup[4 : min(span_len, 8)]))
        if hi < 0.70:
            return u0, u1
        thr = max(0.55, 0.5 * (0.25 + hi))
        k_end = 4
        while k_end < span_len and a_dup[k_end] >= thr:
            k_end += 1
        return u0, u0 + k_end
    hi = float(np.median(a_dup[max(0, span_len - 8) : span_len - 4]))
    if hi < 0.70:
        return u0, u1
    thr = max(0.55, 0.5 * (0.25 + hi))
    k_start = span_len - 4
    while k_start > 0 and a_dup[k_start - 1] >= thr:
        k_start -= 1
    return u0 + k_start, u1


def _detect_conserved_motifs(seqs: Sequence[str], k: int = 10, min_frac: float = 0.20):
    n = min(len(seqs), 1500)
    if n == 0:
        return []
    kmer_reads: Counter[str] = Counter()
    kmer_positions: dict[str, list[int]] = defaultdict(list)
    for s in seqs[:n]:
        seen = set()
        for i in range(0, len(s) - k + 1):
            km = s[i : i + k]
            if "N" in km:
                continue
            if km not in seen:
                kmer_reads[km] += 1
                seen.add(km)
            kmer_positions[km].append(i)
    return [
        (km, c / n, float(np.median(kmer_positions[km])), float(np.std(kmer_positions[km])),
         len(kmer_positions[km]) / max(1, c))
        for km, c in kmer_reads.most_common(40)
        if c / n >= min_frac
    ]


def _is_diff_locus(c1: str, c2: str) -> bool:
    """True when c1 and c2 are genuinely different transcripts (immune to 1-3 bp PCR/sequencing errors)."""
    L = min(len(c1), len(c2), 60)
    if L < 20:
        return c1 != c2
    s2 = c2[:L]
    for off in (0, 15, 30):
        if off + 10 <= L and c1[off : off + 10] in s2:
            return False
    return True


def _cross_locus_agreement(
    cb_seqs: Sequence[str],
    cdna_seqs: Sequence[str],
    L: int,
    H: np.ndarray,
    anchor_win: int = 8,
    return_stats: bool = False,
):
    """Exact Cross-Locus Pairwise Agreement A^neq_W(t) = P(r_t == r'_t | r_W == r'_W, cDNA(r) != cDNA(r'))."""
    var_pos = [i for i in range(L) if H[i] >= 1.2]
    if len(var_pos) < anchor_win:
        res0 = np.full(L, 0.25)
        return (res0, 0) if return_stats else res0

    cand_starts = set()
    for i in range(0, L - anchor_win + 1, 2):
        if np.mean(H[i : i + anchor_win]) >= 1.2:
            cand_starts.add(i)
    i = 0
    while i < L:
        if H[i] >= 1.2:
            j = i
            while j < L and H[j] >= 1.2:
                j += 1
            if j - i >= anchor_win:
                cand_starts.add(i)
                cand_starts.add(j - anchor_win)
            i = j
        else:
            i += 1

    best_profiles = []
    for start in sorted(cand_starts):
        buckets: dict[str, list[tuple[int, str]]] = defaultdict(list)
        for idx, (s, c) in enumerate(zip(cb_seqs, cdna_seqs)):
            if len(s) >= L:
                wkey = s[start : start + anchor_win]
                if "N" not in wkey:
                    buckets[wkey].append((idx, c))
        pairs = []
        for items in buckets.values():
            if len(items) < 2:
                continue
            chosen = [items[0]]
            for idx, c in items[1:]:
                if all(_is_diff_locus(c, c0) for _, c0 in chosen):
                    chosen.append((idx, c))
                    if len(chosen) >= 6:
                        break
            for a in range(len(chosen)):
                for b in range(a + 1, len(chosen)):
                    pairs.append((chosen[a][0], chosen[b][0]))
                    if len(pairs) >= 4000:
                        break
                if len(pairs) >= 4000:
                    break
            if len(pairs) >= 4000:
                break
        if len(pairs) < 25:
            continue
        idx1 = np.fromiter((a for a, _ in pairs), dtype=np.int64, count=len(pairs))
        idx2 = np.fromiter((b for _, b in pairs), dtype=np.int64, count=len(pairs))
        arr = np.frombuffer("".join(s[:L] for s in cb_seqs if len(s) >= L).encode("ascii"), dtype=np.uint8)
        # Map original indices into valid-length matrix cleanly
        if len(arr) == len(cb_seqs) * L:
            mat = arr.reshape(len(cb_seqs), L)
            a1, a2 = mat[idx1], mat[idx2]
            valid = ((a1 == 65) | (a1 == 67) | (a1 == 71) | (a1 == 84)) & ((a2 == 65) | (a2 == 67) | (a2 == 71) | (a2 == 84))
            agree = np.where(valid, (a1 == a2).astype(np.float64), 0.25).mean(axis=0, dtype=np.float64)
        else:
            agree = np.zeros(L, dtype=np.float64)
            for i1, i2 in pairs:
                s1, s2 = cb_seqs[i1], cb_seqs[i2]
                for p in range(L):
                    c1, c2 = s1[p], s2[p]
                    if c1 in "ACGT" and c2 in "ACGT":
                        if c1 == c2:
                            agree[p] += 1.0
                    else:
                        agree[p] += 0.25
            agree /= len(pairs)
        outside = [p for p in var_pos if not (start <= p < start + anchor_win)]
        excess = sum(max(0.0, agree[p] - 0.35) for p in outside)
        best_profiles.append((excess, len(pairs), start, agree))

    if not best_profiles:
        res0 = np.full(L, 0.25)
        return (res0, 0) if return_stats else res0
    best_profiles.sort(key=lambda x: (x[0], x[1]), reverse=True)
    _, best_npairs, best_start, best_agree = best_profiles[0]

    def _agree_given(cond_pos: list[int]) -> np.ndarray | None:
        bk: dict[str, list[tuple[int, str]]] = defaultdict(list)
        for idx, (s, c) in enumerate(zip(cb_seqs, cdna_seqs)):
            if len(s) >= L:
                wk = "".join(s[p] for p in cond_pos)
                if "N" not in wk:
                    bk[wk].append((idx, c))
        prs = []
        for items in bk.values():
            if len(items) < 2:
                continue
            chosen = [items[0]]
            for idx, c in items[1:]:
                if all(_is_diff_locus(c, c0) for _, c0 in chosen):
                    chosen.append((idx, c))
                    if len(chosen) >= 6:
                        break
            for a in range(len(chosen)):
                for b in range(a + 1, len(chosen)):
                    prs.append((chosen[a][0], chosen[b][0]))
                    if len(prs) >= 4000:
                        break
                if len(prs) >= 4000:
                    break
            if len(prs) >= 4000:
                break
        if len(prs) < 20:
            return None
        i1a = np.fromiter((a for a, _ in prs), dtype=np.int64, count=len(prs))
        i2a = np.fromiter((b for _, b in prs), dtype=np.int64, count=len(prs))
        ar2 = np.frombuffer("".join(s[:L] for s in cb_seqs if len(s) >= L).encode("ascii"), dtype=np.uint8)
        if len(ar2) == len(cb_seqs) * L:
            m2 = ar2.reshape(len(cb_seqs), L)
            a1b, a2b = m2[i1a], m2[i2a]
            v2 = ((a1b == 65) | (a1b == 67) | (a1b == 71) | (a1b == 84)) & ((a2b == 65) | (a2b == 67) | (a2b == 71) | (a2b == 84))
            return np.where(v2, (a1b == a2b).astype(np.float64), 0.25).mean(axis=0, dtype=np.float64)
        ag2 = np.zeros(L, dtype=np.float64)
        for i1, i2 in prs:
            s1, s2 = cb_seqs[i1], cb_seqs[i2]
            for p in range(L):
                c1, c2 = s1[p], s2[p]
                if c1 in "ACGT" and c2 in "ACGT":
                    if c1 == c2:
                        ag2[p] += 1.0
                else:
                    ag2[p] += 0.25
        return ag2 / len(prs)

    # Unbias W1 without ever conditioning on fewer than `anchor_win` bases (leave-half-out for 10-14 bp CBs like Drop-seq!)
    other_cb = [p for p in var_pos if not (best_start <= p < best_start + anchor_win) and best_agree[p] > 0.50]
    w1_pos = list(range(best_start, best_start + anchor_win))
    if len(other_cb) >= anchor_win:
        ag2 = _agree_given(other_cb[:anchor_win])
        if ag2 is not None:
            for p in w1_pos:
                best_agree[p] = ag2[p]
    elif len(other_cb) >= 4:
        mid = len(w1_pos) // 2
        left_h, right_h = w1_pos[:mid], w1_pos[mid:]
        ag_l = _agree_given(other_cb + right_h)
        ag_r = _agree_given(other_cb + left_h)
        if ag_l is not None:
            for p in left_h:
                best_agree[p] = ag_l[p]
        if ag_r is not None:
            for p in right_h:
                best_agree[p] = ag_r[p]
    return (best_agree, int(best_npairs)) if return_stats else best_agree


def infer_chemistry(
    fastq_paths: Sequence[str | Path],
    native_index=None,
    max_pilot_reads: int = 10000,
) -> ChemistrySpec:
    """Auto-detect single-cell sequencing chemistry directly from raw FASTQ reads with zero flags.

    Parameters
    ----------
    fastq_paths : list of 1 or 2 FASTQ paths (single-end/long-read or paired R1/R2; gzip supported).
    native_index : optional NativeIndex for fast open-syncmer genomic mappability scoring.
    """
    paths = [Path(p) for p in fastq_paths]
    if not (1 <= len(paths) <= 2):
        raise ValueError(f"Expected 1 or 2 FASTQ streams, got {len(paths)}")

    skipped_n_head = False
    if len(paths) == 2:
        s0_p, s1_p, skipped_n_head = _read_fq_paired_sample(paths[0], paths[1], max_pilot_reads)
        streams = [s0_p, s1_p]
    else:
        streams = [_read_fq_sample(paths[0], max_pilot_reads)]
    med_lens = [int(np.median([len(s) for s in st])) if st else 0 for st in streams]

    # Measure genomic mappability via NativeIndex if supplied, else length+sequence diversity heuristic
    if native_index is not None:
        if skipped_n_head and len(streams) == 2:
            import tempfile
            map_rates = []
            with tempfile.TemporaryDirectory() as _td:
                for si, st in enumerate(streams):
                    tp = Path(_td) / f"probe_{si}.fq"
                    tp.write_text("".join(f"@p{k}\n{seq}\n+\n{'I'*len(seq)}\n" for k, seq in enumerate(st[:400])))
                    map_rates.append(native_index.probe_mappability(tp, 400))
        else:
            map_rates = [native_index.probe_mappability(p, 400) for p in paths]
        stream_scores = list(map_rates)
    else:
        map_rates = []
        stream_scores = []
        for st, ml in zip(streams, med_lens):
            if ml >= 45:
                uniq_16 = len({s[5:21] for s in st[:1000] if len(s) >= 21}) / max(1, min(len(st), 1000))
                stream_scores.append(uniq_16)
            else:
                stream_scores.append(0.0)

    # -------------------------------------------------------------------------
    # CASE 1: Single-file long-read scRNA-seq (ONT / PacBio Kinnex concatemers)
    # -------------------------------------------------------------------------
    if len(streams) == 1:
        st = streams[0]
        if med_lens[0] < 200:
            return ChemistrySpec(mode="single_end_no_cb", cdna_stream=0, pilot_reads=len(st), map_rates=map_rates)
        rc_tbl = str.maketrans("ACGTNacgtn", "TGCANtgcan")
        # Scan both orientations so 50/50 mixed-orientation ONT/PacBio adapters always clear min_frac!
        st_both = list(st[:1000]) + [s.translate(rc_tbl)[::-1] for s in st[:1000]]
        motifs = _detect_conserved_motifs(st_both, k=10, min_frac=0.18)
        non_poly = [m for m in motifs if len(set(m[0])) >= 3]
        if not non_poly:
            return ChemistrySpec(
                mode="long_read_no_cb", cdna_stream=0, concatemer=1,
                pilot_reads=len(st), map_rates=map_rates,
            )

        # Pick the conserved motif with the highest yield of poly-T-bracketed technical segments (12..55 bp before poly-T)!
        def _extract_for_anchor(cand_anc: str, sample_reads):
            segs, cdnas = [], []
            n_anc_hits = 0
            term_found = [""]
            for s_orig in sample_reads:
                for s in (s_orig, s_orig.translate(rc_tbl)[::-1]):
                    pos = 0
                    found_in_ori = False
                    anc_in_ori = False
                    while True:
                        idx = s.find(cand_anc, pos)
                        if idx < 0 and len(cand_anc) >= 10:
                            idx = s.find(cand_anc[1:9], pos)
                            if idx >= 0:
                                idx -= 1
                        if idx < 0:
                            break
                        anc_in_ori = True
                        start = idx + len(cand_anc)
                        if start + 80 <= len(s):
                            n_anc_hits += 1
                            sub = s[start : start + 70]
                            pt = sub.find("TTTTTT")
                            t_skip = 12
                            t_kind = ""
                            if pt < 0:
                                for tso_cand in ("TTTCTTATATGGG", "AAGCAGTGGTATCAACGCAGAGT", "GTATCAACGCAGAGT"):
                                    tp = sub.find(tso_cand[:10])
                                    if tp >= 12:
                                        pt = tp
                                        t_skip = len(tso_cand)
                                        t_kind = tso_cand
                                        break
                            if pt < 0:
                                for j in range(10, len(sub) - 6):
                                    if sub[j : j + 6].count("T") >= 5:
                                        pt = j
                                        break
                            if pt >= 12:
                                eff_skip = t_skip
                                if not t_kind:
                                    j_t = start + pt
                                    while j_t < len(s) and s[j_t] == "T":
                                        j_t += 1
                                    eff_skip = max(6, j_t - (start + pt))
                                segs.append(sub[:pt])
                                cdnas.append(s[start + pt + eff_skip : start + pt + eff_skip + 64])
                                if t_kind and not term_found[0]:
                                    term_found[0] = t_kind
                                found_in_ori = True
                        pos = idx + len(cand_anc) + 120
                    if found_in_ori or anc_in_ori:
                        break
            return segs, cdnas, n_anc_hits, term_found[0]

        best_anc = non_poly[0][0]
        best_mult = max(1, round(non_poly[0][4])) if non_poly[0][4] >= 1.8 else 1
        best_yield = -1
        for m in non_poly:
            s_try, _, _, _ = _extract_for_anchor(m[0], st[:300])
            if len(s_try) > best_yield:
                best_yield = len(s_try)
                best_anc = m[0]
                best_mult = max(1, round(m[4])) if m[4] >= 1.8 else 1
        anchor = best_anc
        concat_mult = best_mult
        raw_segs, cdna_segs, n_anc_hits, lr_term = _extract_for_anchor(anchor, st)

        # Genuine barcoded long-read cassettes (10x ONT / Kinnex) pair the adapter with a poly-T spacer
        # in a large fraction of anchor-bearing reads AND show tightly concentrated cassette lengths (low IQR),
        # whereas unbarcoded Smart-seq2 TSO reads only hit random poly-T runs scattered across AT-rich cDNA.
        seg_lens = [len(x) for x in raw_segs]
        polyt_frac = len(raw_segs) / max(1, n_anc_hits)
        seg_iqr = float(np.percentile(seg_lens, 75) - np.percentile(seg_lens, 25)) if len(seg_lens) >= 40 else 999.0
        if len(raw_segs) < 40 or polyt_frac < 0.35 or seg_iqr > 6.0:
            return ChemistrySpec(
                mode="long_read_no_cb", cdna_stream=0, anchor_seq="",
                concatemer=1, pilot_reads=len(st), map_rates=map_rates,
            )
        L_raw = int(np.median(seg_lens))
        clean = [(x, c) for x, c in zip(raw_segs, cdna_segs) if len(x) == L_raw]
        if len(clean) < 60:
            clean = [(x[:L_raw], c) for x, c in zip(raw_segs, cdna_segs) if len(x) >= L_raw]
        c_seqs = [x for x, _ in clean]
        c_cdnas = [c for _, c in clean]
        H, _ = _pos_entropy_and_cov(c_seqs, L_raw)
        var_idx = [i for i in range(L_raw) if H[i] >= 1.35]
        if not var_idx:
            return ChemistrySpec(mode="long_read_no_cb", cdna_stream=0, anchor_seq="", concatemer=1, pilot_reads=len(st), map_rates=map_rates)
        v0, v1 = var_idx[0], var_idx[-1] + 1
        trimmed = [x[v0:v1] for x in c_seqs]
        Lt = v1 - v0
        Ht = H[v0:v1]
        agree = _cross_locus_agreement(trimmed, c_cdnas, Lt, Ht, anchor_win=8)
        thr_cb = 0.5 * (0.25 + float(np.percentile(agree[Ht >= 1.35], 90)))
        is_cb = (Ht >= 1.35) & (agree > max(0.45, thr_cb))
        cb_len = int(np.sum(is_cb))
        umi_len = int(np.sum((Ht >= 1.35) & (~is_cb)))
        # Extend anchor across any constant prefix [0:v0] so extraction starts right at CB!
        full_anchor = anchor
        if v0 > 0:
            pref_cons = "".join(Counter(x[p] for x in c_seqs).most_common(1)[0][0] for p in range(v0))
            full_anchor = anchor + pref_cons
        if cb_len <= 0:
            raise ValueError(
                "VERNIER detected a barcoded long-read cassette but could not resolve a cell barcode span "
                "(cb_len=0). Provide a declarative --seqspec YAML file or an explicit ChemistrySpec."
            )
        return ChemistrySpec(
            mode="long_read_concatemer" if concat_mult >= 2 else "long_read_single",
            cb_stream=0, cdna_stream=0, cb_len=cb_len, umi_len=umi_len,
            anchor_seq=(f"{full_anchor}|{lr_term}" if lr_term else full_anchor), anchor_relative=True, concatemer=concat_mult,
            pilot_reads=len(st), map_rates=map_rates,
        )

    # -------------------------------------------------------------------------
    # CASE 2: Paired-end reads (10x v2/v3/5', untrimmed 150x150 R1, Drop-seq, Parse, inDrop, Smart-seq2, swapped SRA!)
    # -------------------------------------------------------------------------
    if stream_scores[0] > 0.40 and stream_scores[1] > 0.40:
        # Both mates map to genome — could be Smart-seq2 OR untrimmed 150x150 10x where R1 carries CB+UMI+TSO/polyT+cDNA!
        # Check the first 48 bp of BOTH mates for a structured cell-barcode block BEFORE declaring paired_no_cb!
        found_cb_stream = None
        for cand_s in (0, 1):
            Lc = min(med_lens[cand_s], 48)
            if Lc < 16:
                continue
            Hc, _ = _pos_entropy_and_cov(streams[cand_s], Lc)
            ag_c, np_c = _cross_locus_agreement(streams[cand_s], streams[1 - cand_s], Lc, Hc, anchor_win=8, return_stats=True)
            n_cb_pos = int(np.sum((Hc >= 1.2) & (ag_c > 0.55)))
            # Genuine untrimmed barcoded R1 has a 5'-anchored CB block followed by a constant separator/TSO/polyT (H < 1.1)
            cb_prefix = max(8, min(Lc - 1, n_cb_pos))
            has_const_sep = bool(np.any(Hc[cb_prefix:Lc] < 1.1))
            starts_5p = float(np.mean(ag_c[:min(cb_prefix, 12)])) > 0.60
            if np_c >= 40 and 10 <= n_cb_pos <= 26 and starts_5p and has_const_sep:
                found_cb_stream = cand_s
                break
        if found_cb_stream is None:
            return ChemistrySpec(
                mode="paired_no_cb", cb_stream=None, cdna_stream="paired",
                cb_spans=[], umi_span=None, cb_len=0, umi_len=0,
                pilot_reads=len(streams[0]), map_rates=map_rates,
            )
        cb_stream = found_cb_stream
        cdna_stream = 1 - cb_stream
    else:
        cb_stream = 0 if stream_scores[0] < stream_scores[1] else 1
        cdna_stream = 1 - cb_stream

    def _infer_paired_for_orientation(cb_idx: int, max_len: int = 90) -> ChemistrySpec | None:
        cdna_idx = 1 - cb_idx
        st_cb = streams[cb_idx]
        st_cdna = streams[cdna_idx]
        L_check = min(med_lens[cb_idx], max_len)
        if L_check < 6 or not st_cb:
            return None
        H_chk, _ = _pos_entropy_and_cov(st_cb, L_check)
        _, np_init = _cross_locus_agreement(st_cb, st_cdna, L_check, H_chk, anchor_win=8, return_stats=True)
        if np_init < 120 and len(st_cb) >= max_pilot_reads:
            for grow_n in (64000, 160000):
                s0_g, s1_g, _ = _read_fq_paired_sample(paths[0], paths[1], grow_n)
                s_cb_g, s_cd_g = (s0_g, s1_g) if cb_idx == 0 else (s1_g, s0_g)
                st_cb, st_cdna = s_cb_g, s_cd_g
                H_chk, _ = _pos_entropy_and_cov(s_cb_g, L_check)
                _, np_g = _cross_locus_agreement(s_cb_g, s_cd_g, L_check, H_chk, anchor_win=8, return_stats=True)
                if np_g >= 120 or len(s_cb_g) < grow_n:
                    break
        L = L_check

        # Check staggered conserved linker (inDrop phasing stagger: std(pos) in 0.5..5.0!)
        motifs = _detect_conserved_motifs(st_cb, k=10, min_frac=0.50)
        staggered = [m for m in motifs if 0.5 <= m[3] <= 5.0 and len(set(m[0])) >= 3]
        if staggered:
            anc = staggered[0][0]
            left_rev, right_fwd, cdna_al = [], [], []
            for s, c in zip(st_cb, st_cdna):
                idx = s.find(anc)
                if idx >= 8 and idx + len(anc) + 12 <= len(s):
                    left_rev.append(s[:idx][::-1])
                    right_fwd.append(s[idx + len(anc) :])
                    cdna_al.append(c)
            if len(left_rev) < 20 or len(right_fwd) < 20:
                staggered = []
        if staggered:
            Ll = min(30, int(np.max([len(x) for x in left_rev])))
            Lr = min(35, int(np.median([len(x) for x in right_fwd])))
            Hl, cov_l = _pos_entropy_and_cov(left_rev, Ll)
            Hr, cov_r = _pos_entropy_and_cov(right_fwd, Lr)
            l_end = 0
            while l_end < Ll and Hl[l_end] < 1.2:
                l_end += 1
            r_end = 0
            while r_end < Lr and Hr[r_end] < 1.2:
                r_end += 1
            l_var_len = 0
            while l_end + l_var_len < Ll and Hl[l_end + l_var_len] >= 1.2 and cov_l[l_end + l_var_len] >= 0.92:
                l_var_len += 1
            var_seqs, var_cdnas = [], []
            for lr_s, rf_s, c in zip(left_rev, right_fwd, cdna_al):
                if len(lr_s) >= l_end + l_var_len and len(rf_s) >= r_end + 8:
                    var_seqs.append(lr_s[l_end : l_end + l_var_len][::-1] + rf_s[r_end:])
                    var_cdnas.append(c)
            Lv = int(np.median([len(x) for x in var_seqs]))
            clean = [(x[:Lv], c) for x, c in zip(var_seqs, var_cdnas) if len(x) >= Lv]
            c_seqs = [x for x, _ in clean]
            c_cdnas = [c for _, c in clean]
            Hv, _ = _pos_entropy_and_cov(c_seqs, Lv)
            agree = _cross_locus_agreement(c_seqs, c_cdnas, Lv, Hv, anchor_win=8)
            is_cb = (Hv >= 1.2) & (agree > 0.50)
            cb_len_s = int(np.sum(is_cb))
            umi_len_s = int(np.sum((Hv >= 1.2) & (~is_cb)))
            if cb_len_s > 0:
                r_cb_len = max(0, cb_len_s - l_var_len)
                a_spec = f"{anc}:{l_end}:{l_var_len}:{r_end}:{r_cb_len}:{umi_len_s}"
                return ChemistrySpec(
                    mode="anchor_relative_stagger", cb_stream=cb_idx, cdna_stream=cdna_idx,
                    cb_len=cb_len_s, umi_len=umi_len_s, anchor_seq=anc, anchor_spec=a_spec, anchor_relative=True,
                    pilot_reads=len(st_cb), map_rates=map_rates,
                )

        # Standard or multi-linker combinatorial (10x v2/v3/3.1/5', untrimmed 150bp R1, Drop-seq, Parse/SPLiT-seq)
        H, _ = _pos_entropy_and_cov(st_cb, L)
        is_var = H >= 1.2
        agree = _cross_locus_agreement(st_cb, st_cdna, L, H, anchor_win=8)
        cb_top = float(np.percentile(agree[is_var], 90)) if np.any(is_var) else 0.25
        ag_thr = max(0.42, 0.5 * (0.25 + cb_top)) if cb_top > 0.50 else 0.50
        is_cb = is_var & (agree > ag_thr)

        cb_spans: list[tuple[int, int]] = []
        i = 0
        while i < L:
            if is_cb[i]:
                j = i
                while j < L and is_cb[j]:
                    j += 1
                if j - i >= 6:
                    cb_spans.append((i, j))
                i = j
            else:
                i += 1
        cb_len_c = sum(b - a for a, b in cb_spans)
        if cb_len_c <= 0:
            return None

        rem_var = is_var & (~is_cb)
        umi_spans: list[tuple[int, int]] = []
        i = 0
        while i < L:
            if rem_var[i]:
                j = i
                while j < L and rem_var[j]:
                    j += 1
                if j - i >= 4:
                    umi_spans.append((i, j))
                i = j
            else:
                i += 1
        if umi_spans and cb_spans:
            cb_min, cb_max = cb_spans[0][0], cb_spans[-1][1]
            trimmed_umis: list[tuple[int, int]] = []
            for sp in umi_spans:
                if sp[0] == cb_max or sp[1] == cb_min:
                    sp = _trim_umi_span_pcr_dup(st_cb, st_cdna, cb_spans, sp[0], sp[1])
                trimmed_umis.append(sp)
            adj_umis = [sp for sp in trimmed_umis if (sp[0] == cb_max or sp[1] == cb_min) and (4 <= (sp[1] - sp[0]) <= 24)]
            if adj_umis:
                umi_span = max(adj_umis, key=lambda sp: sp[1] - sp[0])
            else:
                umi_span = max(trimmed_umis, key=lambda sp: sp[1] - sp[0])
        else:
            umi_span = max(umi_spans, key=lambda sp: sp[1] - sp[0]) if umi_spans else None
        umi_len_c = (umi_span[1] - umi_span[0]) if umi_span else 0
        return ChemistrySpec(
            mode="combinatorial" if len(cb_spans) > 1 else "standard_droplet",
            cb_stream=cb_idx,
            cdna_stream=cdna_idx,
            cb_spans=cb_spans,
            umi_span=umi_span,
            cb_len=cb_len_c,
            umi_len=umi_len_c,
            pilot_reads=len(st_cb),
            map_rates=map_rates,
        )

    spec = _infer_paired_for_orientation(cb_stream)
    if spec is not None:
        return spec

    # If the lower-mappability mate yielded cb_len == 0 (e.g. an N-corrupted Illumina edge tile at file head
    # caused the true cDNA mate to map at 0%), check the other mate ONLY if it satisfies the same strict
    # 5'-anchored structured-barcode + conserved-separator invariant used for untrimmed barcoded R1 reads.
    alt_cb = 1 - cb_stream
    L_alt = min(med_lens[alt_cb], 48)
    if L_alt >= 16 and streams[alt_cb]:
        spec_alt = _infer_paired_for_orientation(alt_cb, max_len=48)
        if (
            spec_alt is not None
            and spec_alt.mode == "standard_droplet"
            and len(spec_alt.cb_spans) == 1
            and spec_alt.cb_spans[0][0] == 0
            and 10 <= spec_alt.cb_len <= 26
        ):
            H_alt, _ = _pos_entropy_and_cov(streams[alt_cb], L_alt)
            cb_end = min(L_alt - 1, spec_alt.cb_spans[0][1])
            if bool(np.any(H_alt[cb_end:L_alt] < 1.1)):
                return spec_alt

    raise ValueError(
        "VERNIER blind chemistry detection could not identify a cell barcode span in the technical read "
        "(cb_len=0). Provide a declarative --seqspec YAML file or an explicit ChemistrySpec."
    )
