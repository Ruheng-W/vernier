"""Parity and streaming invariants for VERNIER v0.4.1 performance optimizations."""
from __future__ import annotations

import gzip
import os
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from vernier import ChemistrySpec, Vernier


def _build_mini_ref(tmp_path: Path) -> tuple[Path, Path, str]:
    rng = random.Random(2026)
    chrom = "".join("ACGT"[rng.randrange(4)] for _ in range(40000))
    # Embed canonical GT..AG splice sites for a 2-exon gene: exon1 [1000,1500), exon2 [5000,5500)
    cl = list(chrom)
    cl[1500], cl[1501] = "G", "T"
    cl[4998], cl[4999] = "A", "G"
    chrom = "".join(cl)
    fa = tmp_path / "ref.fa"
    gtf = tmp_path / "ref.gtf"
    fa.write_text(f">chr1\n{chrom}\n")
    gtf.write_text(
        'chr1\tsim\texon\t1001\t1500\t.\t+\t.\tgene_id "G1"; gene_name "G1"; transcript_id "T1";\n'
        'chr1\tsim\texon\t5001\t5500\t.\t+\t.\tgene_id "G1"; gene_name "G1"; transcript_id "T1";\n'
        'chr1\tsim\texon\t20001\t20800\t.\t-\t.\tgene_id "G2"; gene_name "G2"; transcript_id "T2";\n'
    )
    return fa, gtf, chrom


def _rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def _make_paired_reads(chrom: str, n: int = 1500, seed: int = 7) -> list[tuple[str, str]]:
    rng = random.Random(seed)
    cbs = ["".join("ACGT"[rng.randrange(4)] for _ in range(16)) for _ in range(12)]
    recs = []
    for i in range(n):
        cb = cbs[i % len(cbs)]
        umi = "".join("ACGT"[rng.randrange(4)] for _ in range(12))
        mode = i % 5
        if mode == 0:
            cdna = chrom[1100 + (i % 200) : 1190 + (i % 200)]
        elif mode == 1:
            # Spliced across annotated junction 1500..5000
            ov = 15 + (i % 50)
            cdna = chrom[1500 - ov : 1500] + chrom[5000 : 5000 + (90 - ov)]
        elif mode == 2:
            # Reverse-strand gene G2
            cdna = _rc(chrom[20100 + (i % 300) : 20190 + (i % 300)])
        elif mode == 3:
            # Small 1-bp deletion in G1 exon1
            raw = chrom[1200 + (i % 150) : 1291 + (i % 150)]
            cdna = raw[:40] + raw[41:]
        else:
            # Random decoy (must stay unmapped)
            cdna = "".join("ACGT"[rng.randrange(4)] for _ in range(90))
        r1 = f"@r{i}\n{cb}{umi}\n+\n{'I'*28}\n"
        r2 = f"@r{i}\n{cdna}\n+\n{'I'*len(cdna)}\n"
        recs.append((r1, r2))
    return recs


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX FIFOs required")
def test_fifo_multimember_gzip_streaming_matches_regular_file(tmp_path: Path):
    """Streaming a multi-member .fastq.gz through POSIX FIFOs matches regular-file mapping bit-for-bit."""
    fa, gtf, chrom = _build_mini_ref(tmp_path)
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    recs = _make_paired_reads(chrom, n=1500)
    r1_a = "".join(a for a, _ in recs[:700]).encode()
    r1_b = "".join(a for a, _ in recs[700:]).encode()
    r2_a = "".join(b for _, b in recs[:700]).encode()
    r2_b = "".join(b for _, b in recs[700:]).encode()

    r1_gz = tmp_path / "r1.fastq.gz"
    r2_gz = tmp_path / "r2.fastq.gz"
    r1_gz.write_bytes(gzip.compress(r1_a) + gzip.compress(r1_b))
    r2_gz.write_bytes(gzip.compress(r2_a) + gzip.compress(r2_b))

    chem = ChemistrySpec(mode="paired", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12, strand="forward")
    ad_reg = v.map_and_quantify([r1_gz, r2_gz], chemistry=chem)

    fifo1 = tmp_path / "r1.fifo"
    fifo2 = tmp_path / "r2.fifo"
    os.mkfifo(fifo1)
    os.mkfifo(fifo2)

    w1 = subprocess.Popen(f"cat {r1_gz} > {fifo1}", shell=True)
    w2 = subprocess.Popen(f"cat {r2_gz} > {fifo2}", shell=True)
    try:
        ad_fifo = v.map_and_quantify([fifo1, fifo2], chemistry=chem)
    finally:
        assert w1.wait(timeout=30) == 0
        assert w2.wait(timeout=30) == 0

    s_reg = ad_reg.uns["vernier_mapping_stats"]
    s_fifo = ad_fifo.uns["vernier_mapping_stats"]
    for key in ("total_reads", "mapped_reads", "gene_assigned", "n_spliced", "n_unspliced", "n_ambiguous"):
        assert s_fifo[key] == s_reg[key], f"Mismatch on {key}: {s_fifo[key]} vs {s_reg[key]}"
    assert list(ad_fifo.obs_names) == list(ad_reg.obs_names)
    xr = ad_reg.X.tocsr(); xr.sort_indices()
    xf = ad_fifo.X.tocsr(); xf.sort_indices()
    assert np.array_equal(xr.indptr, xf.indptr)
    assert np.array_equal(xr.indices, xf.indices)
    assert np.array_equal(xr.data, xf.data)
    assert s_reg["n_spliced"] >= 200
    assert s_reg["mapped_reads"] <= 1210  # 300 random decoys remain unmapped

    # Auto-detect chemistry on a FIFO without chemistry= must fail clearly before opening the FIFO
    with pytest.raises(ValueError, match="non-seekable stream"):
        v.map_and_quantify([fifo1, fifo2], chemistry=None)


def test_single_pass_pilot_thread_and_order_determinism(tmp_path: Path):
    """Verify bit-exact thread (1T vs 8T) and full-file read-order permutation invariance (>1,000 reads)."""
    fa, gtf, chrom = _build_mini_ref(tmp_path)
    recs = _make_paired_reads(chrom, n=1600, seed=19)
    rng = random.Random(99)
    perm = list(recs)
    rng.shuffle(perm)

    r1, r2 = tmp_path / "a1.fq", tmp_path / "a2.fq"
    s1, s2 = tmp_path / "b1.fq", tmp_path / "b2.fq"
    r1.write_text("".join(a for a, _ in recs))
    r2.write_text("".join(b for _, b in recs))
    s1.write_text("".join(a for a, _ in perm))
    s2.write_text("".join(b for _, b in perm))

    chem = ChemistrySpec(mode="paired", cb_stream=0, cdna_stream=1, cb_spans=[(0, 16)], umi_span=(16, 28), cb_len=16, umi_len=12, strand="forward")
    v1 = Vernier.from_reference(fa, gtf, n_threads=1)
    v8 = Vernier.from_reference(fa, gtf, n_threads=8)
    a1 = v1.map_and_quantify([r1, r2], chemistry=chem)
    a8 = v8.map_and_quantify([r1, r2], chemistry=chem)
    ap = v8.map_and_quantify([s1, s2], chemistry=chem)

    assert list(a1.obs_names) == list(a8.obs_names) == list(ap.obs_names)
    d1 = a1.X.tocsr() - a8.X.tocsr()
    dp = a8.X.tocsr() - ap.X.tocsr()
    assert (d1.nnz == 0 or np.max(np.abs(d1.data)) == 0.0)
    assert (dp.nnz == 0 or np.max(np.abs(dp.data)) == 0.0)


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX FIFOs required")
def test_long_read_rejects_non_seekable_stream(tmp_path: Path):
    """Long-read two-pass path must reject stdin '-' and FIFOs explicitly instead of returning 0 reads or hanging."""
    fa, gtf, _ = _build_mini_ref(tmp_path)
    v = Vernier.from_reference(fa, gtf, n_threads=2)
    chem_long = ChemistrySpec(mode="long_read", cb_len=0, umi_len=0, anchor_seq="")
    with pytest.raises(RuntimeError, match="Non-seekable FASTQ stream"):
        v.map_and_quantify(["-"], chemistry=chem_long)
    fifo = tmp_path / "long.fifo"
    os.mkfifo(fifo)
    with pytest.raises(RuntimeError, match="Non-seekable FASTQ stream"):
        v.map_and_quantify([fifo], chemistry=chem_long)
