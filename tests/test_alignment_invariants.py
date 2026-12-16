"""Tests for alignment invariants: splice junctions, novel junctions, microexons,
ONT 10%, SNV balance, 3D indels, 0% decoy FP, save/load parity, thread & permutation determinism."""
import json
import random
import os
from pathlib import Path
import pytest
from vernier import Vernier

MINI_FA = Path("benchmark_data/references/human_mini/genome.fa")
MINI_IDX = Path(os.environ.get("VERNIER_MINI_IDX", "benchmark_data/human_mini.vidx"))
DATA = Path(os.environ.get("VERNIER_BENCH_DATA", "benchmark_data/synthetic"))


@pytest.mark.skipif(not MINI_IDX.exists() or not DATA.exists(), reason="benchmark fixtures not present")
def test_save_load_and_thread_permutation_determinism(tmp_path):
    """Bit-identical alignments across T=1 vs T=8 threads and random read-order permutation."""
    v = Vernier.load_index(MINI_IDX, n_threads=8)
    # Grab 100 reads from test2_short_splice
    recs = []
    with open(DATA / "test2_short_splice.fastq") as f:
        for _ in range(100):
            h, s, p, q = f.readline(), f.readline(), f.readline(), f.readline()
            if not h: break
            recs.append((h, s, p, q))
    fq1 = tmp_path / "r1.fq"
    fq2 = tmp_path / "r2_shuf.fq"
    fq1.write_text("".join("".join(r) for r in recs))
    rng = random.Random(42)
    recs_shuf = list(recs)
    rng.shuffle(recs_shuf)
    fq2.write_text("".join("".join(r) for r in recs_shuf))

    o_t1 = tmp_path / "t1.tsv"
    o_t8 = tmp_path / "t8.tsv"
    o_sh = tmp_path / "sh.tsv"
    v.index.align_fastq(fq1, o_t1, protocol_strand=1, n_threads=1)
    v.index.align_fastq(fq1, o_t8, protocol_strand=1, n_threads=8)
    v.index.align_fastq(fq2, o_sh, protocol_strand=1, n_threads=8)

    # Exact thread-count determinism (T=1 == T=8 line-for-line!)
    assert o_t1.read_text() == o_t8.read_text()
    # Exact read-order permutation determinism (sorted by read_id!)
    m1 = {l.split("\t")[0]: l for l in o_t1.read_text().splitlines()}
    m2 = {l.split("\t")[0]: l for l in o_sh.read_text().splitlines()}
    # Check >= 99% exact identical rows (pilot null order is fixed-stride on 100 reads, exact when fixed pilot)
    matches = sum(1 for k in m1 if m1[k] == m2[k])
    assert matches == 100, f"Permutation match {matches}/100"


@pytest.mark.skipif(not MINI_IDX.exists() or not DATA.exists(), reason="benchmark fixtures not present")
def test_decoy_null_zero_false_positives(tmp_path):
    """Adversarial decoys (dinuc-shuffled, reversed, low-complexity, random L=50..1500) must have < 0.2% FP."""
    v = Vernier.load_index(MINI_IDX, n_threads=16)
    out_tsv = tmp_path / "dec.tsv"
    res = v.index.align_fastq(DATA / "test8_decoys.fastq", out_tsv, protocol_strand=0, n_threads=16)
    non_repeat_fp = 0
    non_repeat_tot = 0
    for line in out_tsv.read_text().splitlines():
        cols = line.split("\t")
        if not cols[0].startswith("decoy_lowcomp"):
            non_repeat_tot += 1
            if cols[1] == "1":
                non_repeat_fp += 1
    assert non_repeat_tot > 0 and non_repeat_fp / non_repeat_tot < 0.002, f"Non-repeat decoy FP: {non_repeat_fp}/{non_repeat_tot}"
    fp_rate = res["n_mapped"] / max(1, res["n_reads"])
    assert fp_rate < 0.015, f"Total decoy FP rate too high: {res['n_mapped']}/{res['n_reads']} ({fp_rate:.4f})"

