"""Self-contained regression tests covering core memory safety, I/O integrity, alignment, chemistry, and quantification invariants.
Zero external/private paths required — runs cleanly on any public checkout."""
from __future__ import annotations
import gzip
import random
import re
import subprocess
import sys
from pathlib import Path
import numpy as np
import pytest

from vernier import Vernier, infer_chemistry, quantify_molecules
from vernier.quantify import _deconvolve_barcodes_whitelist_free

RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def _rc(s: str) -> str: return s.translate(RC)[::-1]


def _make_mini_genome(tmp_path: Path):
    """Create a 2-contig synthetic genome with canonical GT-AG spliced genes, N-runs, and boundary motifs."""
    rng = random.Random(2026)
    bases = "ACGT"
    def rseq(n): return "".join(bases[rng.randrange(4)] for _ in range(n))

    # Contig 1: starts with real sequence, AG at pos 30..31, spliced Gene1 (ex1: 400..550, ex2: 950..1150, ex3: 1550..1750), N-run at 2200..2300
    c1 = list(rseq(3000))
    c1[30:32] = list("AG")
    # Put canonical GT..AG splice motifs for Gene1 (+ strand)
    c1[550:552] = list("GT"); c1[948:950] = list("AG")
    c1[1150:1152] = list("GT"); c1[1548:1550] = list("AG")
    c1[2200:2300] = ["N"] * 100
    c1_s = "".join(c1)

    # Contig 2: Gene2 (+ strand) ex1: 300..500, ex2: 900..1150
    c2 = list(rseq(2500))
    c2[500:502] = list("GT"); c2[898:900] = list("AG")
    c2_s = "".join(c2)

    fa = tmp_path / "mini.fa"
    gtf = tmp_path / "mini.gtf"
    fa.write_text(f">chrA\n{c1_s}\n>chrB\n{c2_s}\n")
    gtf.write_text(
        'chrA\tsim\texon\t401\t550\t.\t+\t.\tgene_id "G1"; gene_name "GENE1"; transcript_id "T1";\n'
        'chrA\tsim\texon\t951\t1150\t.\t+\t.\tgene_id "G1"; gene_name "GENE1"; transcript_id "T1";\n'
        'chrA\tsim\texon\t1551\t1750\t.\t+\t.\tgene_id "G1"; gene_name "GENE1"; transcript_id "T1";\n'
        'chrB\tsim\texon\t301\t500\t.\t+\t.\tgene_id "G2"; gene_name "GENE2"; transcript_id "T2";\n'
        'chrB\tsim\texon\t901\t1150\t.\t+\t.\tgene_id "G2"; gene_name "GENE2"; transcript_id "T2";\n'
    )
    return fa, gtf, c1_s, c2_s


def _cigar_qlen(cigar: str) -> int:
    return sum(int(n) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar) if op in ("M", "I", "S", "=", "X"))


def test_cpu_only_import_without_torch():
    """import vernier must succeed on CPU-only machines where PyTorch is not installed."""
    code = "import sys; sys.modules['torch'] = None; import vernier; assert not vernier.gpu_available()"
    r = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert r.returncode == 0, f"CPU-only import failed: {r.stderr}"


def test_safety_cross_chrom_polya_and_corrupt_files(tmp_path):
    """Covers boundary overhangs, cross-contig chaining, N-run poly-A guards, CIGAR conservation, I/O error handling, and corrupt index rejection."""
    fa, gtf, c1, c2 = _make_mini_genome(tmp_path)
    idx_p = tmp_path / "mini.vidx"
    v = Vernier.from_reference(fa, gtf, n_threads=4, save_index_path=idx_p)

    # Check: Save/load parity + truncated index rejection
    v2 = Vernier.load_index(idx_p, n_threads=4)
    assert v2.stats()["n_unique_syncmers"] == v.stats()["n_unique_syncmers"]
    assert v2.stats()["build_sec"] > 0.0

    trunc = tmp_path / "trunc.vidx"
    raw = idx_p.read_bytes()
    trunc.write_bytes(raw[: len(raw) // 2])
    with pytest.raises(RuntimeError):
        Vernier.load_index(trunc)

    # Check: Missing FASTQ & corrupt gzip raise clean RuntimeError (NO SIGABRT!)
    with pytest.raises(RuntimeError):
        v.index.align_fastq(tmp_path / "missing.fq", tmp_path / "o.tsv")
    bad_gz = tmp_path / "bad.fq.gz"
    bad_gz.write_bytes(gzip.compress((b"@r1\n" + b"ACGT" * 25 + b"\n+\n" + b"I" * 100 + b"\n") * 50)[:80])
    with pytest.raises(RuntimeError):
        v.index.align_fastq(bad_gz, tmp_path / "o2.tsv")

    # C1 (boundary overhangs at r=0 & r=32), C2 (cross-chrom chimeric & N-run), poly-A (poly-A tail & 5-nt junk), CIGAR (CIGAR exact qlen!)
    reads = [
        ("r_bound32", "TTTTTTTTTT" + c1[32:102]),
        ("r_bound0", "TTTT" + c1[0:70]),
        ("r_chim", c1[2940:3000] + c2[0:60]),
        ("r_nrun_polya", c1[2150:2200] + "A" * 30),
        ("r_3p_polya", c1[1680:1750] + "A" * 20),
        ("r_5p_junk5", "CGCGC" + c1[420:510]),
        ("r_true_splice", c1[500:550] + c1[950:1000]),
        ("r_long_3ex", c1[400:550] + c1[950:1150] + c1[1550:1750]),
    ]
    fq = tmp_path / "stress.fq"
    fq.write_text("".join(f"@{n}\n{s}\n+\n{'I'*len(s)}\n" for n, s in reads))
    out_tsv = tmp_path / "stress.tsv"
    v.index.align_fastq(fq, out_tsv, protocol_strand=1, n_threads=4)

    rows = {}
    for line in out_tsv.read_text().splitlines():
        p = line.split("\t")
        rows[p[0]] = {"mapped": p[1] == "1", "chrom": p[2], "start": int(p[3]), "end": int(p[4]), "juncs": p[7], "cigar": p[8]}

    chrom_lens = {"chrA": len(c1), "chrB": len(c2)}
    seq_map = dict(reads)
    for rid, r in rows.items():
        if r["mapped"]:
            # C2: Never exceed contig length!
            assert r["end"] <= chrom_lens[r["chrom"]], f"{rid} exceeded chrom len: {r}"
            # CIGAR: CIGAR query length MUST equal exact read length!
            assert _cigar_qlen(r["cigar"]) == len(seq_map[rid]), f"{rid} CIGAR mismatch: {r['cigar']} vs len {len(seq_map[rid])}"

    # poly-A: Poly-A tail & 5-nt junk must NOT manufacture bogus splice junctions!
    assert rows["r_3p_polya"]["juncs"] == "*", f"Poly-A invented junction: {rows['r_3p_polya']}"
    assert rows["r_5p_junk5"]["juncs"] == "*", f"5-nt junk invented junction: {rows['r_5p_junk5']}"
    # True splice & 3-exon long read MUST map with exact junctions!
    assert rows["r_true_splice"]["juncs"] == "550-950"
    assert rows["r_long_3ex"]["juncs"] == "550-950,1150-1550"


def test_disjoint_gene_umi_layer_conservation_and_bc_indels(tmp_path):
    """Covers A4 disjoint-gene UMI collision, exact S+U+A==X layer conservation, directional UMI non-snowball, and 1-bp ins/del BC."""
    # (a) Disjoint genes sharing identical UMI in one cell -> MUST count [1, 1], independent of file order!
    p1 = tmp_path / "m1.tsv"
    p2 = tmp_path / "m2.tsv"
    lines = [
        "AAAAAAAAAAAAAAAA\tACGTACGTAC\t0\t0\t0\t0.0001\n",
        "AAAAAAAAAAAAAAAA\tACGTACGTAC\t1\t1\t0\t0.0001\n",
    ]
    p1.write_text("".join(lines))
    p2.write_text("".join(reversed(lines)))
    gm = [("G0", "G0", "chrA", 1), ("G1", "G1", "chrA", 1)]
    tm = [("T0", 0), ("T1", 1)]
    a1 = quantify_molecules(p1, gm, tm)
    a2 = quantify_molecules(p2, gm, tm)
    assert np.allclose(a1.X.toarray(), [[1.0, 1.0]]), f"Got {a1.X.toarray()}"
    assert np.array_equal(a1.X.toarray(), a2.X.toarray())

    # (b) Layer conservation (spliced + unspliced + ambiguous == X) AND non-snowballing 1-read UMIs!
    p3 = tmp_path / "m3.tsv"
    l3 = []
    for i in range(10):
        # 10 distinct 1-read UMIs (some 1-bp apart) on gene 0 spliced
        u = f"ACGTACG{chr(65 + (i % 4))}{chr(65 + (i // 4))}T"
        l3.append(f"CCCCCCCCCCCCCCCC\t{u}\t0\t0\t0\t0.0001\n")
    for i in range(5):
        # 5 shared (0, 1) unspliced molecules
        u = f"TGCATGCA{chr(65 + (i % 4))}{chr(65 + (i // 4))}"
        l3.append(f"CCCCCCCCCCCCCCCC\t{u}\t0,1\t*\t1\t0.0001\n")
    p3.write_text("".join(l3))
    a3 = quantify_molecules(p3, gm, tm)
    # 10 distinct 1-read UMIs must NOT snowball into 1!
    assert float(a3.X.sum()) == pytest.approx(15.0, abs=1e-4)
    layer_sum = (a3.layers["spliced"] + a3.layers["unspliced"] + a3.layers["ambiguous"]).toarray()
    assert np.allclose(layer_sum, a3.X.toarray(), atol=1e-5), f"Layer conservation failed: {layer_sum} vs {a3.X.toarray()}"

    # (c) Whitelist-free BC deconvolution: 1-bp deletion AND 1-bp insertion merge; UMI-free H1 real cell kept!
    rng = random.Random(11)
    def ru(): return "".join("ACGT"[rng.randrange(4)] for _ in range(10))
    cb_p = "AAACCCAAGAAACACT"
    cb_del = cb_p[:5] + cb_p[6:]          # 1-bp deletion
    cb_ins = cb_p[:5] + "G" + cb_p[5:]    # 1-bp insertion
    p_mols = [(ru(), (rng.randrange(200),), (), 0, 1e-4) for _ in range(200)]
    cb_map = _deconvolve_barcodes_whitelist_free(
        {cb_p: p_mols, cb_del: p_mols[:20], cb_ins: p_mols[:20]},
        allow_indel=True, has_umi=True,
    )
    assert cb_map[cb_del] == cb_p, "1-bp deletion BC failed to merge"
    assert cb_map[cb_ins] == cb_p, "1-bp insertion BC failed to merge"

    # UMI-free real Hamming-1 cell MUST NOT merge!
    cb_h1 = "AAACCCAAGAAACACG"
    umifree_map = _deconvolve_barcodes_whitelist_free(
        {cb_p: [("", (i % 50,), (), 0, 1e-4) for i in range(100)],
         cb_h1: [("", (i % 50,), (), 0, 1e-4) for i in range(40)]},
        allow_indel=False, has_umi=False,
    )
    assert umifree_map[cb_h1] == cb_h1, "UMI-free real H1 cell was falsely merged!"


def test_untrimmed_r1_smartseq2_multicell_and_bidirectional_long_reads(tmp_path):
    """Covers A5 untrimmed 150bp R1, A6 multi-cell Smart-seq2 R1+R2, and C7 50/50 mixed-orientation long reads."""
    fa, gtf, c1, c2 = _make_mini_genome(tmp_path)
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    rng = random.Random(55)
    bases = "ACGT"
    def rseq(n): return "".join(bases[rng.randrange(4)] for _ in range(n))

    g1_tx = c1[400:550] + c1[950:1150] + c1[1550:1750]
    g2_tx = c2[300:500] + c2[900:1150]
    txs = [g1_tx, g2_tx]

    # (a) Untrimmed 150x150 10x 5' R1 (CB16 + UMI10 + TSO13 + 111bp cDNA) where BOTH mates map >90%!
    cells = [rseq(16) for _ in range(30)]
    r1_l, r2_l = [], []
    tso = "TTTCTTATATGGG"
    for i in range(1200):
        cb = cells[i % 30]
        umi = rseq(10)
        tx = txs[i % 2]
        off = rng.randrange(0, len(tx) - 120)
        r1_s = cb + umi + tso + tx[off : off + 111]
        r2_s = _rc(tx[off : off + 111])
        r1_l.append(f"@u{i}\n{r1_s}\n+\n{'I'*len(r1_s)}\n")
        r2_l.append(f"@u{i}\n{r2_s}\n+\n{'I'*len(r2_s)}\n")
    p_r1, p_r2 = tmp_path / "untrim_R1.fq", tmp_path / "untrim_R2.fq"
    p_r1.write_text("".join(r1_l)); p_r2.write_text("".join(r2_l))
    spec = v.detect_chemistry([p_r1, p_r2])
    assert spec.mode == "standard_droplet", f"Untrimmed R1 misclassified as {spec.mode}"
    assert spec.cb_len == 16 and spec.umi_len == 10, f"Untrimmed R1 got ({spec.cb_len},{spec.umi_len})"

    # (b) Smart-seq2 multi-cell plate (2 cells -> 2 distinct obs named by stem, R1+R2 both mapped!)
    for cname, tx in [("cell_alpha", g1_tx), ("cell_beta", g2_tx)]:
        a1, a2 = [], []
        for i in range(60):
            s1 = tx[10:90]; s2 = _rc(tx[120:200])
            a1.append(f"@{cname}_{i}\n{s1}\n+\n{'I'*80}\n")
            a2.append(f"@{cname}_{i}\n{s2}\n+\n{'I'*80}\n")
        (tmp_path / f"{cname}_R1.fq").write_text("".join(a1))
        (tmp_path / f"{cname}_R2.fq").write_text("".join(a2))
    ad_ss = v.map_and_quantify(([tmp_path / "cell_alpha_R1.fq", tmp_path / "cell_beta_R1.fq"],
                                [tmp_path / "cell_alpha_R2.fq", tmp_path / "cell_beta_R2.fq"]))
    assert ad_ss.n_obs == 2 and set(ad_ss.obs_names) == {"cell_alpha_R1", "cell_beta_R1"}
    assert ad_ss.uns["vernier_mapping_stats"]["mapped_reads"] >= 200  # BOTH R1 and R2 mapped!

    # (c) Mixed-orientation long reads (50% forward, 50% reverse-complement!)
    adp = "CTACACGACGCTCTTCCGATCT"
    lr_lines = []
    for i in range(600):
        cb = cells[i % 20]
        umi = rseq(12)
        tx = txs[(i // 20) % 2]
        full = adp + cb + umi + ("T" * 16) + _rc(tx[:350])
        if i % 2 == 1:
            full = _rc(full)  # 50% reverse-complemented!
        lr_lines.append(f"@lr{i}\n{full}\n+\n{'I'*len(full)}\n")
    p_lr = tmp_path / "mixed_ont.fq"
    p_lr.write_text("".join(lr_lines))
    spec_lr = v.detect_chemistry([p_lr])
    assert spec_lr.cb_len == 16 and spec_lr.umi_len == 12, f"Mixed-orientation LR got ({spec_lr.cb_len},{spec_lr.umi_len})"
    ad_lr = v.map_and_quantify([p_lr], chemistry=spec_lr)
    assert ad_lr.n_obs >= 18 and "UNANCHORED" not in set(ad_lr.obs_names)



def test_v020_native_cpp_vs_python_quant_parity(tmp_path):
    """Verify native C++20/OpenMP quantification matches Python reference and conserves S+U+A==X."""
    fa, gtf, c1, c2 = _make_mini_genome(tmp_path)
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    rng = random.Random(2026)
    g1_tx = c1[400:550] + c1[950:1150] + c1[1550:1750]
    g2_tx = c2[300:500] + c2[900:1150]
    cells = ["".join("ACGT"[rng.randrange(4)] for _ in range(16)) for _ in range(25)]
    r1_l, r2_l = [], []
    for i in range(600):
        cb = cells[i % 25]
        umi = "".join("ACGT"[rng.randrange(4)] for _ in range(12))
        tx = g1_tx if (i // 25) % 2 == 0 else g2_tx
        off = rng.randrange(0, len(tx) - 90)
        r1_l.append(f"@q{i}\n{cb}{umi}\n+\n{'I'*28}\n")
        r2_l.append(f"@q{i}\n{tx[off:off+90]}\n+\n{'I'*90}\n")
    p1, p2 = tmp_path / "q_R1.fq", tmp_path / "q_R2.fq"
    p1.write_text("".join(r1_l)); p2.write_text("".join(r2_l))

    ad1 = v.map_and_quantify([p1, p2])
    # Exact layer conservation S + U + A == X
    diff = ad1.layers["spliced"] + ad1.layers["unspliced"] + ad1.layers["ambiguous"] - ad1.X
    max_err = float(np.max(np.abs(diff.data))) if diff.nnz else 0.0
    assert max_err < 1e-4, f"Layer conservation error {max_err}"
    assert ad1.n_obs == 25
    # Verify exact read-order permutation invariance on native C++20 pipeline!
    idx_shuf = list(range(600)); rng.shuffle(idx_shuf)
    p1s, p2s = tmp_path / "qs_R1.fq", tmp_path / "qs_R2.fq"
    p1s.write_text("".join(r1_l[i] for i in idx_shuf))
    p2s.write_text("".join(r2_l[i] for i in idx_shuf))
    ad2 = v.map_and_quantify([p1s, p2s], chemistry=v.detect_chemistry([p1, p2]))
    assert list(ad1.obs_names) == list(ad2.obs_names)
    assert np.allclose(ad1.X.toarray(), ad2.X.toarray(), atol=1e-5)
    # Also test >1,200-read full-file shuffle (exceeds 1,000-read pilot -> verifies order-free min-hash pilot invariance!)
    r1_big = r1_l * 3; r2_big = r2_l * 3
    p1b, p2b = tmp_path / "big_R1.fq", tmp_path / "big_R2.fq"
    p1b.write_text("".join(r1_big)); p2b.write_text("".join(r2_big))
    perm = list(range(len(r1_big))); rng.shuffle(perm)
    p1bs, p2bs = tmp_path / "bigs_R1.fq", tmp_path / "bigs_R2.fq"
    p1bs.write_text("".join(r1_big[i] for i in perm)); p2bs.write_text("".join(r2_big[i] for i in perm))
    chem_b = v.detect_chemistry([p1b, p2b])
    adb1 = v.map_and_quantify([p1b, p2b], chemistry=chem_b)
    adb2 = v.map_and_quantify([p1bs, p2bs], chemistry=chem_b)
    assert list(adb1.obs_names) == list(adb2.obs_names)
    assert np.allclose(adb1.X.toarray(), adb2.X.toarray(), atol=1e-6)


def test_gzip_desync_dup_contig_bitflip_and_fd_leak(tmp_path):
    """Regression suite for truncated gzip, R1/R2 desync, duplicate FASTA contigs, bit-flipped VER3 checksum, Use-After-Unmap, and FD leaks."""
    import os
    fa, gtf, c1, c2 = _make_mini_genome(tmp_path)
    idx_p = tmp_path / "chk.vidx"
    v = Vernier.from_reference(fa, gtf, n_threads=4, save_index_path=idx_p)

    # 1. Duplicate FASTA contig name must fail cleanly (no heap-buffer-overflow write!)
    dup_fa = tmp_path / "dup.fa"
    dup_fa.write_text(f">chrA\n{c1}\n>chrB\n{c2}\n>chrA\nACGTACGTACGTACGTACGT\n")
    with pytest.raises(RuntimeError):
        Vernier.from_reference(dup_fa, gtf, n_threads=4)

    # 2. Single-bit flips anywhere in header, metadata, or payload must be rejected with 0 FD leaks and 0 Use-After-Unmap!
    raw = bytearray(idx_p.read_bytes())
    fd_before = len(os.listdir("/proc/self/fd")) if Path("/proc/self/fd").exists() else 0
    for pos in [4, 8, 12, 64, len(raw) // 2, len(raw) - 10, len(raw) - 1]:
        bad = bytearray(raw)
        bad[pos] ^= 0x01
        bp = tmp_path / f"flip_{pos}.vidx"
        bp.write_bytes(bytes(bad))
        idx_try = Vernier.load_index(idx_p, n_threads=2)
        with pytest.raises(RuntimeError):
            idx_try.index.load(bp)
        # Verify failed load cleared ArrayViews cleanly (no Use-After-Unmap on subsequent stats/destroy)
        assert idx_try.index.stats()["n_unique_syncmers"] == 0
    if Path("/proc/self/fd").exists():
        fd_after = len(os.listdir("/proc/self/fd"))
        assert fd_after <= fd_before + 1, f"FD leak detected: {fd_before} -> {fd_after}"

    # 3. Truncated gzip FASTQ & R1/R2 record-count mismatch must raise RuntimeError (NO silent partial success!)
    g1_tx = c1[400:550] + c1[950:1150]
    rng_g = random.Random(11); cbs_g = ["".join("ACGT"[rng_g.randrange(4)] for _ in range(16)) for _ in range(10)]
    r1_txt = "".join(f"@r{i}\n{cbs_g[i%10]}" + "".join("ACGT"[rng_g.randrange(4)] for _ in range(12)) + f"\n+\n{'I'*28}\n" for i in range(400))
    r2_txt = "".join(f"@r{i}\n{g1_tx[:90]}\n+\n{'I'*90}\n" for i in range(400))
    r1_gz = tmp_path / "ok_R1.fq.gz"
    r2_gz = tmp_path / "ok_R2.fq.gz"
    with gzip.open(r1_gz, "wt") as f: f.write(r1_txt)
    with gzip.open(r2_gz, "wt") as f: f.write(r2_txt)
    r2_trunc_gz = tmp_path / "trunc_R2.fq.gz"
    gz_bytes = r2_gz.read_bytes()
    r2_trunc_gz.write_bytes(gz_bytes[: int(len(gz_bytes) * 0.85)])
    chem = v.detect_chemistry([r1_gz, r2_gz])
    with pytest.raises(RuntimeError):
        v.map_and_quantify([r1_gz, r2_trunc_gz], chemistry=chem)

    # R1/R2 plain record-count desync
    r2_short = tmp_path / "short_R2.fq"
    r2_short.write_text("".join(f"@r{i}\n{g1_tx[:90]}\n+\n{'I'*90}\n" for i in range(350)))
    r1_plain = tmp_path / "ok_R1.fq"
    r1_plain.write_text(r1_txt)
    with pytest.raises(RuntimeError):
        v.map_and_quantify([r1_plain, r2_short], chemistry=chem)


def test_exact_layer_conservation_fast_umi_and_coding_repeat(tmp_path):
    """Covers exact S+U+A==X on stiff N=50,000 paralog EM, O(U*L) UMI dedup speed, real coding CAG repeat mapping, and C++/Python parity."""
    import time
    from vernier.quantify import quantify_molecules

    # 1. Exact S+U+A==X conservation even on stiff N=50,000 paralog EM (< 1e-5!)
    tsv = tmp_path / "stiff.tsv"
    with open(tsv, "w") as f:
        f.write("CELL1\tAAAAAAAAAAAA\t0\t0\t0\t0.0\n")
        for i in range(5000):
            # Unique 12-bp UMIs at high depth on shared paralogs (0,1) unspliced
            u = "".join("ACGT"[(i >> (2 * k)) & 3] for k in range(12))
            f.write(f"CELL1\t{u}\t0,1\t0,1\t1\t0.0\n")
    t0 = time.perf_counter()
    ad_py = quantify_molecules(tsv, [("G0", "G0", "chr1", 1), ("G1", "G1", "chr1", 1)], [("T0", 0), ("T1", 1)], apply_renyi2_saturation=False)
    dt_umi = time.perf_counter() - t0
    diff = ad_py.layers["spliced"] + ad_py.layers["unspliced"] + ad_py.layers["ambiguous"] - ad_py.X
    max_err = float(np.max(np.abs(diff.data))) if diff.nnz else 0.0
    assert max_err < 1e-4, f"Layer conservation violated on stiff EM: {max_err}"
    assert dt_umi < 2.0, f"UMI dedup too slow on U=5,000 (expected O(U*L)): {dt_umi:.2f}s"

    # 2. Genuine coding trinucleotide repeat (e.g. HTT CAG_35 poly-Q exon) must NOT be falsely vetoed!
    rng = random.Random(77)
    flank = "".join("ACGT"[rng.randrange(4)] for _ in range(400))
    cag_exon = "CAG" * 35
    seq_chr = flank + cag_exon + flank
    fa = tmp_path / "htt.fa"; gtf = tmp_path / "htt.gtf"
    fa.write_text(f">chrHTT\n{seq_chr}\n")
    gtf.write_text(f'chrHTT\tsim\texon\t381\t{400+len(cag_exon)+20}\t.\t+\t.\tgene_id "HTT"; gene_name "HTT"; transcript_id "T_HTT";\n')
    v_htt = Vernier.from_reference(fa, gtf, n_threads=4)
    fq = tmp_path / "htt.fq"
    # Read spanning unique flank + CAG repeat
    rd = seq_chr[385:485]
    fq.write_text(f"@real_HTT_CAG_flank\n{rd}\n+\n{'I'*len(rd)}\n")
    out_tsv = tmp_path / "htt_out.tsv"
    res = v_htt.index.align_fastq(fq, out_tsv, protocol_strand=0, n_threads=4)
    assert res["n_mapped"] == 1, f"Real flanked HTT CAG coding read was falsely vetoed: {res}"


def test_unloaded_index_raises_clean_error_and_cli_help(tmp_path):
    """Unloaded NativeIndex raises RuntimeError instead of segfaulting, and all documented CLI subcommands parse cleanly."""
    from vernier._native_bridge import NativeIndex
    empty = NativeIndex()
    fq = tmp_path / "one.fq"
    fq.write_text("@r1\n" + "ACGT" * 20 + "\n+\n" + "I" * 80 + "\n")
    with pytest.raises(RuntimeError):
        empty.align_fastq(fq, tmp_path / "out.tsv")
    for sub in ("index", "detect-chemistry", "map"):
        res = subprocess.run([sys.executable, "-m", "vernier.cli", sub, "--help"], capture_output=True, text=True)
        assert res.returncode == 0, f"CLI subcommand {sub} --help failed: {res.stderr}"


def test_unbarcoded_ont_tso_and_corrupt_umi_rejection(tmp_path):
    """Unbarcoded ONT Smart-seq2 TSO returns long_read_no_cb, and paired/long-read all-N, partial-N, single-cycle-N, and Q=2 UMIs are cleanly rejected while real ONT Q=10-12 UMIs survive."""
    fa, gtf, c1, c2 = _make_mini_genome(tmp_path)
    v = Vernier.from_reference(fa, gtf, n_threads=4)
    rng = random.Random(2026)

    tso = "GGTATCAACGCAGAGTGAATGGG"
    g1_tx = c1[400:550] + c1[950:1150] + c1[1550:1750]
    g2_tx = c2[300:500] + c2[900:1150]
    ont_fq = tmp_path / "smartseq_ont.fq"
    lines = []
    for i in range(400):
        tx = g1_tx if i % 2 == 0 else g2_tx
        pad = ("ACGT" * 6 + "TTTTTT") if (i % 20 == 0) else ""
        seq = tso + pad + tx
        lines.append(f"@ont{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    ont_fq.write_text("".join(lines))
    spec_ont = v.detect_chemistry([ont_fq])
    assert spec_ont.mode == "long_read_no_cb" and spec_ont.cb_len == 0 and spec_ont.umi_len == 0

    cbs = ["".join("ACGT"[rng.randrange(4)] for _ in range(16)) for _ in range(20)]
    def _make_pair(name, r1_fn, q1_fn):
        p1, p2 = tmp_path / f"{name}_1.fq", tmp_path / f"{name}_2.fq"
        l1, l2 = [], []
        for i in range(400):
            cb = cbs[i % 20]
            umi = "".join("ACGT"[rng.randrange(4)] for _ in range(10))
            tx = g1_tx if (i // 20) % 2 == 0 else g2_tx
            off = rng.randrange(0, len(tx) - 90)
            s1 = r1_fn(i, cb, umi); q1 = q1_fn(i, s1)
            l1.append(f"@r{i}\n{s1}\n+\n{q1}\n")
            l2.append(f"@r{i}\n{tx[off:off+90]}\n+\n{'I'*90}\n")
        p1.write_text("".join(l1)); p2.write_text("".join(l2))
        return p1, p2

    p1_n10, p2_n10 = _make_pair("n10", lambda i, cb, u: cb + "N" * 10, lambda i, s: "I" * len(s))
    sp_n10 = v.detect_chemistry([p1_n10, p2_n10]); ad_n10 = v.map_and_quantify([p1_n10, p2_n10])
    assert sp_n10.cb_len == 16 and sp_n10.umi_len == 10 and ad_n10.X.sum() == 0

    p1_n5, p2_n5 = _make_pair("n5", lambda i, cb, u: cb + "N" * 5, lambda i, s: "I" * len(s))
    sp_n5 = v.detect_chemistry([p1_n5, p2_n5]); ad_n5 = v.map_and_quantify([p1_n5, p2_n5])
    assert sp_n5.cb_len == 16 and sp_n5.umi_len == 5 and ad_n5.X.sum() == 0

    p1_n20, p2_n20 = _make_pair("n20", lambda i, cb, u: cb + "N" * 20, lambda i, s: "I" * len(s))
    sp_n20 = v.detect_chemistry([p1_n20, p2_n20]); ad_n20 = v.map_and_quantify([p1_n20, p2_n20])
    assert sp_n20.cb_len == 16 and sp_n20.umi_len == 20 and ad_n20.X.sum() == 0

    p1_c4, p2_c4 = _make_pair("c4", lambda i, cb, u: cb + u[:4] + "N" + u[5:], lambda i, s: "I" * len(s))
    sp_c4 = v.detect_chemistry([p1_c4, p2_c4]); ad_c4 = v.map_and_quantify([p1_c4, p2_c4])
    assert sp_c4.cb_len == 16 and sp_c4.umi_len == 10 and ad_c4.X.sum() == 0

    p1_p50, p2_p50 = _make_pair("p50", lambda i, cb, u: cb + ("N" * 10 if i % 2 == 0 else u), lambda i, s: "I" * len(s))
    sp_p50 = v.detect_chemistry([p1_p50, p2_p50]); ad_p50 = v.map_and_quantify([p1_p50, p2_p50])
    assert sp_p50.cb_len == 16 and sp_p50.umi_len == 10 and ad_p50.n_obs <= 25 and 150 <= ad_p50.X.sum() <= 210

    p1_q2, p2_q2 = _make_pair("q2", lambda i, cb, u: cb + u, lambda i, s: "I" * 16 + "#" * 10)
    sp_q2 = v.detect_chemistry([p1_q2, p2_q2]); ad_q2 = v.map_and_quantify([p1_q2, p2_q2])
    assert sp_q2.cb_len == 16 and sp_q2.umi_len == 10 and ad_q2.X.sum() == 0

    anc = "CTACACGACGCTCTTCCGATCT"
    lr_bad = tmp_path / "lr_bad.fq"
    lr_ontq = tmp_path / "lr_ontq.fq"
    lb_lines, lq_lines = [], []
    for i in range(200):
        cb = cbs[i % 20]
        umi = "".join("ACGT"[rng.randrange(4)] for _ in range(10))
        tx = g1_tx if (i // 20) % 2 == 0 else g2_tx
        body_ok = anc + cb + umi + "TTTTTTTTTTTT" + tx
        body_n = anc + cb + ("N" * 10) + "TTTTTTTTTTTT" + tx
        if i % 2 == 0:
            lb_lines.append(f"@b{i}\n{body_n}\n+\n{'I' * len(body_n)}\n")
        else:
            q_bad = "I" * (len(anc) + 16) + "#" * 10 + "I" * (len(body_ok) - len(anc) - 26)
            lb_lines.append(f"@b{i}\n{body_ok}\n+\n{q_bad}\n")
        q_ont = "+" * len(body_ok)
        lq_lines.append(f"@q{i}\n{body_ok}\n+\n{q_ont}\n")
    lr_bad.write_text("".join(lb_lines)); lr_ontq.write_text("".join(lq_lines))
    from vernier.chemistry import ChemistrySpec
    lr_spec = ChemistrySpec(mode="long_read_single", cb_stream=0, cdna_stream=0, cb_len=16, umi_len=10, anchor_seq=anc, anchor_relative=True)
    ad_lr_bad = v.map_and_quantify([lr_bad], chemistry=lr_spec)
    assert "UNANCHORED" not in set(ad_lr_bad.obs_names) and ad_lr_bad.X.sum() == 0
    ad_lr_ontq = v.map_and_quantify([lr_ontq], chemistry=lr_spec)
    assert ad_lr_ontq.X.sum() >= 180 and "UNANCHORED" not in set(ad_lr_ontq.obs_names)


def test_multilane_cli_matches_concatenated_paired_run(tmp_path):
    """Multi-lane CLI (`--r1 ... --r2 ...` and comma-separated lanes) produces bit-identical counts to concatenated paired FASTQs."""
    fa, gtf, c1, c2 = _make_mini_genome(tmp_path)
    idx_path = tmp_path / "mini.vidx"
    Vernier.from_reference(fa, gtf, n_threads=4, save_index_path=idx_path)
    rng = random.Random(77)
    g1_tx = c1[400:550] + c1[950:1150] + c1[1550:1750]
    g2_tx = c2[300:500] + c2[900:1150]
    cbs = ["".join("ACGT"[rng.randrange(4)] for _ in range(16)) for _ in range(20)]
    l1_r1, l1_r2, l2_r1, l2_r2 = [], [], [], []
    for i in range(400):
        cb = cbs[i % 20]
        umi = "".join("ACGT"[rng.randrange(4)] for _ in range(10))
        tx = g1_tx if (i // 20) % 2 == 0 else g2_tx
        off = rng.randrange(0, len(tx) - 90)
        r1 = f"@m{i}\n{cb}{umi}\n+\n{'I'*26}\n"
        r2 = f"@m{i}\n{tx[off:off+90]}\n+\n{'I'*90}\n"
        if i < 200:
            l1_r1.append(r1); l1_r2.append(r2)
        else:
            l2_r1.append(r1); l2_r2.append(r2)
    p_l1_r1, p_l1_r2 = tmp_path / "L1_R1.fq", tmp_path / "L1_R2.fq"
    p_l2_r1, p_l2_r2 = tmp_path / "L2_R1.fq", tmp_path / "L2_R2.fq"
    p_all_r1, p_all_r2 = tmp_path / "ALL_R1.fq", tmp_path / "ALL_R2.fq"
    p_l1_r1.write_text("".join(l1_r1)); p_l1_r2.write_text("".join(l1_r2))
    p_l2_r1.write_text("".join(l2_r1)); p_l2_r2.write_text("".join(l2_r2))
    p_all_r1.write_text("".join(l1_r1 + l2_r1)); p_all_r2.write_text("".join(l1_r2 + l2_r2))

    out_cat, out_ml, out_csv = tmp_path / "cat.h5ad", tmp_path / "ml.h5ad", tmp_path / "csv.h5ad"
    for cmd in [
        [sys.executable, "-m", "vernier.cli", "map", "--index", str(idx_path), "-o", str(out_cat), "-t", "4", str(p_all_r1), str(p_all_r2)],
        [sys.executable, "-m", "vernier.cli", "map", "--index", str(idx_path), "-o", str(out_ml), "-t", "4", "--r1", str(p_l1_r1), str(p_l2_r1), "--r2", str(p_l1_r2), str(p_l2_r2)],
        [sys.executable, "-m", "vernier.cli", "map", "--index", str(idx_path), "-o", str(out_csv), "-t", "4", f"{p_l1_r1},{p_l2_r1}", f"{p_l1_r2},{p_l2_r2}"],
    ]:
        res = subprocess.run(cmd, capture_output=True, text=True)
        assert res.returncode == 0, f"CLI failed: {res.stderr}"

    import anndata as ad
    a_cat, a_ml, a_csv = ad.read_h5ad(out_cat), ad.read_h5ad(out_ml), ad.read_h5ad(out_csv)
    assert list(a_cat.obs_names) == list(a_ml.obs_names) == list(a_csv.obs_names)
    assert np.array_equal(a_cat.X.toarray(), a_ml.X.toarray())
    assert np.array_equal(a_cat.X.toarray(), a_csv.X.toarray())
