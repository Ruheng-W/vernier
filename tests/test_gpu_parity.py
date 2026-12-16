"""Exact bit-for-bit CPU vs PyTorch CUDA GPU parity test."""
import os
from pathlib import Path
import numpy as np
import pytest
from vernier import Vernier, VernierGPUAccelerator, gpu_available

MINI_IDX = Path(os.environ.get("VERNIER_MINI_IDX", "benchmark_data/human_mini.vidx"))


@pytest.mark.skipif(not gpu_available() or not MINI_IDX.exists(), reason="CUDA GPU or index unavailable")
def test_gpu_cpu_bit_exact_lookup_parity():
    v = Vernier.load_index(MINI_IDX, n_threads=16)
    gpu = VernierGPUAccelerator(v.index)
    try:
        tbl = v.index.get_zero_copy_tables()
        k = tbl["k"]
        rng = np.random.default_rng(1234)
        kmers = rng.integers(0, 1 << (2 * k), size=200_000, dtype=np.uint64)
        # Mix 50,000 genuine genome k-mers with 150,000 random misses
        gbits = tbl["genome_bits"]
        pos = tbl["postings"][rng.integers(0, len(tbl["postings"]), size=50_000)].astype(np.uint64)
        real_kms = np.zeros(50_000, dtype=np.uint64)
        for bi in range(k):
            gp = pos + bi
            w = gbits[gp >> 5]
            b2 = (w >> ((gp & 31) << 1)) & np.uint64(3)
            real_kms = (real_kms << np.uint64(2)) | b2
        kmers[:50_000] = real_kms

        po_cpu, cnt_cpu = v.index.cpu_lookup_kmers(kmers)
        po_gpu, cnt_gpu = gpu.lookup_kmers(kmers)
        assert np.array_equal(po_cpu, po_gpu)
        assert np.array_equal(cnt_cpu, cnt_gpu)
        assert int(np.sum(cnt_cpu > 0)) >= 50_000
    finally:
        gpu.release()

