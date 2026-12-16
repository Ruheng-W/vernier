"""Tests for blind zero-flag chemistry & geometry auto-detection."""
import json
import os
from pathlib import Path
import pytest
from vernier import Vernier

MINI_IDX = Path(os.environ.get("VERNIER_MINI_IDX", "benchmark_data/human_mini.vidx"))
CHEM_DIR = Path(os.environ.get("VERNIER_BENCH_DATA", "benchmark_data/synthetic")) / "test6_chemistry"


@pytest.mark.skipif(not MINI_IDX.exists() or not CHEM_DIR.exists(), reason="benchmark fixtures not present")
def test_blind_chemistry_all_11_synthetic():
    v = Vernier.load_index(MINI_IDX, n_threads=8)
    for d in sorted(CHEM_DIR.iterdir()):
        if not d.is_dir():
            continue
        truth = json.loads((d / "truth.json").read_text())
        fqs = sorted([str(p) for p in d.glob("R*.fastq")])
        spec = v.detect_chemistry(fqs)
        assert spec.cb_len == truth["cb_len"], f"{d.name}: cb_len {spec.cb_len} != {truth['cb_len']}"
        assert spec.umi_len == truth["umi_len"], f"{d.name}: umi_len {spec.umi_len} != {truth['umi_len']}"
        if truth.get("cb_stream") is not None:
            assert spec.cb_stream == truth["cb_stream"], f"{d.name}: stream mismatch"
        assert spec.concatemer == truth.get("concatemer", 1), f"{d.name}: concatemer mismatch"

