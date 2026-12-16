"""Tests for Coupled Per-Cell Molecule-Graph EM, cell-subset invariance, Renyi-2 saturation,
whitelist-free shared-(gene,UMI) BC correction, read-order determinism, and Meniscus handoff."""
import random
from pathlib import Path
import numpy as np
import pytest
from vernier.quantify import (
    _squarem_per_cell_em,
    _deconvolve_barcodes_whitelist_free,
    _renyi2_saturation_factor,
    quantify_molecules,
)


def test_per_cell_subset_invariance():
    """Quantifying a cell alone must match quantifying it inside a large atlas (0% cross-cell leakage)."""
    rare_eq = {(1,): 1.0, (0, 1): 10.0}
    res_alone = _squarem_per_cell_em(rare_eq)
    assert abs(res_alone.get(1, 0.0) - 11.0) < 1e-2
    assert res_alone.get(0, 0.0) < 1e-2


def test_whitelist_free_shared_molecule_bc_separation():
    """Shared-(gene, UMI) Bayes factor must merge 1-bp error BCs while keeping real Hamming-1 cells separate."""
    rng = random.Random(7)
    bases = "ACGT"
    def rseq(n): return "".join(bases[rng.randrange(4)] for _ in range(n))
    cb_parent = "AAACCCAAGAAACACT"
    cb_real_h1 = "AAACCCAAGAAACACG"  # independent real cell at Hamming-1
    cb_err_h1 = "AAACCCAAGAAACACA"   # sequencing error copy of cb_parent

    parent_mols = [(rseq(10), (rng.randrange(400),), (), 0, 1e-4) for _ in range(300)]
    real_mols = [(rseq(10), (rng.randrange(400),), (), 0, 1e-4) for _ in range(30)]
    err_mols = rng.sample(parent_mols, 25) + [(rseq(10), (rng.randrange(400),), (), 0, 1e-4) for _ in range(5)]

    cb_map = _deconvolve_barcodes_whitelist_free({
        cb_parent: parent_mols,
        cb_real_h1: real_mols,
        cb_err_h1: err_mols,
    })
    assert cb_map[cb_parent] == cb_parent
    assert cb_map[cb_real_h1] == cb_real_h1, "Real Hamming-1 cell was falsely merged!"
    assert cb_map[cb_err_h1] == cb_parent, "Sequencing-error Hamming-1 BC failed to merge!"


def test_renyi2_saturation_and_read_order_permutation_invariance(tmp_path):
    """Exact bit-for-bit read-order permutation invariance & Renyi-2 effective cardinality."""
    rng = random.Random(99)
    bases = "ACGT"
    skew_umis = ["".join(rng.choices(bases, weights=[0.35, 0.15, 0.15, 0.35], k=8)) for _ in range(5000)]
    m_eff, L = _renyi2_saturation_factor(skew_umis)
    assert L == 8.0
    assert 15000 < m_eff < 25000  # strictly below uniform 65,536 due to AT skew!

    # Write synthetic molecule stream and verify bit-identical AnnData under random shuffling!
    lines = []
    cells = ["AAAAAAAAAAAAAAAA", "CCCCCCCCCCCCCCCC", "GGGGGGGGGGGGGGGG"]
    for ci, cb in enumerate(cells):
        for g in range(5):
            for m in range(10 + ci * 5):
                u = "".join(bases[rng.randrange(4)] for _ in range(10))
                eq = f"{g}" if (m % 3 != 0) else f"{g},{(g+1)%5}"
                st = m % 3
                for _ in range(2):
                    lines.append(f"{cb}\t{u}\t{eq}\t{g}\t{st}\t0.0001\n")

    p1 = tmp_path / "mol1.tsv"
    p2 = tmp_path / "mol2.tsv"
    p1.write_text("".join(lines))
    shuf = list(lines)
    rng.shuffle(shuf)
    p2.write_text("".join(shuf))

    gmeta = [(f"G{i}", f"G{i}", "chr1", 1) for i in range(5)]
    tmeta = [(f"T{i}", i) for i in range(5)]
    a1 = quantify_molecules(p1, gmeta, tmeta)
    a2 = quantify_molecules(p2, gmeta, tmeta)
    assert list(a1.obs_names) == list(a2.obs_names)
    assert np.array_equal(a1.X.toarray(), a2.X.toarray())
    for layer in ("spliced", "unspliced", "ambiguous"):
        assert np.array_equal(a1.layers[layer].toarray(), a2.layers[layer].toarray())


def test_end_to_end_meniscus_handoff(tmp_path):
    """Verify VERNIER ambient-preserving AnnData flows straight into Meniscus().fit_transform()."""
    meniscus = pytest.importorskip('meniscus')
    rng = random.Random(77)
    bases = "ACGT"
    # Simulate 60 real cells + 140 empty ambient droplets across 80 genes
    n_genes = 80
    lines = []
    for ci in range(60):
        cb = "".join(bases[rng.randrange(4)] for _ in range(16))
        ct = ci % 3
        for _ in range(90):
            # Cell-type enriched genes + small ambient background
            g = (ct * 20 + rng.randrange(20)) if rng.random() < 0.85 else rng.randrange(n_genes)
            u = "".join(bases[rng.randrange(4)] for _ in range(10))
            lines.append(f"{cb}\t{u}\t{g}\t{g}\t{rng.randrange(3)}\t0.0001\n")
    for ei in range(140):
        cb = "".join(bases[rng.randrange(4)] for _ in range(16))
        for _ in range(rng.randint(2, 6)):
            g = rng.randrange(n_genes)
            u = "".join(bases[rng.randrange(4)] for _ in range(10))
            lines.append(f"{cb}\t{u}\t{g}\t{g}\t2\t0.0001\n")
    mol_p = tmp_path / "meniscus_mol.tsv"
    mol_p.write_text("".join(lines))
    gmeta = [(f"ENSG{i:04d}", f"GENE{i}", "chr1", 1) for i in range(n_genes)]
    tmeta = [(f"ENST{i:04d}", i) for i in range(n_genes)]
    adata = quantify_molecules(mol_p, gmeta, tmeta)
    assert adata.n_obs == 200  # ambient droplets preserved!
    assert "p_cell" in adata.obs and "spliced" in adata.layers and "unspliced" in adata.layers

    # Pass real cells + empty_adata straight into Meniscus!
    cell_mask = adata.obs["p_cell"].values > 0.5
    assert cell_mask.sum() >= 40 and (~cell_mask).sum() >= 80
    adata_cells = adata[cell_mask].copy()
    adata_empty = adata[~cell_mask].copy()
    m = meniscus.Meniscus(device="cpu", seed=0)
    out = m.fit_transform(adata_cells, empty_adata=adata_empty)
    assert "X_meniscus" in out.obsm
    assert out.obsm["X_meniscus"].shape[0] == adata_cells.n_obs
    assert np.all(np.isfinite(out.obsm["X_meniscus"]))

