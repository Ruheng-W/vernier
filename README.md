# VERNIER (`vernier-sc`)


https://github.com/user-attachments/assets/ef5f24b3-3446-48e9-96f6-bd140c9bcd3f

**Universal zero-tuning-knob single-cell read mapper and quantifier** — unifying blind sequencing-chemistry auto-detection, compact whole-genome splice-aware short- and long-read alignment, native C++20/OpenMP whitelist-free barcode deconvolution and coupled per-cell EM quantification, and direct ambient-preserving handoff into [`Meniscus`](https://github.com/openevidence/meniscus).

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/vernier/blob/main/paper/VERNIER.pdf)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](pyproject.toml)

---

## Why VERNIER?

1. **Zero-flag blind chemistry detection (solves the SRA metadata wall):** Existing single-cell pipelines require exact barcode/UMI coordinates, whitelists, and strandness flags (`--soloCBstart`, `-x 10xv3`, etc.) that break silently on unlabeled or swapped public FASTQs. VERNIER automatically infers barcode spans, UMI spans, read-stream orientation (including R1/R2 swaps and untrimmed 150×150 R1 reads), phasing stagger (`inDrop`), combinatorial split-pool linkers (`Parse`/`SPLiT-seq`), plate-based paired-end layouts (`Smart-seq2`), and bidirectional long-read adapters/concatemers (`ONT`/`PacBio Kinnex`) directly from raw FASTQs via PCR-error-proof **Cross-Locus Pairwise Agreement** $A^{\neq}_W(t)$ and splice-motif strand inference — **15/15 (100%) exact layout recovery** across 11 synthetic and 4 real public scRNA-seq chemistries (including SHA-256 verified sealed 10x 5' PBMC and ENA Drop-seq).
2. **One unified whole-genome splice-aware engine for both short and long reads (`50 bp` to `15 kb`):** `STARsolo` delivers base-level short-read splice fidelity at **33.6–35.0 GB RAM** and **21-minute GRCh38 indexing** (and fails on noisy ONT long reads); `kallisto|bustools` and `piscem|alevin-fry` are fast and low-RAM via transcriptome pseudoalignment, but discard base-level splice junctions, novel exons, allelic SNVs/indels, and noisy long reads; `minimap2` excels on long reads at **16–19 GB RAM**, but drops short spliced overhangs. VERNIER builds a **2.77 GB on-disk** (`5.98 GB` peak build `VmHWM`, `4.02 GB` full-checksum `mmap` load `VmHWM`, `4.99 GB` PBMC peak `VmHWM` — **6.7× lower RAM than `STARsolo`**, **2.8× lower than `minimap2`**) 100%-load bucketed CSR 8-bit-fingerprint open-syncmer index of full 3.1 Gbp human GRCh38 + GENCODE v46 in **39.1 s subprocess wall** (`35.6 s` internal index build; **31.9× faster than `STAR`**), with automatic 64-bit coordinate support for genomes `> 4.29 Gbp` and a 64-bit integrity checksum verified on every `mmap` load.
3. **Native C++20/OpenMP quantification, layer conservation, and direct `Meniscus` handoff:** Resolves substitution and 1-bp indel barcode errors without a required whitelist via a shared-`(gene, UMI)` log-Bayes factor; performs $O(U \cdot L_{\text{UMI}})$ wildcard directional UMI deduplication strictly within gene-overlap connected components; runs monotone SQUAREM pure per-cell EM with algebraic splice-layer conservation (`spliced + unspliced + ambiguous == X` to float32 rounding, `~1e-7` relative / `3.1e-5` max absolute on PBMC); guarantees bit-exact read-order permutation invariance (order-free min-hash pilot + untrimmed Gumbel null) and thread-count invariance; and emits unfiltered ambient-preserving `AnnData` directly into `Meniscus().fit_transform(adata)`.

---

## Quickstart

### Installation

```bash
pip install vernier-sc
# Optional extras:
pip install "vernier-sc[meniscus]"   # direct Meniscus preprocessing handoff
pip install "vernier-sc[gpu]"        # optional PyTorch CUDA lookup accelerator
```

*Prebuilt ABI-independent (`py3-none-*`, Python 3.10–3.14+) C++20 native wheels are published for Linux (`x86_64`, `aarch64`, `manylinux_2_28` with multi-core OpenMP) and macOS (`arm64`, `x86_64`, portable single-threaded) — no local C++ compiler required. Installing from source sdist compiles cleanly with any C++20 compiler and `zlib` headers.*

### Python API (Raw FASTQs → `VERNIER` → `Meniscus`)

```python
from vernier import Vernier
import meniscus

# 1. Build (39.1 s wall / 35.6 s build, 5.98 GB peak RAM on 3.1 Gbp GRCh38) or load (mmap) a whole-genome index
v = Vernier.from_reference("genome.fa", "genes.gtf", n_threads=32, save_index_path="grch38.vidx")
# v = Vernier.load_index("grch38.vidx", n_threads=32)

# 2. Zero-flag blind chemistry detection + native C++20 splice-aware mapping & quantification
#    (Multi-lane paired runs: pass ([lane1_R1, lane2_R1], [lane1_R2, lane2_R2]))
adata_raw = v.map_and_quantify(["sample_R1.fastq.gz", "sample_R2.fastq.gz"])

# Output count matrices (exact algebraic conservation: X == spliced + unspliced + ambiguous):
#   - adata_raw.X                                              -> total gene UMIs (exonic + intronic, STARsolo GeneFull-equivalent)
#   - adata_raw.layers["spliced"] + adata_raw.layers["ambiguous"] -> exonic gene UMIs (STARsolo Gene-equivalent)
#   - adata_raw.layers["unspliced"]                            -> intronic / nascent pre-mRNA UMIs

# 3. Direct ambient-preserving handoff into Meniscus
adata_clean = meniscus.Meniscus().fit_transform(adata_raw)
```

### Command-Line Interface

```bash
vernier index --fasta genome.fa --gtf genes.gtf -o grch38.vidx --threads 32
vernier detect-chemistry --index grch38.vidx sample_R1.fastq.gz sample_R2.fastq.gz
vernier map --index grch38.vidx -o counts.h5ad --threads 32 sample_R1.fastq.gz sample_R2.fastq.gz
# Multi-lane paired-end run (no manual concatenation required):
vernier map --index grch38.vidx -o counts.h5ad --threads 32 --r1 L1_R1.fastq.gz L2_R1.fastq.gz --r2 L1_R2.fastq.gz L2_R2.fastq.gz
```

---

## Benchmarks (Verified in [`benchmarks/numbers.json`](benchmarks/numbers.json))

All peak memory (`VmHWM`) values are measured in clean subprocesses on the same 32-thread hardware. For GRCh38 indexing, subprocess wall times are reported for every tool (`VERNIER`: `39.1 s` wall / `35.6 s` internal build); for 2M PBMC, `VERNIER`'s `20.15 s` covers `load_index` + blind chemistry + alignment + native quantification through `AnnData` construction in-process (prior to `.h5ad` serialization), while incumbents are timed end-to-end as CLI subprocesses.

### 1. Full 3.1 Gbp Human GRCh38 + GENCODE v46 Indexing & Real-Data Scaling

![Full GRCh38 index scaling, short/long splice fidelity, and real ONT direct-RNA performance](figures/fig1_unified_splice_and_ram.png)

| Tool | Scope | GRCh38 Build Wall | Peak Build `VmHWM` | Index Disk | 2M PBMC End-to-End (32T) | PBMC Peak `VmHWM` | Flags / Whitelist |
|---|---|---:|---:|---:|---:|---:|---|
| **`VERNIER v0.2.0`** | **Whole genome + splice (short & long)** | **39.1 s** (`35.6 s` build) | **5.98 GB** | **2.77 GB** | **20.15 s** (`13.9 s` map + `3.9 s` quant) | **4.99 GB** | **0 / None** |
| `STARsolo (EM)` 2.7.10b | Whole genome + splice (short) | 1,247.9 s | 34.97 GB | 27.79 GB | 13.87 s | 33.64 GB | 8 / Required |
| `minimap2` 2.31 (`splice`) | Whole genome + splice (long) | 82.5 s | 19.10 GB | 11.01 GB | — | — | Long-read only |
| `kallisto\|bustools` 0.52 | Transcriptome only (unspliced) | 153.2 s | 4.12 GB | 0.40 GB | 22.05 s | 4.01 GB | 4 / Required |
| `piscem\|alevin-fry` 0.19 | Transcriptome only (unspliced) | 9.2 s | 3.62 GB | 0.21 GB | 3.32 s | 1.40 GB | 5 / Required |

*On 15,000 real Oxford Nanopore H9 direct-RNA long reads (`ERR12185721`, full GRCh38, 32 threads): `VERNIER v0.2.0` runs in **5.92 s** subprocess end-to-end (`2.30 s` alignment) at **5.78 GB** peak `VmHWM` — **4.2× faster** and **2.8× lower RAM** than `minimap2` (**24.81 s**, **16.28 GB**), with **98.89%** mapped (vs `98.85%`), **97.16%** splice-junction concordance, and **0** CIGAR query-length inconsistencies.*

### 2. Blind Chemistry Auto-Detection, Quantification Ablations & Unified Ground-Truth Accuracy

![Blind chemistry detection, coupled EM ablations, variants, and decoy calibration](figures/fig2_blind_chemistry_and_quantification.png)

- **Blind Zero-Flag Chemistry Recovery:** **15 / 15 (100%)** exact recovery across 11 synthetic benchmark chemistries (`10x 3' v2`, `10x 3' v3`, `10x 5'`, `R1/R2-swapped 10x v3`, `10x v3 shallow 1.1 reads/UMI`, `Drop-seq`, `Parse 3-part combinatorial`, `staggered inDrop`, `Smart-seq2`, `4× PacBio Kinnex concatemers`, `noisy 8%-indel ONT 10x`) and 4 real public scRNA-seq datasets (`10x PBMC 1k v3`, `10x PBMC 1k v2`, SHA-256 verified sealed `10x PBMC 1k 5'` with reverse strand `-1`, and `ENA Drop-seq SRR1873277`). Untrimmed `150×150` R1 reads and mixed-orientation long reads are additionally covered in the regression test suite.
- **Unified Short + Long Splice & Microexon Benchmarks (20% of GTF junctions held out as novel):**
  - Short-read annotated splice: **97.8% precision / 85.5% F1** (vs `STAR` `84.1%`, `minimap2 splice:sr` `19.3%`); held-out novel splice: **97.2% precision / 68.2% F1** (+9.5 pp over `STAR`'s `58.7%`); novel microexons: **98.1% F1** (+22.9 pp over `STAR`'s `75.2%`); 8-bp overhang recall: **88.7%** (+31.8 pp over `STAR`'s `57.0%`, while `STAR` leads at 4, 6, 12, and 16 bp by up to 3.5 pp). Unspliced intronic false-junction rate is **4.37%** (vs `STAR 0.0%`).
  - Long-read splice F1: HiFi 0.3% **96.4%**, ONT 4% **97.8%**, ONT 10% (60% indels) **95.5%** (vs `STARlong` `94.1% / 1.3% / 0.0%`; within 1.0–2.6 pp of `minimap2`'s `99.0% / 98.8% / 97.5%`).
  - Variants & Null Calibration (single unified Altschul–Erickson Eulerian dinucleotide-shuffle null, zero multi-exit repeat vetoes): Het SNV alt balance **50.17%**, exact `3D` deletion CIGAR **98.31%**, **0 / 900 (0.00%)** non-repeat decoy false positives (shuffled, reversed, random `L = 50–1,500 bp`), and **12 / 1,100 (1.09%)** overall decoy hits — all 12 being synthetic telomeric `(TTAGGG)_n` and simple microsatellite repeats matching real human genomic repeats while preserving genuine coding trinucleotide repeats (e.g. *HTT* `(CAG)_n`). **0** CIGAR inconsistencies across all short and long reads.

### 3. Real 10x Human PBMC 1k v3 (`2M` Pairs, Full GRCh38) → `Meniscus`

![Real PBMC 1k v3 concordance against STARsolo EM, runtime/RAM frontier, Meniscus UMAP, and splice layers](figures/fig3_real_pbmc_and_meniscus_handoff.png)

- **Concordance vs `STARsolo (Gene EM + 3M whitelist)` across 1,200 shared cells (zero flags, zero whitelist; comparing VERNIER exonic `layers["spliced"] + layers["ambiguous"]` against `STARsolo Gene EM`, while default `adata.X` adds intronic `layers["unspliced"]` matching `STARsolo GeneFull`):** per-cell UMI Pearson **`r = 0.9998`** (`939,368` vs `922,059` UMIs, +1.9%), median per-cell log1p Pearson **`r = 0.9702`**, pseudobulk log1p Pearson **`r = 0.9760`** (`0.9579` two-sided across all expressed genes), Spearman **`0.9426`**.
- **High-Copy Paralog / Retro-Pseudogene Whole-Run Totals (`VERNIER v0.2.0` vs `STARsolo EM`):** `RPL21`: `2,985` vs `3,566` (`RPL21P16`: `125` vs `104`); `RPL9`: `2,422` vs `2,924` (`RPL9P7`: `271` vs `72`); `RPS2`: `4,109` vs `4,848` (`RPS2P5`: `801` vs `50`); `RPS27`: `4,979` vs `5,128` (`RPS27P4`: `256` vs `41`).
- **Direct `Meniscus` Handoff:** All **1,214** called PBMCs + **93,848** unfiltered ambient droplets (`95,062` raw droplets total) flow straight into `Meniscus` (`1.23 s`), resolving T cells, NK/cytotoxic T, B cells, plasma cells, CD14/CD16 monocytes, dendritic cells, and platelets with zero subsampling.
- **Determinism & Layer Conservation:** Verified independently to be bit-exact (`max |X1 - X2| = 0.0`) across thread counts (`1 / 5 / 8 / 16` threads) and full-file random read-order shuffles up to 400,000 PBMC pairs on full GRCh38, with float32 splice-layer conservation `max |spliced + unspliced + ambiguous - X| = 3.1e-5` (`~1e-7` relative).

---

## `v0.1.0 → v0.2.0` Release Comparison & Disclosed Tradeoffs

| Metric | `v0.1.0` | `v0.2.0` | Cause / Notes |
|---|---:|---:|---|
| 2M PBMC end-to-end (32T) | `309.7 s` | **`20.15 s`** | Native C++20/OpenMP quantification + `mmap` + async I/O (`15.4×` faster) |
| GRCh38 peak build `VmHWM` | `28.06 GB` | **`5.98 GB`** | Streaming 16-shard builder (`4.7×` lower RAM) |
| 2M PBMC peak `VmHWM` | `6.74 GB` | **`4.99 GB`** | Zero-copy `mmap` + in-memory native quantification |
| Real ONT end-to-end / `VmHWM` | `26.0 s / 6.19 GB` | **`5.92 s / 5.78 GB`** | `4.2×` faster and `2.8×` lower RAM than `minimap2` |
| `RPL21` / `RPL21P16` UMIs | `747 / 1,850` | **`2,985 / 125`** | Multi-exon-first posting priority (`STARsolo EM: 3,566 / 104`) |
| `RPS2P5` / `RPS27P4` UMIs | `553 / 132` | `801 / 256` | Remaining retro-pseudogene leakage under compact L2 cap (`STARsolo EM: 50 / 41`) |
| PBMC median per-cell / all-gene `r` | `0.9639 / 0.9665` | `0.9702 / 0.9579` | Higher per-cell concordance; slight all-gene shift (+1.9% total UMIs) |
| Splice-layer conservation error | `9.8e-4` | **`3.1e-5`** | Shared converged E-step projection (float32 machine rounding) |
| Read-order invariance (>1k reads) | ~2% pilot drift | **`0.0` bit-exact** | Order-free min-hash pilot + untrimmed Gumbel null |
| Decoys mapped (total / non-repeat) | `0 / 0` | `12 / 0` (of `1,100 / 900`) | **Honest removal of ad-hoc `rev`/`cyc(3)` veto ladder** (all 12 are real telomere/microsatellite repeats) |
| Unspliced false junctions | `2.21%` | `4.37%` | Single unified alignment law + `PWM >= 0` overhang scan (`STAR: 0.0%`) |
| Novel splice F1 / 12–16 bp overhangs | `69.6% / 94.3–95.9%` | `68.2% / 93.5–95.0%` | Compact L2 cap (`cnt <= 128` vs `2048`) keeping build `<= 6 GB` |
| Genome size limit & index integrity | `<= 4.1 Gbp`, no checksum | **`> 4.29 Gbp` (64-bit) + 64-bit checksum** | Rejects 100% of single-bit `.vidx` flips & truncated `.gz`/R1-R2 desync |

---


### `v0.2.2` Hardening & Precompiled Wheel Updates
- **Compiler-free `py3-none-*` wheels (`cibuildwheel`):** Bundles compiled C++20 shared libraries (`libvernier.so` with multi-core OpenMP on Linux `x86_64`/`aarch64`; portable single-threaded `libvernier.dylib` on macOS `arm64`/`x86_64`) in ABI-independent `py3-none-*` wheels supporting Python `3.10` through `3.14+` with zero local C++ compiler required.
- **Noisy / unmappable read throughput:** Exact mathematical null-gate short-circuit (`r.score < thr` before per-read Eulerian shuffling), 2-row L1-stack banded extension, single-binary-search splice range queries, Karlin–Altschul `log2(G)` annotation skip, and scale-invariant anchored-exon gating (`>= k + 2` aligned bases or `>= 3` blocks) before 70–80 kb de-novo scans — cutting 6.98M-read mouse Drop-seq (`SRR10480062`, 16.4% mapped, 16 threads) from `530.8 s` to `~81 s`.
- **Unbarcoded long-read TSO protection:** Long-read barcoded cassette inference requires adapter-to-poly-T spacer yield `>= 35%` and concentrated cassette length `IQR <= 6 bp`, classifying unbarcoded ONT Smart-seq2 (`SRR37405342`) cleanly as `long_read_no_cb` (`1` sample, `0` fake barcodes).
- **Information-theoretic `'N'` handling & corrupt UMI rejection:** Treats ambiguous `'N'` bases as a uniform 2-bit prior in chemistry entropy and `0.25` background in cross-locus agreement (preserving UMI layout under arbitrary all-`N` lengths, partial `'N'` fractions, or single failed cycles), and rejects paired or anchored long reads carrying any `'N'` in the UMI or mean per-base Phred error `>= 0.35` (rejecting 100% of all-`N` and `Q = 2` corrupt UMIs while preserving real Nanopore `Q = 7–15` UMIs).
---

## Principal Architectural & Algorithmic Constants and Honest Limitations

VERNIER exposes **zero dataset-specific user tuning knobs**: base/indel log-odds substitution scores, splice-site PWMs, intron-length log-densities, protocol strandness, and the Eulerian shuffle null distribution are calibrated automatically from the reference GTF and the input reads themselves. Fixed architectural and algorithmic constants remain in `src/`; the principal ones are:

| Subsystem | Principal Fixed Constants | Scope / Rationale |
|---|---|---|
| **Index layout** | $k = \text{clamp}(\lceil\log_4 G\rceil, 12, 20)$, $s = \lceil k/2\rceil$, $t = \lfloor(k-s)/2\rfloor$, `B_CACHE = 16`, postings cap `128`, L2 pair span `8–48 bp` (cap `48`, heavy range `17–128`), `64 kb` gene bins, `16` build shards | Derived from genome length $G$ and 64-byte cache-line width (`16 × 4 B`); postings cap bounds repeat memory while prioritizing multi-exon genes |
| **Chaining & alignment** | Chaining penalties (`0.12, 0.65, 0.04, 2.0, 0.06, 2.5, 0.8`), `|dd| <= 35`, `gap_q > 4000`, `max_intron = max(500 kb, 3*p99)`, lookback `128`; splice PWM weight `0.55`, intron offset `-3.0`, soft-clip `0.35/bp`, `gap_ext = -1.1`, multi-exon chain bonus `0.25`, chain cuts `0.78 / 0.62`, max `16` chains / `8` refined, junction bonus `4.5 * min(2, n_junc)`, `mm_window = 0.8 * (match - mismatch)`, band `14–160`, X-drop `25 / 20`, 8-mer bridge (`180 / 70 kb`, scores `22 / 14`), overhang `<= 45 bp` / homopolymer `0.75` / `80 kb` scan (`PWM >= 0`, anchored exon `>= k + 2` or `>= 3` blocks), microexon `6–26 bp`, gene overlap `in_ov <= 10`, `ex_ov >= 15`, `±3 bp` | Applied uniformly across all read lengths (`50 bp–15 kb`) under one single alignment equation |
| **Null & pilot calibration** | Min-hash pilot (`1,000` paired / `400` long; `300` error / `250` shuffle reads), `score >= 35`, error clamps (`sub [0.002,0.06]`, `ind [0.0002,0.04]`), strand `>= 0.80` (`>= 20` votes), Gumbel $\alpha = 10^{-3}$ (`6.907`), Karlin–Altschul slope `1.0` + `10.0` bit margin, per-read Eulerian check at $H_2 < 2.8$ or `score < thr + 20` (`+12.0` bit margin) | Single unified Altschul–Erickson Eulerian dinucleotide-shuffle null; zero multi-exit repeat vetoes |
| **Chemistry & quantification** | Chemistry entropy `1.2 / 1.35`, coverage `0.92`, agreement `0.35–0.60`, adaptive pilot `16k -> 64k -> 160k` (`< 120` pairs), long-read cassette yield `>= 0.35` / `IQR <= 6 bp`, UMI mean Phred error `< 0.35`, `CB <= 1 N`, UMI span `4–24 bp`; BC parent `>= 10` reads / `20×` prior / LBF (`-4, -15, 1.5, 500`); EM `tol = 1e-3` (`max_iter = 200`); Rényi-2 trigger `> 1% M_eff`; 2-component GMM (`30` iters, `20th/98th` quantiles, `pi=0.05`, sd floors `0.25/0.15`) | Standard information-theoretic & convergence tolerances |

### Honest Limitations
1. **End-to-end short-read throughput vs incumbents:** At `20.15 s` on 2M PBMC pairs (`32` threads), VERNIER is faster than `kallisto|bustools` (`22.05 s`) and within `1.45×` of `STARsolo` (`13.87 s`) at `6.7×` lower RAM, while transcriptome-only `piscem|alevin-fry` remains `6.1×` faster (`3.32 s`) when base-level splice junctions, novel exons, and long reads are not needed.
2. **Retro-pseudogene leakage & unspliced false junctions:** Multi-exon-first posting priority resolved `RPL21`/`RPL21P16` cleanly (`2,985 / 125`), while ultra-high-copy families (`RPS2P5: 801`, `RPS27P4: 256`) still show partial leakage; on simulated unspliced intronic reads, VERNIER emits `4.37%` false junctions (`STAR: 0.0%`).
3. **Unanchored long reads & corrupt UMIs:** Unanchored long reads (lacking any detected adapter) are assigned to `UNANCHORED` with empty UMI `""`; paired R1 reads truncated before `umi_span` and anchored/paired reads whose UMI contains `'N'` or mean per-base Phred error `>= 0.35` are cleanly rejected.
4. **GPU scope:** `VernierGPUAccelerator` currently accelerates isolated batch open-syncmer lookup on 32-bit (`<= 4.29 Gbp`) indexes (`bit_exact_parity = True`) and is not yet wired into full chaining/alignment; on 156 Mbp `human_mini`, H100 lookup runs at `0.87×` of 32-core CPU (`30.1 M` vs `34.6 M` lookups/s).
5. **macOS threading & ultra-large genomes (`> 30 Gbp`):** Prebuilt macOS wheels compile cleanly with Apple Clang in portable single-threaded mode (zero external `libomp` dependency); multi-core OpenMP is enabled on Linux wheels and source builds with OpenMP-capable compilers. 64-bit coordinates support genomes `> 4.29 Gbp`, while 32-bit CSR posting offsets cap total stored postings at $2^{32}$ (~30 Gbp).

---

## Citation & License

MIT License — `Copyright (c) 2026 Alexander Tarashansky, OpenEvidence`. See [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff).
