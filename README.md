# VERNIER (`vernier-sc`)


https://github.com/user-attachments/assets/ef5f24b3-3446-48e9-96f6-bd140c9bcd3f

**Universal zero-tuning-knob single-cell read mapper and quantifier** — unifying blind sequencing-chemistry auto-detection, compact whole-genome splice-aware short- and long-read alignment, native C++20/OpenMP whitelist-free barcode deconvolution and coupled per-cell EM quantification, and direct ambient-preserving handoff into [`Meniscus`](https://github.com/openevidence/meniscus).

[![Paper PDF](https://img.shields.io/badge/Paper-PDF-b31b1b.svg)](https://github.com/openevidence/vernier/blob/main/paper/VERNIER.pdf)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](pyproject.toml)

---

## Why VERNIER?

1. **Zero-flag blind chemistry detection (solves the SRA metadata wall):** Existing single-cell pipelines require exact barcode/UMI coordinates, whitelists, and strandness flags (`--soloCBstart`, `-x 10xv3`, etc.) that break silently on unlabeled or swapped public FASTQs. VERNIER automatically infers barcode spans, UMI spans, read-stream orientation (including R1/R2 swaps and untrimmed 150×150 R1 reads), phasing stagger (`inDrop`), combinatorial split-pool linkers (`Parse`/`SPLiT-seq`), plate-based paired-end layouts (`Smart-seq2`), and bidirectional long-read adapters/concatemers (`ONT`/`PacBio Kinnex`) directly from raw FASTQs via PCR-error-proof **Cross-Locus Pairwise Agreement** $A^{\neq}_W(t)$ and splice-motif strand inference — **15/15 (100%) exact layout recovery** across 11 synthetic and 4 real public scRNA-seq chemistries (including SHA-256 verified sealed 10x 5' PBMC and ENA Drop-seq).
2. **One unified whole-genome splice-aware engine for both short and long reads (`50 bp` to `15 kb`):** `STARsolo` delivers base-level short-read splice fidelity at **33.6–35.0 GB RAM** and **21-minute GRCh38 indexing** (and fails on noisy ONT long reads); `kallisto|bustools` and `piscem|alevin-fry` are fast and low-RAM via transcriptome pseudoalignment, but discard base-level splice junctions, novel exons, allelic SNVs/indels, and noisy long reads; `minimap2` excels on long reads at **16–19 GB RAM**, but drops short spliced overhangs. VERNIER builds a **2.96 GB on-disk** (`5.98 GB` peak build `VmHWM`, `4.02 GB` full-checksum `mmap` load `VmHWM`, `6.69 GB` PBMC peak `VmHWM` — **5.0× lower RAM than `STARsolo`**, **2.8× lower than `minimap2`**) 100%-load bucketed CSR 8-bit-fingerprint open-syncmer index of full 3.1 Gbp human GRCh38 + GENCODE v46 in **39.9 s subprocess wall** (`38.7 s` internal index build; **31.3× faster than `STAR`**), with automatic 64-bit coordinate support for genomes `> 4.29 Gbp` and a 64-bit integrity checksum verified on every `mmap` load.
3. **Native C++20/OpenMP quantification, layer conservation, and direct `Meniscus` handoff:** Resolves substitution and 1-bp indel barcode errors without a required whitelist via a shared-`(gene, UMI)` log-Bayes factor; performs $O(U \cdot L_{\text{UMI}})$ wildcard directional UMI deduplication strictly within gene-overlap connected components; runs monotone SQUAREM pure per-cell EM with algebraic splice-layer conservation (`spliced + unspliced + ambiguous == X` to float32 rounding, `1.65e-9` max absolute on PBMC 2M); guarantees bit-exact read-order permutation invariance (order-free min-hash pilot + exponential-tail null calibration) and thread-count invariance; and emits unfiltered ambient-preserving `AnnData` directly into `Meniscus().fit_transform(adata)`.

---


### What's New in `v0.4.0` (Canonical Splice Density, Kraft-Valid MDL Null Gate & Cavity UMI Inversion)

1. **Starvation-Free Seeding, Fast Word-Packed `get_kmer`, Per-Gene Splice Compatibility & Alignment-Likelihood EM:**
   - **Dedicated junction-syncmer & L2 anchor budgets + zero dead probes on `VER4`:** Emits annotated exon-exon junction syncmers before high-copy (`17–128`) genomic postings under a dedicated budget (independent of `512` / `8L` genomic anchors), gates legacy dense exon k-mer probing on `VER3` only (since `VER4` stores open syncmers exclusively), replaces the `k`-iteration `get_kmer` loop with 1–2 `uint64_t` bit-pair-reversed loads (bit-identical across `k = 1..31`), and breaks exact-score primary alignment ties lexicographically by contig name (`2,495 / 2,506` exact locus and `2,504 / 2,506` exact gene-set match under reversed-contig `human_mini` FASTA). Fully backward-compatible with existing `VER4` indexes (`0` disk bloat).
   - **Per-gene splice masks & `2^(S_g - S_max)` likelihood weights (`PackedRec` stays 32 bytes):** Tracks a 3-bit `(spliced, unspliced, ambiguous)` mask and quantized relative alignment likelihood weight per gene inside multi-gene equivalence classes while keeping strict pure per-cell SQUAREM EM (zero cross-cell leakage). Drops false spliced-layer UMIs on intronless ribosomal retro-pseudogenes on PBMC 2M from `482.5 / 189.3 / 14.7 / 338.1` (`RPL21P16 / RPL9P7 / RPS2P5 / RPS27P4`, `v0.3.1` baseline) to **`1.4 / 0.0 / 1.0 / 0.0`**, with algebraic splice-layer conservation `max |S + U + A - X| = 1.65e-9`.
2. **Per-Base Bayesian Splice Density, Strand-Aware PWMs & Linear-Extension ML Check:**
   - Replaces dyadic bin mass (`intron_logp[lb] - log2(17 * 80000)`) with scan-window-invariant per-base intron-length log-density (`intron_logp[lb] - lb`), evaluates splice PWMs on the protocol-implied strand when known, fixes four missing-argument `score_junction` call sites (annotated/de-novo microexons with incremental intron-span-adjusted log-odds against the spanning-intron insertion alternative, junction snapping, and actual aligned block scores in terminal-block pruning), and compares multi-block alignments containing unannotated junctions against linear X-drop extension of the best single exon block.
   - Cuts **unspliced intronic false junctions from `2.76% → 0.00%`** (matching `STAR`'s `0.0%`), lifts short-read **annotated splice F1 from `83.54% → 88.33%`** (`99.85%` precision; `+4.24 pp` over `STAR`'s `84.09%`), **held-out novel splice F1 from `58.82% → 75.10%`** (`99.30%` precision; `+16.43 pp` over `STAR`'s `58.67%`), **6-bp / 8-bp overhang recall from `39.76% / 59.60% → 64.47% / 81.68%`**, **ONT 4% F1 `97.95% → 98.39%`**, and **ONT 10% F1 `96.07% → 96.30%`**, while preserving **`96.73%`** novel and **`95.95%`** annotated microexon F1 and **`0`** CIGAR inconsistencies.
3. **Kraft-Valid Universal MDL Null Gate (`Q_mix`):**
   - Replaces multiplicative `h2 / log2(16)` score scaling with an additive, zero-heap-allocation sequential Bayesian mixture over aligned query bases (`Q_mix = (1/5)(Q_0 + Q_KT1 + Q_KT2 + Q_KT3 + Q_per)`, combining Krichevsky–Trofimov order 1–3 Markov predictors with a uniform period `1..12` tandem-repeat prior and exact `Beta(0.5, 0.5)`-Binomial substitution error marginal), evaluated identically during pilot calibration and per-read gating.
   - Cuts total adversarial decoy false positives from **`35 / 1,100 (3.18%) → 0 / 1,100 (0.00%)`** (including `0 / 200` low-complexity telomere `(TTAGGG)_n`, microsatellite, and dinucleotide repeats and **`0 / 5,000`** poly-A on both `human_mini` and full GRCh38) while preserving flanked *HTT* `(CAG)_n` coding repeats and recovering `+5,250` mapped reads on PBMC 2M (`1,918,551 → 1,923,801`).
4. **Top-Down Acyclic Cavity Inversion for Directional Edit-1 UMI Saturation:**
   - Because directional star-collapse obeys `r(c) = max(2, 2c - 1) > c` strictly, computes exact survival probabilities in one top-down pass from the compound-Poisson slot-count PMF (Panjer recursion over the library's own unsaturated single-molecule PCR count histogram), paired with per-position deduplicated Rényi-2 `M_eff` and the exact anisotropic Hamming-1 neighbor factor `k_nb = sum_j (1 - p_{2,j}) / p_{2,j}`. Uses a 256-point geometric `lambda` grid starting at `<= 0.5 / M_eff` (below `u = 1`) so the correction vanishes smoothly as `u -> 0`, and reports `n_oversaturated_entries` when observed counts reach the top of the saturation search range (either an interior unimodal peak or the upper search bound `e^2.5`).
   - Across 5-seed live end-to-end benchmarks (PCR depth `max(1, Poisson(4))`), cuts mean saturation error on `inDrop` (`L = 6`) from **`-18.89% → +0.37%`** (`N = 200`), **`-35.57% → -1.41%`** (`N = 500`), **`-59.12% → -1.72%`** (`N = 1,500`), and **`-46.67% → +3.56%`** (`N = 500`, 35/15/15/35 AT skew); and on `Drop-seq` (`L = 8`) from **`-16.40% → +0.02%`** (`N = 2,000`), **`-40.38% → -0.65%`** (`N = 8,000`), and **`-40.21% → +0.64%`** (`N = 4,000`, AT skew).

### What's New in `v0.3.0` (Flagship Scale, Canonical Core & Two-Way `seqspec`)

1. **Bounded-RAM External-Spill Quantification (`6.85 GB` Peak RSS at `500M` Records, `100%` Bit-Exact Determinism):**
   - Streams fixed 32-byte `PackedRec` records directly from OpenMP batches into 32 RAII barcode-hash spill shards (`VERNIER_SPILL_RECORDS`, default `4M` mapped reads -> zero disk overhead on small runs, automatic external spill on `50M–2B`-read runs), eliminating the `140 B/read` in-memory retention wall.
   - Compact **2-bit packed `uint64_t` substitution-neighbour probing** (`~24 B/item`) + exact child-filtered parent molecule overlap cuts PBMC 2M quantification from `3.95 s → 1.15 s` (`16.48 s` end-to-end), quantifies **`500M` records** (`300k` barcodes, `104M` nnz) in **`128 s` at `6.85 GB` peak `VmHWM`** (`0` leaked temp files), keeps **`20M` real human PBMC pairs** on full 3.1 Gbp GRCh38 at **`6.96 GB` peak `VmHWM`** (`+0.26 GB` over `2M` pairs), and is verified **bit-exact (`max |X1 - X2| = 0.0`)** across thread counts (`5T` vs `12T`) and read-order shuffles on `400k` real PBMC pairs (`26,454` barcodes).
   - Incremental C++ CSR buffer release (`vernier_free_quant_csr`) + opt-in isoform matrix (`compute_isoforms=False` default; `vernier map --isoforms <out.h5ad>`).
2. **Canonical Bit-Scale Alignment Core (All 4 Heuristic Patterns Removed):**
   - **Annotated Exon-Exon Junction Syncmers (`VER4` zero-copy mmap, backward-compatible with `VER3`):** Compact O(1)-bucketed junction syncmers (filtering `< 3`-base low-complexity syncmers) seed spliced parents directly alongside unbiased score-window candidate enumeration (`ch_window = 0.20 * max_ch_sc`, `max_try = 24`), removing all multi-exon posting/chain biases and maintaining strong PBMC 2M concordance vs `STARsolo EM` (`cell_r = 0.99984`, expressed-genes pseudobulk `r = 0.9547`, STAR-expressed `r = 0.9715`, Spearman `rho = 0.9428`).
   - **Unified GTF-Calibrated Bit-Scale Splice Log-Odds & Pure ML Single-Block Dominance:** Removes the `7/8-bp` overhang mismatch step and `+4.5-bit` post-hoc junction bonus; lifts short-read annotated junction precision to **`99.67%`**, novel junction precision to **`99.49%`**, annotated microexon F1 `94.19% → 95.95%`, and cuts unspliced intronic false junctions `4.37% → 2.76%` (honest tradeoffs disclosed below: annotated splice F1 `85.5% → 83.54%` vs `STAR 84.09%`, novel splice F1 `68.2% → 58.82%` vs `STAR 58.67%`, and 8-bp de-novo overhang recall `88.7% → 59.6%` vs `STAR 57.0%`).
   - **Direct-Counting CIGAR Error Model & Genome Base Composition (`bg_freq[4]`):** Counts matches, mismatches, gap opens, and geometric gap extensions directly from 2-pass pilot alignments (lifting ONT 10%-error junction F1 `95.54% → 96.07%`).
   - **Composition-Adjusted Null Gate (`h2 / log2(16)`) & Single-`alpha` (`1e-3`) Exponential-Tail Calibration:** Bounded below by Karlin–Altschul `log2(G * L) + log2(1/alpha)` with a single Altschul–Erickson Eulerian shuffle, yielding **`0 / 900 (0.00%)`** non-repeat decoy FP, **`0 / 5,000 (0.00%)`** poly-A tail FP on both mini and full GRCh38, and **`35 / 1,100 (3.18%)`** total decoy hits (mainly verbatim human `(TTAGGG)_n` telomere repeats plus 1 microsatellite repeat, without pilot variance blowup).
3. **Real-World Assay, Cell-Calling & Two-Way `seqspec` Upgrades:**
   - **Leave-Half-Out Cross-Locus Agreement Unbiasing:** Fixes short-barcode (`10–14 bp`, e.g., Drop-seq `12+8 bp` `SRR9000480`) segmentation and raises an explicit `ValueError` if barcode detection yields `cb_len == 0`.
   - **Scale-Invariant Zipf-Critical (`-d log10(u) / d log10(r) > 1.0`) Log-Rank Inflection Cell Caller:** Single dimensionless functional `slope * ((y_mid - y_min) / (y_max - y_min))^2` (zero absolute UMI cutoffs, zero fallback ladders; synced across C++ and Python `quantify.py`) separating real cells from empty ambient GEM plateaus and 1-UMI dust (`SRX18945634`: `96,553 → 2,709` called with `1,797/1,797` author recall and `72k+` ambient GEMs preserved; `SRX15182493`: `141,785 → 3,535` vs `3,484` author cells; `PBMC 2M`: `1,228` called).
   - **Barcoded Long Reads & Two-Way `seqspec` YAML:** Calibrates strand on extracted oriented cDNA segments, supports 5' TSO barcoded cassettes (`anchor|terminator`), reports `unanchored_reads` in `uns` instead of injecting an `"UNANCHORED"` cell row, and adds `--seqspec` / `--export-seqspec` (`load_seqspec` / `export_seqspec`, passing `seqspec check 0.4.0` with `0` errors and `seqspec index` cleanly, supporting `primer_id`, swapped streams, and indentless block-sequence YAML under both PyYAML and the built-in zero-dependency fallback).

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

# 1. Build (39.9 s wall / 38.7 s build, 5.98 GB peak RAM on 3.1 Gbp GRCh38) or load (mmap) a whole-genome index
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

All peak memory (`VmHWM`) values are measured in clean subprocesses on the same 32-thread hardware. For GRCh38 indexing, subprocess wall times are reported for every tool (`VERNIER`: `39.9 s` wall / `38.7 s` internal build); for 2M PBMC, `VERNIER`'s `16.48 s` covers `load_index` + blind chemistry + alignment + native quantification through `AnnData` construction in-process (prior to `.h5ad` serialization), while incumbents are timed end-to-end as CLI subprocesses.

### 1. Full 3.1 Gbp Human GRCh38 + GENCODE v46 Indexing & Real-Data Scaling

![Full GRCh38 index scaling, short/long splice fidelity, and real ONT direct-RNA performance](figures/fig1_unified_splice_and_ram.png)

| Tool | Scope | GRCh38 Build Wall | Peak Build `VmHWM` | Index Disk | 2M PBMC End-to-End (32T) | PBMC Peak `VmHWM` | Flags / Whitelist |
|---|---|---:|---:|---:|---:|---:|---|
| **`VERNIER v0.4.0`** | **Whole genome + splice (short & long)** | **39.9 s** (`38.7 s` build, `VER4`) | **5.98 GB** | **2.96 GB** (`VER4`) | **16.94 s** (`14.02 s` map + `0.87 s` quant) | **6.54 GB** (`6.96 GB` @ `20M`, `v0.3.0`) | **0 / None** |
| `STARsolo (EM)` 2.7.10b | Whole genome + splice (short) | 1,247.9 s | 34.97 GB | 27.79 GB | 13.87 s | 33.64 GB | 8 / Required |
| `minimap2` 2.31 (`splice`) | Whole genome + splice (long) | 82.5 s | 19.10 GB | 11.01 GB | — | — | Long-read only |
| `kallisto\|bustools` 0.52 | Transcriptome only (unspliced) | 153.2 s | 4.12 GB | 0.40 GB | 22.05 s | 4.01 GB | 4 / Required |
| `piscem\|alevin-fry` 0.19 | Transcriptome only (unspliced) | 9.2 s | 3.62 GB | 0.21 GB | 3.32 s | 1.40 GB | 5 / Required |

*On real Oxford Nanopore H9 direct-RNA long reads (`ERR12185721`, full GRCh38, 32 threads): on the 15,000-read benchmark subset, `v0.4.0` aligns in **3.11 s** (**99.09%** mapped; `v0.2.0` measured **5.92 s** end-to-end at **5.78 GB** peak `VmHWM`, **4.2× faster** and **2.8× lower RAM** than `minimap2`'s **24.81 s / 16.28 GB**, `98.89%` mapped, `97.16%` junction concordance); on the full **656,225-read** run (`v0.3.0 VER4`), VERNIER aligns in **93.28 s** at **9.63 GB** peak `VmHWM` (`93.09%` mapped, `0` CIGAR inconsistencies).*

### 2. Blind Chemistry Auto-Detection, Quantification Ablations & Unified Ground-Truth Accuracy

![Blind chemistry detection, coupled EM ablations, variants, and decoy calibration](figures/fig2_blind_chemistry_and_quantification.png)

- **Blind Zero-Flag Chemistry Recovery:** **15 / 15 (100%)** exact recovery across 11 synthetic benchmark chemistries (`10x 3' v2`, `10x 3' v3`, `10x 5'`, `R1/R2-swapped 10x v3`, `10x v3 shallow 1.1 reads/UMI`, `Drop-seq`, `Parse 3-part combinatorial`, `staggered inDrop`, `Smart-seq2`, `4× PacBio Kinnex concatemers`, `noisy 8%-indel ONT 10x`) and 4 real public scRNA-seq datasets (`10x PBMC 1k v3`, `10x PBMC 1k v2`, SHA-256 verified sealed `10x PBMC 1k 5'` with reverse strand `-1`, and `ENA Drop-seq SRR1873277`). Untrimmed `150×150` R1 reads and mixed-orientation long reads are additionally covered in the regression test suite.
- **Unified Short + Long Splice & Microexon Benchmarks (`v0.4.0` `VER4`, 20% of GTF junctions held out as novel; full provenance in `benchmarks/numbers.json["v0.4.0"]`):**
  - Short-read annotated splice: **99.85% precision / 88.33% F1** (vs `STAR` `84.09%`, `minimap2 splice:sr` `19.3%`); held-out novel splice: **99.30% precision / 75.10% F1** (vs `STAR` `58.67%`); novel microexons: **96.73% F1** (+21.5 pp over `STAR`'s `75.2%`); annotated microexons: **95.95% F1**; overhang recall: **39.3% / 64.5% / 81.7% / 94.3% / 95.9%** at `4 / 6 / 8 / 12 / 16 bp` (`STAR` `57.0%` at 8 bp). Unspliced intronic false-junction rate is **0.00%** (down from `2.76%` in `v0.3.0`; `STAR 0.0%`).
  - Long-read splice F1: HiFi 0.3% **96.33%** (`98.53%` prec), ONT 4% **98.39%**, ONT 10% (60% indels) **96.30%** (vs `STARlong` `94.1% / 1.3% / 0.0%`; within 0.4–2.7 pp of `minimap2`'s `99.0% / 98.8% / 97.5%`).
  - Variants & Null Calibration (Kraft-valid KT + periodic MDL mixture `Q_mix` + single Altschul–Erickson Eulerian dinucleotide shuffle): Het SNV alt balance **50.17%**, exact `3D` deletion CIGAR **98.31%**, **0 / 1,100 (0.00%)** total decoy FP (`0 / 900` non-repeat, `0 / 200` low-complexity telomere/microsatellite/dinucleotide repeats), and **0 / 5,000 (0.00%)** poly-A tail FP (both mini and full GRCh38), while preserving *HTT* `(CAG)_n` coding repeats. **0** CIGAR inconsistencies across all short and long reads.

### 3. Real 10x Human PBMC 1k v3 (`2M` Pairs, Full GRCh38) → `Meniscus`

![Real PBMC 1k v3 concordance against STARsolo EM, runtime/RAM frontier, Meniscus UMAP, and splice layers](figures/fig3_real_pbmc_and_meniscus_handoff.png)

- **Concordance vs `STARsolo (Gene EM + 3M whitelist)` across 1,200 shared cells (`v0.4.0`, zero flags, zero whitelist; comparing VERNIER exonic `layers["spliced"] + layers["ambiguous"]` against `STARsolo Gene EM`, while default `adata.X` adds intronic `layers["unspliced"]` matching `STARsolo GeneFull`):** per-cell UMI Pearson **`r = 0.99984`**, pseudobulk log1p Pearson **`r = 0.9610`** across all expressed genes (`0.9752` on STAR-expressed genes; vs `v0.3.0`: `0.9547` / `0.9715`, `v0.2.3`: `0.9579` / `0.9760`), Spearman **`0.9513`** (vs `v0.3.0`: `0.9428`), with **`1.65e-9`** max absolute splice-layer conservation error (`S + U + A == X`).
- **High-Copy Paralog / Retro-Pseudogene Whole-Run Exonic Totals (`VERNIER v0.4.0` vs `STARsolo EM`):** `RPL21`: `1,875` vs `3,566` (`RPL21P16`: `1,414` vs `104`, spliced-layer `1.4` vs `482.5` in `v0.3.1`); `RPL9`: `414` vs `2,924` (`RPL9P7`: `895` vs `72`, spliced-layer `0.0` vs `189.3`); `RPS2`: `3,799` vs `4,848` (`RPS2P5`: `935` vs `50`, spliced-layer `1.0` vs `14.7`); `RPS27`: `4,324` vs `5,128` (`RPS27P4`: `612` vs `41`, spliced-layer `0.0` vs `338.1`) — see Honest Limitations below.
- **Direct `Meniscus` Handoff:** All **1,228** called PBMCs + **90,989** unfiltered ambient droplets (`92,217` raw droplets total) flow straight into `Meniscus` (`1.23 s`), resolving T cells, NK/cytotoxic T, B cells, plasma cells, CD14/CD16 monocytes, dendritic cells, and platelets with zero subsampling.
- **Determinism & Layer Conservation:** Verified bit-exact (`max |X1 - X2| = 0.0`) across thread counts (`5T` vs `12T`) and in-memory vs 32-shard external disk spill on `400,000` real PBMC pairs on full GRCh38 (`26,385` barcodes), plus read-order shuffles and `> 350`-molecule/cell parents with 1-edit shadows and `1-N` barcodes, with `1.65e-9` max absolute splice-layer conservation error (`S + U + A == X`).

---

## `v0.2.3 → v0.3.0/v0.3.1 → v0.4.0` Release Comparison & Disclosed Tradeoffs

| Metric | `v0.2.0–v0.2.3` | `v0.3.0 / v0.3.1` | `v0.4.0` | Notes |
|---|---:|---:|---:|---|
| 2M PBMC end-to-end (32T) | `20.15 s` | `16.48 s` | `16.94 s` (`14.02 s` map, `0.87 s` quant) | Clean subprocess; `map_sec` `14.19 → 14.02 s` vs `v0.3.1` |
| PBMC 2M peak `VmHWM` / `20M` / `500M` | `4.99 GB` / OOM | `6.69 / 6.96 / 6.85 GB` | **`6.54 GB`** (2M, `PackedRec` unchanged at 32 B) | Same `VER4` 2.96 GB index & 32-shard spill |
| PBMC 2M all-expr / STAR-expr `r` | `0.9579 / 0.9760` | `0.9547 / 0.9715` | **`0.9610 / 0.9752`** | Beats both `v0.3.0` and biased `v0.2.3` on all-expr `r` |
| PBMC 2M cell UMI `r` / pseudobulk `rho` | `0.9998 / 0.9426` | `0.99984 / 0.9428` | **`0.99984 / 0.9513`** | `+0.85 pp` Spearman `rho` over `v0.3.0` |
| Unspliced intronic false junctions | `4.37%` | `2.76%` | **`0.00%`** | Matches `STAR` (`0.0%`) |
| Short-read splice prec (annot / novel) | `97.8% / 97.2%` | `99.67% / 99.49%` | **`99.85% / 99.30%`** | Per-base intron density + strand-aware PWM |
| Short-read splice F1 (annot / novel / 8-bp) | `85.5% / 68.2% / 88.7%` | `83.54% / 58.82% / 59.6%` | **`88.33% / 75.10% / 81.68%`** | `STAR: 84.09% / 58.67% / 57.0%` |
| Long-read ONT 4% / 10% junction F1 | `97.7% / 95.54%` | `97.95% / 96.07%` | **`98.39% / 96.30%`** | HiFi 0.3%: `96.33%` (`98.53%` prec) |
| Poly-A 5k / Non-repeat / Total decoys | `0 / 0 / 12` | `0 / 0 / 35` | **`0 / 0 / 0`** (of `5k / 900 / 1,100`) | Kraft-valid KT + periodic MDL mixture `Q_mix` |
| `RPL21P16` / `RPL9P7` exonic (spliced) | `125 / 271` | `1,593 / 889` (`482.5 / 189.3`, `v0.3.1`) | **`1,414 / 895` (`1.4 / 0.0`)** | `STARsolo: 104 / 72`; 99.8% lower spliced-layer leakage |
| `inDrop` `L=6` `N=1500` / `Drop-seq` `L=8` `N=8000` UMI err | `-59.1% / -40.4%` | `-59.1% / -40.4%` | **`-1.72% / -0.65%`** | 5-seed mean, directional edit-1 cavity inversion |
| Max splice-layer error `|S + U + A - X|` | — | `1.53e-5` (`v0.3.1`) | **`1.65e-9`** | Exact float32 sum after cavity scaling |

---


### `v0.2.2` Hardening & Precompiled Wheel Updates
- **Compiler-free `py3-none-*` wheels (`cibuildwheel`):** Bundles compiled C++20 shared libraries (`libvernier.so` with multi-core OpenMP on Linux `x86_64`/`aarch64`; portable single-threaded `libvernier.dylib` on macOS `arm64`/`x86_64`) in ABI-independent `py3-none-*` wheels supporting Python `3.10` through `3.14+` with zero local C++ compiler required.
- **Noisy / unmappable read throughput:** Exact mathematical null-gate short-circuit (`r.score < thr` before per-read Eulerian shuffling), 2-row L1-stack banded extension, single-binary-search splice range queries, Karlin–Altschul `log2(G)` annotation skip, and scale-invariant anchored-exon gating (`>= k + 2` aligned bases or `>= 3` blocks) before 70–80 kb de-novo scans — cutting 6.98M-read mouse Drop-seq (`SRR10480062`, 16.4% mapped, 16 threads) from `530.8 s` to `~81 s`.
- **Unbarcoded long-read TSO protection:** Long-read barcoded cassette inference requires adapter-to-poly-T spacer yield `>= 35%` and concentrated cassette length `IQR <= 6 bp`, classifying unbarcoded ONT Smart-seq2 (`SRR37405342`) cleanly as `long_read_no_cb` (`1` sample, `0` fake barcodes).
- **Information-theoretic `'N'` handling & corrupt UMI rejection:** Treats ambiguous `'N'` bases as a uniform 2-bit prior in chemistry entropy and `0.25` background in cross-locus agreement (preserving UMI layout under arbitrary all-`N` lengths, partial `'N'` fractions, or single failed cycles), and rejects paired or anchored long reads carrying any `'N'` in the UMI or mean per-base Phred error `>= 0.35` (rejecting 100% of all-`N` and `Q = 2` corrupt UMIs while preserving real Nanopore `Q = 7–15` UMIs).
---

## Principal Architectural & Algorithmic Constants and Honest Limitations

VERNIER exposes **zero dataset-specific user tuning knobs**: base/indel log-odds substitution scores, genome base composition (`bg_freq[4]`), splice-site PWMs, intron-length log-densities, `mean_annot_pwm_bits`, protocol strandness, and the Eulerian shuffle null location are calibrated automatically from the reference GTF and the input reads themselves. Fixed architectural and algorithmic constants remain in `src/`; the principal ones are:

| Subsystem | Principal Fixed Constants | Scope / Rationale |
|---|---|---|
| **Index layout (`VER4`, `VER3`-compatible)** | $k = \text{clamp}(\lceil\log_4 G\rceil, 12, 20)$, $s = \lceil k/2\rceil$, $t = \lfloor(k-s)/2\rfloor$, `B_CACHE = 16`, postings cap `128`, L2 pair span `8–48 bp` (cap `48`, heavy range `17–128`), junction syncmers (`>= 3` distinct bases), `64 kb` gene bins, `16` build shards, `bg_freq` clamp `[0.02, 0.48]` | Derived from genome length $G$ and 64-byte cache-line width (`16 × 4 B`); unbiased posting cap + annotated junction syncmers |
| **Chaining & alignment** | Chaining penalties (`0.12, 0.65, 0.04, 2.0, 0.06, 2.5, 0.8`), `|dd| <= 35`, `gap_q > 4000`, `max_intron = max(500 kb, 3*p99)`, lookback `128`; `ch_window = 0.20 * max_ch_sc`, `max_try = 24`; per-base Bayesian splice score (annotated `log2_rho_annot_odds - log2(deg) + clamp(0.5*(PWM - mu_PWM), -4.0, 0.5)` with `log2_rho_annot_odds = -1.0` in overhang rescue and `0.0` in final scoring/snapping; de-novo `log2_rho_novel (-2.0) + 0.5*PWM + (intron_logp[lb] - lb) - log2(n_shifts)`, `n_shifts = 17` overhang / `13` microexon, `14.0` PWM prefilter bound, de-novo scan on top-2 chains); junction-anchor budget `max(256, 4L)`, L2 budget `128`, relative alignment weight floor `2^-30`; soft-clip `0.35/bp`, `mm_window = 0.8 * (match - mismatch)`, band `14–160`, `4096 bp` chunked DP split, X-drop `25 / 20`, 8-mer bridge (`180 / 70 kb`, scores `22 / 14`), overhang `<= 45 bp` / homopolymer `0.75` / `80 kb` scan (anchored exon `>= k + 2` or `>= 3` blocks), microexon `6–26 bp`, gene overlap `in_ov <= 10`, `ex_ov >= 15`, `±3 bp` | Applied uniformly across all read lengths (`50 bp–15 kb`) under one single unbiased alignment equation |
| **Null & pilot calibration** | Min-hash pilot (`1,000` paired / `400` long; `300` 2-pass direct-CIGAR error / `250` shuffle reads), strand `>= 0.80` (`>= 20` votes), single $\alpha = 10^{-3}$ (`log2(1/alpha) = 9.966` bits), known scale $\beta = 1/\ln 2$ exponential-tail location estimate bounded by Karlin–Altschul `log2(G * L)`, Kraft-valid universal MDL mixture `Q_mix = (1/5)(Q_0 + Q_KT1 + Q_KT2 + Q_KT3 + Q_per)` (`p = 1..12` with `Beta(0.5, 0.5)`-Binomial error marginal, `KT` `alpha = 0.5`), per-read Eulerian check (`1` shuffle) at `mdl_adj < -0.25 * n_acgt` or `eff_score < thr + 2*ALPHA_BITS` | Single unified Altschul–Erickson Eulerian dinucleotide-shuffle null; `0 / 900` non-repeat decoys, `0 / 5,000` poly-A |
| **Chemistry & quantification** | Chemistry entropy `1.2 / 1.35`, coverage `0.92`, agreement `0.35–0.60`, adaptive pilot `10k -> 64k -> 160k` (`< 120` pairs), long-read cassette yield `>= 0.35` / `IQR <= 6 bp`, standard 5' TSO terminators (`TTTCTTATATGGG`, `AAGCAGTGGTATCAACGCAGAGT`, `GTATCAACGCAGAGT`), UMI mean Phred error `< 0.35`, `CB <= 1 N`, UMI span `4–24 bp`; `32` spill shards (`VERNIER_SPILL_RECORDS = 4M`), exact child-filtered parent molecule overlap, `m_space >= 1000`, `n_genes >= 100`; BC parent `>= 10` reads / `20×` prior / LBF (`-4, -15, 1.5, 500`); EM `tol = 1e-3` (`max_iter = 200`); top-down acyclic cavity inversion (`256`-point geometric `lambda` table from `<= 0.5 / M_eff`, golden-section search in `[-10, 2.5]` for `40` iters, `MAX_C = 128`, `C_max <= 512`, unsaturated PCR PMF `u < 0.002 M_eff`, `>= 50` mols fallback to all, `>= 20` min count per position/hist, activation gates `max_u * k_nb / M_eff > 1e-6`, `|sc - 1| > 1e-7`); Zipf log-rank cell caller (`G = 200`, `sigma = 4`, slope `> 1.0`, score `slope * rel_mid^2`) | Standard information-theoretic & convergence tolerances; full `v0.4.0` provenance in `benchmarks/numbers.json` |

### Honest Limitations
1. **End-to-end short-read throughput vs incumbents:** At `16.94 s` on 2M PBMC pairs (`14.02 s` map + `0.87 s` quant, `32` threads, `v0.4.0`), VERNIER is faster than `kallisto|bustools` (`22.05 s`) and within `1.22×` of `STARsolo` (`13.87 s`) at `5.1×` lower RAM (`6.54 GB` vs `33.64 GB`), while transcriptome-only `piscem|alevin-fry` remains `5.1×` faster (`3.32 s`) when base-level splice junctions, novel exons, and long reads are not needed.
2. **Retro-pseudogene exonic splitting & high-error short-UMI cavity inversion:** Per-gene splice compatibility eliminates nearly all false spliced-layer UMIs on intronless retro-pseudogenes (`RPL21P16/RPL9P7/RPS2P5/RPS27P4`: `1.4 / 0.0 / 1.0 / 0.0` vs `482.5 / 189.3 / 14.7 / 338.1` in `v0.3.1`), while keeping strict pure per-cell EM (without pooled-library EM priors, which empirically degraded PBMC 2M all-expressed-gene `r` by `2.10–2.53 pp` by collapsing overlapping read-through loci such as `EEF1G`; see `benchmarks/numbers.json["v0.4.0"]["pooled_em_ablation_pbmc_2m_32t"]`). Consequently, exonic totals on exact-sequence retro-pseudogenes remain split across parent and pseudogene (`RPL21/RPL21P16: 1,875/1,414`, `RPL9/RPL9P7: 414/895`, `RPS2/RPS2P5: 3,799/935`, `RPS27/RPS27P4: 4,324/612` vs `STARsolo EM` `3,566/104`, `2,924/72`, `4,848/50`, `5,128/41`). Under extreme short-UMI saturation with high per-base sequencing error (`inDrop` `L = 6`, `N = 1,500`, `eps = 0.01`), cavity inversion mean error rises to `+7.32%` (vs `-58.43%` under exact-collision inversion) because uncollapsed error singletons shift observed counts near the saturation curve's flat peak.
3. **Unanchored long reads, corrupt UMIs & stagger `seqspec`:** Barcoded long reads lacking any detected adapter are counted in `adata.uns["vernier_mapping_stats"]["unanchored_reads"]` rather than injected as a fake cell barcode; paired R1 reads truncated before `umi_span` and reads whose UMI contains `'N'` or mean per-base Phred error `>= 0.35` are cleanly rejected. Variable-length phasing-stagger chemistries (`anchor_relative_stagger`) raise `NotImplementedError` on `export_seqspec` (pass `ChemistrySpec` directly). Because the 1D Zipf log-rank cell caller operates on total UMI counts alone, libraries with two distinct real cell populations separated by `~10×` in UMI depth may place the single knee between the upper and lower cell populations (all unfiltered droplets remain in `adata` for downstream expression-based callers like `Meniscus`).
4. **GPU scope:** `VernierGPUAccelerator` currently accelerates isolated batch open-syncmer lookup on 32-bit (`<= 4.29 Gbp`) indexes (`bit_exact_parity = True`) and is not yet wired into full chaining/alignment; on 156 Mbp `human_mini`, H100 lookup runs at `0.87×` of 32-core CPU (`30.1 M` vs `34.6 M` lookups/s).
5. **macOS threading & ultra-large genomes (`> 30 Gbp`):** Prebuilt macOS wheels compile cleanly with Apple Clang in portable single-threaded mode (zero external `libomp` dependency); multi-core OpenMP is enabled on Linux wheels and source builds with OpenMP-capable compilers. 64-bit coordinates support genomes `> 4.29 Gbp`, while 32-bit CSR posting offsets cap total stored postings at $2^{32}$ (~30 Gbp).

---

## Citation & License

MIT License — `Copyright (c) 2026 Alexander Tarashansky, OpenEvidence`. See [`LICENSE`](LICENSE) and [`CITATION.cff`](CITATION.cff).
