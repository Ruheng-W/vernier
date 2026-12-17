"""Command-line interface for VERNIER."""
from __future__ import annotations
import argparse
import json
from .chemistry import infer_chemistry
from .seqspec_io import export_seqspec
from .pipeline import Vernier


def _parse_cli_fastqs(fastqs: list[str], r1: list[str] | None = None, r2: list[str] | None = None):
    """Support single-lane paired (`R1 R2`), multi-lane (`--r1 ... --r2 ...` or `L1_R1,L2_R1 L1_R2,L2_R2`), and single/long-read FASTQs."""
    if r1 or r2:
        if not r1 or not r2 or len(r1) != len(r2):
            raise SystemExit("error: --r1 and --r2 must both be provided with equal numbers of lane files")
        if fastqs:
            raise SystemExit("error: specify either positional FASTQs or --r1/--r2, not both")
        return (list(r1), list(r2))
    if not fastqs:
        raise SystemExit("error: provide input FASTQ path(s) or --r1/--r2")
    if len(fastqs) == 2 and ("," in fastqs[0] or "," in fastqs[1]):
        r1_list = [p for p in fastqs[0].split(",") if p]
        r2_list = [p for p in fastqs[1].split(",") if p]
        if len(r1_list) != len(r2_list):
            raise SystemExit("error: comma-separated R1 and R2 lane lists must have equal length")
        return (r1_list, r2_list)
    return list(fastqs)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="vernier", description="VERNIER: Universal zero-tuning-knob single-cell read mapper & quantifier")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_idx = sub.add_parser("index", help="Build compact low-RAM splice-aware VERNIER index")
    p_idx.add_argument("--fasta", required=True)
    p_idx.add_argument("--gtf", required=True)
    p_idx.add_argument("-o", "--output", required=True)
    p_idx.add_argument("-t", "--threads", type=int, default=0)

    p_det = sub.add_parser("detect-chemistry", help="Auto-detect chemistry & barcode/UMI geometry from raw FASTQs")
    p_det.add_argument("--index", default=None)
    p_det.add_argument("--export-seqspec", default=None, help="Write detected chemistry to a seqspec YAML file")
    p_det.add_argument("fastqs", nargs="+")

    p_map = sub.add_parser("map", help="Zero-flag splice-aware alignment and coupled per-cell quantification to AnnData (.h5ad)")
    p_map.add_argument("--index", required=True)
    p_map.add_argument("-o", "--output", required=True, help="Output .h5ad path")
    p_map.add_argument("-t", "--threads", type=int, default=0)
    p_map.add_argument("--strand", default="auto", choices=["auto", "forward", "reverse", "unstranded"])
    p_map.add_argument("--max-reads", type=int, default=0)
    p_map.add_argument("--sam", default="")
    p_map.add_argument("--seqspec", default=None, help="Declarative seqspec YAML file overriding blind chemistry detection")
    p_map.add_argument("--export-seqspec", default=None, help="Write active/inferred chemistry to a seqspec YAML file")
    p_map.add_argument("--isoforms", default=None, help="Optional output .h5ad path for transcript-level isoform quantification")
    p_map.add_argument("--r1", nargs="+", default=None, help="Multi-lane Read 1 FASTQ files (paired with --r2)")
    p_map.add_argument("--r2", nargs="+", default=None, help="Multi-lane Read 2 FASTQ files (paired with --r1)")
    p_map.add_argument("fastqs", nargs="*", help="Input FASTQ file(s): `R1 R2`, comma-separated multi-lane `L1_R1,L2_R1 L1_R2,L2_R2`, or long-read file(s)")

    args = p.parse_args(argv)
    if args.cmd == "index":
        v = Vernier.from_reference(args.fasta, args.gtf, n_threads=args.threads, save_index_path=args.output)
        print(json.dumps(v.stats(), indent=2))
    elif args.cmd == "detect-chemistry":
        idx = Vernier.load_index(args.index).index if args.index else None
        spec = infer_chemistry(args.fastqs, native_index=idx)
        if args.export_seqspec:
            export_seqspec(spec, args.fastqs, args.export_seqspec)
        print(json.dumps(spec.to_dict(), indent=2))
    elif args.cmd == "map":
        fq_arg = _parse_cli_fastqs(args.fastqs, args.r1, args.r2)
        v = Vernier.load_index(args.index, n_threads=args.threads)
        adata = v.map_and_quantify(
            fq_arg, protocol_strand=args.strand, max_reads=args.max_reads, out_sam=args.sam,
            seqspec=args.seqspec, export_seqspec_path=args.export_seqspec, compute_isoforms=bool(args.isoforms),
        )
        iso_mat = adata.uns.pop("vernier_isoform_matrix", None)
        tx_ids = adata.uns.pop("vernier_tx_ids", None)
        adata.write_h5ad(args.output)
        if args.isoforms and iso_mat is not None:
            import anndata as ad, pandas as pd
            ad_iso = ad.AnnData(X=iso_mat, obs=adata.obs.copy(), var=pd.DataFrame(index=tx_ids))
            ad_iso.write_h5ad(args.isoforms)
        print(json.dumps({"shape": list(adata.shape), "chemistry": adata.uns["vernier_chemistry"],
                          "mapping": adata.uns["vernier_mapping_stats"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
