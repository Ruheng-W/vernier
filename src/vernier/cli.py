"""Command-line interface for VERNIER."""
from __future__ import annotations
import argparse
import json
from .chemistry import infer_chemistry
from .pipeline import Vernier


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
    p_det.add_argument("fastqs", nargs="+")

    p_map = sub.add_parser("map", help="Zero-flag splice-aware alignment and coupled per-cell quantification to AnnData (.h5ad)")
    p_map.add_argument("--index", required=True)
    p_map.add_argument("-o", "--output", required=True, help="Output .h5ad path")
    p_map.add_argument("-t", "--threads", type=int, default=0)
    p_map.add_argument("--strand", default="auto", choices=["auto", "forward", "reverse", "unstranded"])
    p_map.add_argument("--max-reads", type=int, default=0)
    p_map.add_argument("--sam", default="")
    p_map.add_argument("fastqs", nargs="+")

    args = p.parse_args(argv)
    if args.cmd == "index":
        v = Vernier.from_reference(args.fasta, args.gtf, n_threads=args.threads, save_index_path=args.output)
        print(json.dumps(v.stats(), indent=2))
    elif args.cmd == "detect-chemistry":
        idx = Vernier.load_index(args.index).index if args.index else None
        spec = infer_chemistry(args.fastqs, native_index=idx)
        print(json.dumps(spec.to_dict(), indent=2))
    elif args.cmd == "map":
        v = Vernier.load_index(args.index, n_threads=args.threads)
        adata = v.map_and_quantify(args.fastqs, protocol_strand=args.strand, max_reads=args.max_reads, out_sam=args.sam)
        adata.uns.pop("vernier_isoform_matrix", None)
        adata.write_h5ad(args.output)
        print(json.dumps({"shape": list(adata.shape), "chemistry": adata.uns["vernier_chemistry"],
                          "mapping": adata.uns["vernier_mapping_stats"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

