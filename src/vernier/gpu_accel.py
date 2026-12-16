"""VERNIER Optional PyTorch CUDA GPU Batch Syncmer Lookup & Verification Accelerator.

Uses pure vectorized PyTorch CUDA kernels directly on VERNIER's zero-copy 100%-load
Bucketed CSR 8-bit-FP Open-Syncmer tables, guaranteeing bit-for-bit parity against
the C++20 CPU reference. Safe to import on CPU-only environments without PyTorch.
"""
from __future__ import annotations

import numpy as np

try:
    import torch
    _HAS_TORCH = True
    _HAS_CUDA = bool(torch.cuda.is_available())
except Exception:
    torch = None  # type: ignore[assignment]
    _HAS_TORCH = False
    _HAS_CUDA = False


def gpu_available() -> bool:
    return bool(_HAS_CUDA)


def _no_grad_deco(fn):
    return torch.inference_mode()(fn) if _HAS_TORCH else fn


def _u64_rshift(x, shift: int):
    """Exact unsigned 64-bit logical right shift on int64 tensors."""
    mask = (1 << (64 - shift)) - 1
    return (x >> shift) & mask


def _mix64_cuda(x):
    """Bit-exact GPU mirror of C++ uint64_t vernier::mix64(uint64_t)."""
    C1 = -7046029254386353131  # 0x9e3779b97f4a7c15
    C2 = -4658895280553007687  # 0xbf58476d1ce4e5b9
    C3 = -7723592293110705685  # 0x94d049bb133111eb
    x = x + C1
    x = (x ^ _u64_rshift(x, 30)) * C2
    x = (x ^ _u64_rshift(x, 27)) * C3
    return x ^ _u64_rshift(x, 31)


class VernierGPUAccelerator:
    """Uploads VERNIER's compact CSR syncmer index to CUDA GPU for batched lookup."""

    def __init__(self, native_index, device: str = "cuda"):
        if not gpu_available():
            raise RuntimeError("PyTorch CUDA GPU is not available on this machine.")
        self.device = torch.device(device)
        tbl = native_index.get_zero_copy_tables()
        self.k = int(tbl["k"])
        self.bkt_mask = int(tbl["bkt_mask"])
        self.genome_bits = torch.from_numpy(tbl["genome_bits"].view(np.int64)).to(self.device)
        self.bucket_start = torch.from_numpy(tbl["bucket_start"].view(np.int32)).to(self.device).to(torch.int64)
        self.fp_arr = torch.from_numpy(tbl["fp_arr"]).to(self.device)
        self.post_off = torch.from_numpy(tbl["post_off"].view(np.int32)).to(self.device).to(torch.int64)
        self.postings = torch.from_numpy(tbl["postings"].view(np.int32)).to(self.device).to(torch.int64)

    @_no_grad_deco
    def lookup_kmers(self, kmers: np.ndarray, chunk_size: int = 2_000_000) -> tuple[np.ndarray, np.ndarray]:
        """Exact bit-for-bit GPU mirror of NativeIndex.cpu_lookup_kmers()."""
        arr = np.ascontiguousarray(kmers, dtype=np.uint64)
        n = arr.shape[0]
        if n == 0:
            return np.empty(0, dtype=np.uint32), np.empty(0, dtype=np.uint32)

        po_cpu = np.empty(n, dtype=np.uint32)
        cnt_cpu = np.empty(n, dtype=np.uint32)
        u32_mask = 0xFFFFFFFF

        for s0 in range(0, n, chunk_size):
            s1 = min(n, s0 + chunk_size)
            m = s1 - s0
            km_i64 = torch.from_numpy(arr[s0:s1].view(np.int64)).to(self.device, non_blocking=True)

            h = _mix64_cuda(km_i64)
            bkt = h & self.bkt_mask
            fp = _u64_rshift(h, 56).to(torch.uint8)

            lo = self.bucket_start[bkt] & u32_mask
            hi = self.bucket_start[bkt + 1] & u32_mask
            lens = hi - lo
            max_len = int(lens.max().item()) if m > 0 else 0

            found_po = torch.full((m,), u32_mask, dtype=torch.int64, device=self.device)
            found_cnt = torch.zeros((m,), dtype=torch.int64, device=self.device)
            active_idx = torch.arange(m, dtype=torch.int64, device=self.device)

            for step in range(max_len):
                cur_lo = lo[active_idx] + step
                still = cur_lo < hi[active_idx]
                if not bool(still.any()):
                    break
                active_idx = active_idx[still]
                cur_pos = cur_lo[still]

                fp_ok = self.fp_arr[cur_pos] == fp[active_idx]
                if bool(fp_ok.any()):
                    cand_q = active_idx[fp_ok]
                    cand_slot = cur_pos[fp_ok]
                    po = self.post_off[cand_slot] & u32_mask
                    pos0 = self.postings[po] & u32_mask

                    g_km = torch.zeros_like(pos0, dtype=torch.int64)
                    for bi in range(self.k):
                        gp = pos0 + bi
                        w = self.genome_bits[gp >> 5]
                        b2 = (w >> ((gp & 31) << 1)) & 3
                        g_km = (g_km << 2) | b2

                    exact = g_km == km_i64[cand_q]
                    if bool(exact.any()):
                        win_q = cand_q[exact]
                        win_slot = cand_slot[exact]
                        win_po = po[exact]
                        win_po_next = self.post_off[win_slot + 1] & u32_mask
                        found_po[win_q] = win_po
                        found_cnt[win_q] = win_po_next - win_po
                        resolved_mask = found_po[active_idx] != u32_mask
                        active_idx = active_idx[~resolved_mask]
                        if active_idx.numel() == 0:
                            break

            po_cpu[s0:s1] = found_po.to(torch.int32).cpu().numpy().view(np.uint32)
            cnt_cpu[s0:s1] = found_cnt.to(torch.int32).cpu().numpy().view(np.uint32)

        torch.cuda.synchronize(self.device)
        return po_cpu, cnt_cpu

    def release(self) -> None:
        del self.genome_bits, self.bucket_start, self.fp_arr, self.post_off, self.postings
        torch.cuda.empty_cache()

