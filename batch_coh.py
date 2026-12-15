#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""批量后处理 ShengBTE 既有结果，计算每个 case 的 Wigner COH 张量。

用法：
    python batch_coh.py <cases_root> -o coh_150.csv [--pattern "case_*"] [--jobs 4]

每个 case 目录需要能通过 coh.locate 找到：
    CONTROL, espresso.ifc2, BTE.qpoints, BTE.ReciprocalLatticeVectors,
    BTE.w（可位于 T300K/ 子目录），以及可选的 BTE.omega / BTE.v（自检）。
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import coh

FIELDS = [
    "case_id", "coh_trace3",
    "coh_xx", "coh_xy", "coh_xz", "coh_yy", "coh_yz", "coh_zz",
    "hex_xxyy", "hex_zz", "sym_ops", "nac", "n_qirr", "T",
    "omega_maxdiff", "v_median_diff", "sum_time_s", "wall_time_s",
    "ok", "error",
]


def _g(x, fmt=".10g"):
    if x is None:
        return ""
    try:
        return format(float(x), fmt)
    except Exception:
        return str(x)


def run_one(case_dir_str: str) -> dict:
    case_dir = Path(case_dir_str)
    t0 = time.perf_counter()
    rec = {k: "" for k in FIELDS}
    rec["case_id"] = case_dir.name
    try:
        r = coh.compute(case_dir, verbose=False)
        k = r["kappa"]
        rec.update(
            coh_trace3=_g(r["trace3"]),
            coh_xx=_g(k[0, 0]),
            coh_xy=_g(k[0, 1]),
            coh_xz=_g(k[0, 2]),
            coh_yy=_g(k[1, 1]),
            coh_yz=_g(k[1, 2]),
            coh_zz=_g(k[2, 2]),
            hex_xxyy=_g(r["hex_xxyy"]),
            hex_zz=_g(r["hex_zz"]),
            sym_ops=r["sym_ops"],
            nac=int(r["nac"]),
            n_qirr=r["n_qirr"],
            T=_g(r["T"]),
            omega_maxdiff=_g(r["omega_maxdiff"], ".6g"),
            v_median_diff=_g(r["v_median_diff"], ".6g"),
            sum_time_s=_g(r["sum_time_s"], ".4f"),
            ok=1,
            error="",
        )
    except Exception as exc:
        rec.update(ok=0, error=f"{type(exc).__name__}: {exc}")
    rec["wall_time_s"] = _g(time.perf_counter() - t0, ".3f")
    return rec


def main():
    ap = argparse.ArgumentParser(description="批量计算 ShengBTE 结果的 Wigner COH")
    ap.add_argument("root", help="包含 case_* 子目录的根目录")
    ap.add_argument("-o", "--out", default="coh_batch.csv", help="输出 CSV")
    ap.add_argument("--pattern", default="case_*", help="子目录匹配模式")
    ap.add_argument("--jobs", type=int, default=1, help="并行进程数")
    args = ap.parse_args()

    root = Path(args.root)
    cases = sorted([p for p in root.glob(args.pattern) if p.is_dir()])
    if not cases:
        print(f"[error] 在 {root} 下未找到匹配 {args.pattern} 的目录", file=sys.stderr)
        sys.exit(1)
    print(f"[batch] {len(cases)} cases from {root} (jobs={args.jobs})")

    t0 = time.perf_counter()
    results = []
    if args.jobs <= 1:
        for i, c in enumerate(cases, 1):
            r = run_one(str(c))
            results.append(r)
            flag = "OK" if r["ok"] else "FAIL"
            print(f"[{i}/{len(cases)}] {c.name} {flag} "
                  f"COH(trace/3)={r['coh_trace3']} wall={r['wall_time_s']}s")
    else:
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            futs = {ex.submit(run_one, str(c)): c for c in cases}
            for i, fut in enumerate(as_completed(futs), 1):
                r = fut.result()
                results.append(r)
                flag = "OK" if r["ok"] else "FAIL"
                print(f"[{i}/{len(cases)}] {r['case_id']} {flag} "
                      f"COH(trace/3)={r['coh_trace3']} wall={r['wall_time_s']}s",
                      flush=True)
                if not r["ok"]:
                    print("   ", r["error"], flush=True)

    results.sort(key=lambda r: r["case_id"])
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(results)

    ok_vals = [float(r["coh_trace3"]) for r in results if r["ok"] == 1]
    n_fail = len(results) - len(ok_vals)
    print(f"\n[done] {len(ok_vals)}/{len(results)} ok, {n_fail} failed, "
          f"total {time.perf_counter() - t0:.1f} s")
    if ok_vals:
        import statistics as st
        vals = sorted(ok_vals)
        print("COH (trace/3, W/mK): mean=%.8g sd=%.8g min=%.8g median=%.8g max=%.8g"
              % (st.mean(vals), st.pstdev(vals) if len(vals) > 1 else 0.0,
                 vals[0], st.median(vals), vals[-1]))
    print("[out]", out)


if __name__ == "__main__":
    main()
