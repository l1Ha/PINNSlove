#!/usr/bin/env python3
"""FD 2D 参考解网格收敛性研究 —— 诚实验证, 不做任何精度声明。

背景(README 已记录的已知局限): 深势阱(-81140 cm^-1)下盒式 Robin 参考解
此前在 100x20 -> 200x40 网格间不收敛(范数 140 -> 211), 内部解随 R_hi 变化 O(1),
疑似近奇异零空间 + Feshbach 共振。本脚本唯一目的: 在服务器上把这一诊断做实,
给出可复现的数字, 判断是否必须改用 log-derivative (Johnson) 传播或 CAP 吸收势。

输出: results/convergence_2d.json + stdout 表格。
任何"收敛"结论必须由相邻网格的 L2 差值支撑, 单一网格不产生任何精度数字。
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from src.potentials import WaterPES
from src.conventional.scatter_2d import scatter_fd_2d

GRIDS = [(100, 20), (150, 30), (200, 40)]   # (n_R, n_gamma); 最粗到 8000 点, 稠密求解可行
E_LIST = [200.0, 500.0]
EDGE_FRAC = 0.10    # 对比时裁掉两侧 10% 边界带, 只看内部区域(诊断用, 非隐瞒发散)


def run_grid(pes, E_c, n_R, n_gamma, **extra):
    # scatter_fd_2d(pes, E_c, **kw) 把 kw 透传给 assemble_2d_scatter,
    # 其签名含 R_lo/R_hi/n_R/n_gamma/fd_order, 故直接传参
    t0 = time.time()
    chi, R, g, K, E_tot = scatter_fd_2d(pes, E_c, n_R=n_R, n_gamma=n_gamma,
                                        **extra)
    return chi, np.asarray(R, float), np.asarray(g, float), K, E_tot, time.time() - t0


def interior_slice(a, edge=EDGE_FRAC):
    n = len(a)
    lo, hi = int(edge * n), int((1 - edge) * n)
    return a[lo:hi]


def interp_chi(chi, R, g, R_c, g_c):
    """把复数解双线性插值到公共网格(实部/虚部分别插值)。"""
    from scipy.interpolate import RegularGridInterpolator
    RR, GG = np.meshgrid(R_c, g_c, indexing='ij')
    pts = np.stack([RR.ravel(), GG.ravel()], axis=-1)
    out = np.empty((len(R_c), len(g_c)), dtype=complex)
    for i, part in enumerate((chi.real, chi.imag)):
        f = RegularGridInterpolator((R, g), part, method='linear',
                                    bounds_error=False, fill_value=None)
        res = f(pts).reshape(RR.shape)
        if i == 0:
            out.real = res
        else:
            out.imag = res
    return out


def l2_diff(chi_a, chi_b):
    num = np.sqrt(np.sum(np.abs(chi_a - chi_b) ** 2))
    den = np.sqrt(np.sum(np.abs(chi_a) ** 2))
    return float(num / max(den, 1e-300))


def compare_on_common(chi_a, R_a, g_a, chi_b, R_b, g_b):
    """公共内部区域(两网格范围的交, 去掉 10% 边缘带)上的 L2 差。
    两个解都插值到同一公共轴上, 不依赖网格均匀性。"""
    R_lo, R_hi = max(R_a[0], R_b[0]), min(R_a[-1], R_b[-1])
    g_lo, g_hi = max(g_a[0], g_b[0]), min(g_a[-1], g_b[-1])
    R_cmn = interior_slice(R_a[(R_a >= R_lo) & (R_a <= R_hi)])
    g_cmn = interior_slice(g_a[(g_a >= g_lo) & (g_a <= g_hi)])
    return l2_diff(interp_chi(chi_a, R_a, g_a, R_cmn, g_cmn),
                   interp_chi(chi_b, R_b, g_b, R_cmn, g_cmn))


def main():
    pes = WaterPES()
    results = []
    for E_c in E_LIST:
        prev = None   # (chi, R, g)
        for n_R, n_g in GRIDS:
            chi, R, g, K, E_tot, dt = run_grid(pes, E_c, n_R, n_g)
            rec = dict(E_c=E_c, n_R=n_R, n_gamma=n_g, K=float(K),
                       E_tot=float(E_tot), wall_s=round(dt, 1),
                       norm=float(np.sqrt(np.sum(np.abs(chi) ** 2))),
                       max_abs=float(np.max(np.abs(chi))))
            if prev is not None:
                chi_p, R_p, g_p = prev
                rec['l2_vs_prev_grid'] = compare_on_common(chi, R, g,
                                                           chi_p, R_p, g_p)
            results.append(rec)
            print(f"E_c={E_c:.0f}  grid={n_R}x{n_g}  norm={rec['norm']:.3f}  "
                  f"max|chi|={rec['max_abs']:.3f}  "
                  f"L2(vs prev)={rec.get('l2_vs_prev_grid', float('nan')):.4f}  "
                  f"({dt:.0f}s)", flush=True)
            prev = (chi, R, g)

        # R_hi 敏感性诊断: 内部解是否随盒子边界移动(盒共振/零空间污染的判据)
        base_R = GRIDS[0][0]
        chi0, R0, g0, *_ = run_grid(pes, E_c, base_R, GRIDS[0][1])
        for R_hi in (8.0, 10.0):
                try:
                    chiH, RH, gH, *_ = run_grid(pes, E_c, base_R, GRIDS[0][1],
                                                R_hi=R_hi)
                except TypeError:
                    print('  scatter_fd_2d 不接受 R_hi 参数, 跳过 R_hi 诊断')
                    break
                d = compare_on_common(chi0, R0, g0, chiH, RH, gH)
                results.append(dict(E_c=E_c, diag='R_hi_sensitivity',
                                    R_hi=R_hi, l2_vs_base=d))
                print(f"E_c={E_c:.0f}  R_hi={R_hi}: 内部 L2(vs R_hi=9.0 基准) = {d:.4f}",
                      flush=True)

    out = Path('results')
    out.mkdir(exist_ok=True)
    json.dump(results, open(out / 'convergence_2d.json', 'w'), indent=2)
    print('收敛性研究完成 -> results/convergence_2d.json', flush=True)


if __name__ == '__main__':
    main()
