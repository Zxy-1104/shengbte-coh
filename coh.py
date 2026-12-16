#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从 ShengBTE 旧输出直接算 Wigner 相干热导率（复刻 v2.0.0 的 COH）。

只依赖：CONTROL、espresso.ifc2、BTE.qpoints、BTE.w（零阶总率）、BTE.omega/BTE.v（自检）。
不跑三声子矩阵元，不迭代。
运行后在目标目录写出 BTE.KappaTensorVsT_COH_Process（v2 格式，按温度各一行）与 Record.txt（运行记录）。
若 CONTROL 给出 T，则算单温度；若给出 T_min/T_max/T_step，则逐温度读取 T<T>K/BTE.w 并输出对应行。

复刻自 ShengBTE v2.0.0 的 phonon_espresso / to_smooth_convention /
project_velocity_operator / compute_kappa_coherences / in_si_units。
"""
from __future__ import annotations

import argparse
import itertools
import math
import re
import sys
from pathlib import Path

import numpy as np

BOHR2NM = 0.052917721092
TO_THZ = 20670.687               # 内部频率 -> rad/ps
KB = 1.380648813e-23             # J/K
HBAR = 1.05457172647e-22         # J*ps


# --------------------------------------------------------------------------
def read_control(path: Path) -> dict:
    t = path.read_text(encoding="utf-8", errors="ignore")
    num = r"[-+]?[0-9]*\.?[0-9]+(?:[eEdD][-+]?[0-9]+)?"
    d = {}
    d["lfactor"] = float(re.search(r"lfactor\s*=\s*(" + num + ")", t).group(1))
    lat = np.zeros((3, 3))
    for k in range(3):
        m = re.search(r"lattvec\s*\(:,?\s*%d\)\s*=\s*([^\n]+)" % (k + 1), t)
        lat[:, k] = [float(x) for x in m.group(1).replace(",", " ").split()[:3]]
    d["lattice"] = lat * d["lfactor"]
    pos = []
    for k in range(1, 30):
        m = re.search(r"positions\s*\(:,?\s*%d\)\s*=\s*([^\n]+)" % k, t)
        if not m:
            break
        pos.append([float(x) for x in m.group(1).replace(",", " ").split()[:3]])
    d["positions"] = np.array(pos).T
    d["scell"] = np.array([int(x) for x in
                           re.search(r"scell\s*\(:\)\s*=\s*([^\n]+)", t).group(1).split()[:3]])
    d["ngrid"] = np.array([int(x) for x in
                           re.search(r"ngrid\s*\(:\)\s*=\s*([^\n]+)", t).group(1).split()[:3]])
    mt = re.search(r"\btypes\s*=\s*([^\n]+)", t)
    if mt:
        vals = []
        for tok in mt.group(1).replace(",", " ").split():
            try:
                vals.append(int(tok))
            except ValueError:
                break
        d["types"] = np.array(vals, dtype=int)
    else:
        d["types"] = np.zeros(len(pos), dtype=int)
    eps = np.zeros((3, 3))
    for k in range(3):
        m = re.search(r"epsilon\s*\(:,\s*%d\)\s*=\s*([^\n]+)" % (k + 1), t)
        if m:
            eps[:, k] = [float(x) for x in m.group(1).replace(",", " ").split()[:3]]
    d["epsilon"] = eps
    borns = {}
    for m in re.finditer(r"born\s*\(:,\s*(\d+),\s*(\d+)\)\s*=\s*([^\n]+)", t):
        j, iat = int(m.group(1)) - 1, int(m.group(2)) - 1
        borns[(j, iat)] = [float(x) for x in m.group(3).replace(",", " ").split()[:3]]
    d["born_raw"] = borns
    def _param(name):
        m = re.search(r"\b" + name + r"\s*=\s*(" + num + ")", t)
        return float(m.group(1)) if m else None

    T_single = _param("T")
    if T_single is not None and T_single > 0.0:
        temperatures = [float(T_single)]
    else:
        tmin, tmax, tstep = _param("T_min"), _param("T_max"), _param("T_step")
        if None in (tmin, tmax, tstep) or tmin <= 0.0 or tstep <= 0.0:
            raise ValueError("CONTROL 需要正数 T，或完整的 T_min / T_max / T_step")
        n_t = int(math.ceil((tmax - tmin) / tstep)) + 1
        temperatures = []
        for i in range(1, n_t + 1):
            temp = tmin + (i - 1) * tstep
            if abs(temp - tmax) < 1e-9:
                temp = tmax
            if (temp > tmax) and (temp < tmax + 1.0):
                break
            if temp > tmax + 1.0:
                temp = tmax
            temperatures.append(float(temp))
    d["temperatures"] = temperatures
    d["T"] = float(temperatures[0])
    d["nq_total"] = int(np.prod(d["ngrid"]))
    d["volume"] = abs(np.linalg.det(d["lattice"]))
    return d


def read_ifc2(path: Path, scell: np.ndarray) -> dict:
    L = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    h = L[i].split(); i += 1
    ntype, nat, ibrav = int(h[0]), int(h[1]), int(h[2])
    celldm1 = float(h[3])
    if ibrav == 0:
        i += 3
    masses = []
    for _ in range(ntype):
        masses.append(float(L[i].split()[-1])); i += 1
    types = []
    for _ in range(nat):
        types.append(int(L[i].split()[1])); i += 1
    if L[i].strip().upper().startswith("T"):
        i += 1 + 3 + nat * 4
    elif L[i].strip().upper().startswith("F"):
        i += 1                                  # 无 Born 电荷块，仅一行 "F"
    qscell = np.array([int(x) for x in L[i].split()[:3]]); i += 1
    assert (qscell == scell).all(), (qscell, scell)
    ns = int(np.prod(scell))
    fc = np.zeros((3, 3, nat, nat, scell[0], scell[1], scell[2]))
    for _ in range(3 * 3 * nat * nat):
        p = L[i].split(); i += 1
        ipol, jpol, iat, jat = [int(x) - 1 for x in p[:4]]
        for _ in range(ns):
            q = L[i].split(); i += 1
            fc[ipol, jpol, iat, jat,
               int(q[0]) - 1, int(q[1]) - 1, int(q[2]) - 1] = float(q[3])
    # 与 ShengBTE 相同：对 t=(0,0,0) 的自作用块做一次动量守恒修正
    for a in range(3):
        for b in range(3):
            for iat in range(nat):
                fc[a, b, iat, iat, 0, 0, 0] -= fc[a, b, iat, :, :, :, :].sum()
    mp = np.array(masses)[np.array(types) - 1]
    return dict(fc=fc, masses=np.array(masses), m_per_atom=mp, nat=nat,
                celldm1=celldm1, types=np.array(types, dtype=int))


def read_qpoints(path: Path):
    q, w = [], []
    for ln in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        p = ln.split()
        if len(p) < 6:
            continue
        w.append(int(p[2]))
        q.append([float(x) for x in p[3:6]])
    return np.array(q), np.array(w)


def read_rates(path: Path, nb: int):
    """BTE.w 行序是 band-major（先走完一个支的所有 q），返回 (nq, nb)。"""
    a = np.loadtxt(path)
    nq = a.shape[0] // nb
    return a[:, 1].reshape(nb, nq).T


# --------------------------------------------------------------------------
# 晶体点群对称化（复刻 v2 solve_coherences 写文件前的 symmetrize_tensor）
# --------------------------------------------------------------------------
def point_group_rotations(lattice: np.ndarray, positions: np.ndarray,
                          types: np.ndarray, tol: float = 1.0e-5) -> np.ndarray:
    """由晶格与原子坐标求点群旋转矩阵（笛卡尔坐标，def = ±1）。

    参数
    ----
    lattice : (3, 3) array
        CONTROL 的晶格矩阵，列为 a1, a2, a3（与 read_control 输出一致）。
    positions : (3, nat) array
        分数坐标（CONTROL 的 positions），必须属于同一个原胞。
    types : (nat,) int array
        每个原子的物种编号（CONTROL 的 types，仅用于比较是否同类）。
    tol : float
        对称判定容差（分数/晶格单位）；默认 1e-5，与 ShengBTE v2 的 symprec 一致。

    返回
    ----
    rotations : (n_ops, 3, 3) float array
        笛卡尔旋转矩阵 R，满足 r' = R r；包含空间群所有操作（含带平移的
        非点式操作）的旋转部分。对二阶张量 κ，点群对称化为 mean(R κ Rᵀ)，
        因此不需要额外的平移信息。
    """
    A = np.asarray(lattice, dtype=float)
    X = np.asarray(positions, dtype=float) % 1.0
    typ = np.asarray(types, dtype=int).ravel()
    nat = X.shape[1]
    if typ.size != nat:
        raise ValueError("types 长度 (%d) 与原子数 (%d) 不一致" % (typ.size, nat))
    G = A.T @ A
    Ainv = np.linalg.inv(A)
    Lmax = float(np.sqrt(np.max(np.diag(G))))
    atol_len = tol * max(Lmax, 1.0)
    atol_pos = tol * max(Lmax, 1.0)

    # 候选整数列：W 的第 i 列是 a_i 在晶格基下的像，长度必须等于 |a_i|
    cols = []
    for i in range(3):
        Li = float(np.sqrt(G[i, i]))
        # |v_k| <= Li * ||Ainv[k,:]||；+2 留出边界余量
        bnd = np.ceil(Li * np.linalg.norm(Ainv, axis=1) + 1.0e-9).astype(int) + 2
        grid = itertools.product(*[range(-int(b), int(b) + 1) for b in bnd])
        ci = []
        for v in grid:
            vv = np.array(v, dtype=int)
            if abs(np.linalg.norm(A @ vv) - Li) <= atol_len:
                ci.append(vv)
        cols.append(ci)

    operations_W = []
    for v1 in cols[0]:
        for v2 in cols[1]:
            for v3 in cols[2]:
                W = np.column_stack((v1, v2, v3))
                if abs(round(float(np.linalg.det(W)))) != 1:
                    continue
                if not np.allclose(W.T @ G @ W, G, rtol=0.0,
                                   atol=tol * max(Lmax * Lmax, 1.0)):
                    continue
                w0 = W @ X[:, 0]
                mapped = False
                for j in range(nat):
                    if typ[j] != typ[0]:
                        continue
                    t = (X[:, j] - w0) % 1.0
                    Xp = (W @ X + t[:, None]) % 1.0
                    ok = True
                    for i in range(nat):
                        d = (X - Xp[:, i:i + 1] + 0.5) % 1.0 - 0.5
                        dist = np.linalg.norm(A @ d, axis=0)
                        if not np.any(dist[typ == typ[i]] <= atol_pos):
                            ok = False
                            break
                    if ok:
                        mapped = True
                        break
                if mapped:
                    operations_W.append(W)

    if not operations_W:
        raise ValueError("未找到任何晶体对称操作，请检查 CONTROL 的 lattice/positions/types")

    Ainv = np.linalg.inv(A)
    rotations = np.array([A @ W @ Ainv for W in operations_W], dtype=float)
    return rotations


def symmetrize_tensor(tensor: np.ndarray, rotations: np.ndarray) -> np.ndarray:
    """对 3×3 二阶张量按点群旋转平均：κ_sym = mean_R(R κ Rᵀ)。

    与 ShengBTE v2 `symmetrize_tensor` 一致；v2 还会额外加入 -R（时间反演），
    对二阶张量 (-R)κ(-R)ᵀ = RκRᵀ 无影响。
    """
    k = np.asarray(tensor, dtype=float)
    out = np.zeros((3, 3), dtype=float)
    for R in np.asarray(rotations, dtype=float):
        out += R @ k @ R.T
    return out / len(rotations)


# --------------------------------------------------------------------------
def build_weights(ctrl: dict, nat: int) -> dict:
    sc = ctrl["scell"]
    cell_r = ctrl["lattice"].T / BOHR2NM              # rows = a_i, bohr
    wscell = cell_r * sc[:, None]
    ms = np.array([[a, b, c] for a in range(-2, 3) for b in range(-2, 3)
                   for c in range(-2, 3) if not (a == b == c == 0)], float)
    rws = ms @ wscell
    rws2 = 0.5 * (rws ** 2).sum(1)

    r = (ctrl["lattice"] @ ctrl["positions"]).T / BOHR2NM   # (nat,3) bohr
    mg = np.array(np.meshgrid(np.arange(-2 * sc[0], 2 * sc[0] + 1),
                              np.arange(-2 * sc[1], 2 * sc[1] + 1),
                              np.arange(-2 * sc[2], 2 * sc[2] + 1),
                              indexing="ij")).reshape(3, -1).T
    out = {}
    for iat in range(nat):
        for jat in range(nat):
            rws_all = mg @ cell_r + (r[iat] - r[jat])
            ck = rws_all @ rws.T - rws2[None, :]
            inside = (ck <= 1e-6).all(axis=1)
            nreq = 1 + (np.abs(ck) < 1e-6).sum(axis=1)
            w = np.where(inside, 1.0 / nreq, 0.0)
            sel = w > 0
            m = mg[sel]
            out[(iat, jat)] = dict(w=w[sel], t=m @ cell_r,
                                   t123=((m[:, 0] % sc[0]).astype(int),
                                         (m[:, 1] % sc[1]).astype(int),
                                         (m[:, 2] % sc[2]).astype(int)))
    return out


def dyn_ddyn(q_cart_1nm, ctrl, ifc2, weights):
    nat = ifc2["nat"]
    nb = 3 * nat
    fc = ifc2["fc"]
    mm = np.sqrt(np.outer(ifc2["m_per_atom"], ifc2["m_per_atom"]))
    k = q_cart_1nm * BOHR2NM                            # 1/bohr
    dyn = np.zeros((nb, nb), complex)
    ddyn = np.zeros((nb, nb, 3), complex)
    for (iat, jat), dat in weights.items():
        t, w, (t1, t2, t3) = dat["t"], dat["w"], dat["t123"]
        f = fc[:, :, iat, jat, t1, t2, t3]
        ph = np.exp(-1j * (t @ k)) * w
        for ip in range(3):
            for jp in range(3):
                s = np.dot(f[ip, jp], ph)
                dyn[3 * iat + ip, 3 * jat + jp] += s
                ddyn[3 * iat + ip, 3 * jat + jp, :] += -1j * ((f[ip, jp] * ph) @ t)
    for iat in range(nat):
        for jat in range(nat):
            dyn[3 * iat:3 * iat + 3, 3 * jat:3 * jat + 3] /= mm[iat, jat]
            ddyn[3 * iat:3 * iat + 3, 3 * jat:3 * jat + 3, :] /= mm[iat, jat]
    return dyn, ddyn


def velocity_operator(dyn, ddyn, omegas):
    nb = len(omegas)
    _, e = np.linalg.eigh(dyn, UPLO="U")
    vop = np.zeros((3, nb, nb), complex)
    for d in range(3):
        m = e.conj().T @ ddyn[:, :, d] @ e
        for jb in range(nb):
            for ib in range(nb):
                s = omegas[ib] + omegas[jb]
                if s > 0:
                    vop[d, ib, jb] = m[ib, jb] / s
    return e, vop


def to_smooth(positions_nm, omega, e, vop):
    """positions_nm: (3, nat) 笛卡尔坐标 nm。"""
    nb = len(omega)
    nat = positions_nm.shape[1]
    diff = omega[None, :] - omega[:, None]          # [ib,jb] = w_jb - w_ib
    for d in range(3):
        w = np.zeros((nb, nb), complex)
        for iat in range(nat):
            w[3 * iat:3 * iat + 3, :] = positions_nm[d, iat] * e[3 * iat:3 * iat + 3, :]
        pos = e.conj().T @ w
        vop[d] -= 1j * diff * pos
    return vop


def bose(x):
    return 1.0 / np.expm1(x)


# --------------------------------------------------------------------------
# Non-analytic correction (复刻 v2 phonon_espresso 的 G 求和，用于 GaN 等极性材料)
# --------------------------------------------------------------------------
PI = 3.141592653589793238


def _build_zeff(born_raw, nat):
    """CONTROL 的 born(:,j,iat)=v 是第 iat 原子 Born 矩阵的第 j 列。"""
    bc = np.zeros((3, 3, nat))
    for (j, iat), v in born_raw.items():
        if 0 <= iat < nat and 0 <= j < 3:
            bc[:, j, iat] = v
    return np.transpose(bc, (2, 1, 0))


class NAC:
    def __init__(self, ctrl, ifc2, B_1nm):
        self.nat = ifc2["nat"]
        sc = ctrl["scell"]
        self.cell_g = np.asarray(B_1nm, float) * BOHR2NM       # rows b_i, 1/bohr
        self.eps = np.asarray(ctrl.get("epsilon", np.zeros((3, 3))), float).T
        self.zeff = _build_zeff(ctrl.get("born_raw", {}), self.nat)
        self.alpha = (2.0 * PI / ifc2["celldm1"]) ** 2
        self.gmax = 14.0
        self.fac = 8.0 * PI / (ctrl["volume"] / BOHR2NM ** 3)
        ncell = []
        for k in range(3):
            if sc[k] == 1:
                ncell.append(0)
            else:
                ncell.append(int(np.sqrt(self.gmax * 4 * self.alpha) /
                                     np.linalg.norm(self.cell_g[k])) + 1)
        mm = np.array(np.meshgrid(*[np.arange(-n, n + 1) for n in ncell],
                                  indexing="ij")).reshape(3, -1).T
        self.G = mm @ self.cell_g
        r = (ctrl["lattice"] @ ctrl["positions"]).T / BOHR2NM  # nat x 3, bohr
        self.rr = r[:, None, :] - r[None, :, :]
        self.active = bool(np.any(self.zeff != 0))
        self.static = np.zeros((3 * self.nat, 3 * self.nat), complex)
        if self.active:
            self._static()

    def _mask(self, g):
        geg = np.einsum("na,ab,nb->n", g, self.eps, g)
        m = (geg > 0.0) & (geg / self.alpha / 4.0 < self.gmax)
        return g[m], geg[m]

    def _static(self):
        g, geg = self._mask(self.G)
        ex = np.exp(-geg / self.alpha / 4.0) / geg
        zig = np.einsum("na,iab->nib", g, self.zeff)
        ph = np.exp(1j * np.einsum("na,ija->nij", g, self.rr))
        aux = np.einsum("njq,nij->niq", zig, ph)
        for iat in range(self.nat):
            blk = -np.einsum("n,np,nq->pq", ex, zig[:, iat, :], aux[:, iat, :])
            s0 = 3 * iat
            self.static[s0:s0 + 3, s0:s0 + 3] += blk

    def add(self, k_bohr, dyn, ddyn):
        if not self.active:
            return dyn, ddyn
        nat = self.nat
        g, geg = self._mask(self.G + k_bohr)
        dyn = dyn + self.fac * self.static
        if len(g) == 0:
            return dyn, ddyn
        ex = np.exp(-geg / self.alpha / 4.0) / geg
        zig = np.einsum("na,iab->nib", g, self.zeff)
        ph = np.exp(1j * np.einsum("na,ija->nij", g, self.rr))
        dyn_b = np.einsum("n,nip,njq,nij->ipjq", ex, zig, zig, ph)
        dyn = dyn + self.fac * dyn_b.reshape(3 * nat, 3 * nat)
        dgeg = np.einsum("da,na->nd", self.eps + self.eps.T, g)
        corr = dgeg / self.alpha / 4.0 + dgeg / geg[:, None]
        for d in range(3):
            t1 = np.einsum("n,nij,njq,ip->ipjq", ex, ph, zig, self.zeff[:, d, :])
            t2 = np.einsum("n,nij,nip,jq->ipjq", ex, ph, zig, self.zeff[:, d, :])
            c = 1j * self.rr[None, :, :, d] - corr[:, None, None, d]
            t3 = np.einsum("n,nij,nip,njq->ipjq", ex, ph * c, zig, zig)
            ddyn[:, :, d] += self.fac * (t1 + t2 + t3).reshape(3 * nat, 3 * nat)
        return dyn, ddyn

# --------------------------------------------------------------------------
def locate(d: Path, name: str) -> Path:
    """在 case 根目录或其温度子目录（如 T300K/）中定位输入文件。"""
    p = d / name
    if p.exists():
        return p
    for sub in sorted(d.iterdir()):
        if sub.is_dir() and (sub / name).exists():
            return sub / name
    return p


def _nint(x: float) -> int:
    """Fortran NINT for positive values (round half away from zero)."""
    return int(np.floor(float(x) + 0.5))


def rate_path(d: Path, T: float, n_temperatures: int) -> Path:
    """BTE.w path for temperature T (ShengBTE writes T<T>K/BTE.w)."""
    p = d / ("T%dK" % _nint(T)) / "BTE.w"
    if p.is_file():
        return p
    if n_temperatures == 1:
        q = locate(d, "BTE.w")
        if q.is_file():
            return q
    raise FileNotFoundError(
        "missing BTE.w for T=%.1f K: expected %s" % (float(T), p))


def compute_temperatures(d, verbose: bool = True) -> list:
    """对 ShengBTE 运行目录中 CONTROL 指定的每个温度后处理，返回结果列表。"""
    import time as _time
    t_all = _time.perf_counter()
    d = Path(d)
    ctrl = read_control(locate(d, "CONTROL"))
    ifc2 = read_ifc2(locate(d, "espresso.ifc2"), ctrl["scell"])
    nat, nb = ifc2["nat"], 3 * ifc2["nat"]
    qfrac, neq = read_qpoints(locate(d, "BTE.qpoints"))
    B = np.loadtxt(locate(d, "BTE.ReciprocalLatticeVectors"))  # rows = b_i, nm^-1
    kcart = qfrac @ B
    weights = build_weights(ctrl, nat)
    nac = NAC(ctrl, ifc2, B)
    mm = np.sqrt(np.outer(ifc2["m_per_atom"], ifc2["m_per_atom"]))
    mm_blk = np.kron(mm, np.ones((3, 3)))
    types = ctrl.get("types", None)
    if types is None or len(types) != nat or np.all(types == 0):
        types = ifc2["types"]
    rotations = point_group_rotations(ctrl["lattice"], ctrl["positions"], types)
    if verbose:
        print("[nac] %s (|zeff|max = %.3f)" % ("ON" if nac.active else "OFF",
                                               np.abs(nac.zeff).max()))
        print("[sym] point-group rotations: %d" % len(rotations))

    omega = np.zeros((len(qfrac), nb))
    vop_all = np.zeros((len(qfrac), 3, nb, nb), complex)
    vdiag = np.zeros((len(qfrac), 3, nb))
    for iq in range(len(qfrac)):
        dyn, ddyn = dyn_ddyn(kcart[iq], ctrl, ifc2, weights)
        if nac.active:
            dyn = dyn * mm_blk
            ddyn = ddyn * mm_blk[:, :, None]
            dyn, ddyn = nac.add(kcart[iq] * BOHR2NM, dyn, ddyn)
            dyn = dyn / mm_blk
            ddyn = ddyn / mm_blk[:, :, None]
        w2, e = np.linalg.eigh(dyn, UPLO="U")
        om = np.sign(w2) * np.sqrt(np.abs(w2))
        e, V = velocity_operator(dyn, ddyn, om)
        for dd in range(3):
            M = e.conj().T @ ddyn[:, :, dd] @ e
            vdiag[iq, dd] = np.real(np.diag(M)) / (2 * om)
        # 与 v2 的 to_smooth_convention 同序：先把投影项换成 km/s 单位，
        # 再用 rad/ps 的频率与 nm 的坐标做 B - [H, R] 变换
        V *= TO_THZ * BOHR2NM
        om *= TO_THZ
        V = to_smooth(ctrl["lattice"] @ ctrl["positions"], om, e, V)
        omega[iq] = om
        vop_all[iq] = V

    vdiag *= TO_THZ * BOHR2NM

    # ---- 自检 1：频率 ----
    omega_err = None
    omega_max_ref = None
    try:
        om_ref = np.loadtxt(locate(d, "BTE.omega")).reshape(-1, nb)
        omega_err = float(np.abs(omega - om_ref).max())
        omega_max_ref = float(om_ref.max())
        if verbose:
            print("[check] omega max|diff| = %.4f rad/ps  (max ref %.2f)"
                  % (omega_err, omega_max_ref))
    except Exception as exc:
        if verbose:
            print("[check] BTE.omega 未读:", exc)
    # ---- 自检 2：对角群速度 ----
    v_med = v_p95 = None
    try:
        v_ref = np.loadtxt(locate(d, "BTE.v"))
        vr = v_ref.reshape(nb, len(qfrac), 3).transpose(1, 0, 2)  # band-major
        err = np.abs(vdiag.transpose(0, 2, 1) - vr)
        v_med = float(np.median(err))
        v_p95 = float(np.percentile(err, 95))
        if verbose:
            print("[check] v_diag median|diff| = %.4e, p95 = %.4e nm/ps"
                  % (v_med, v_p95))
    except Exception as exc:
        if verbose:
            print("[check] BTE.v 未读:", exc)

    # ---- 相干项（逐温度） ----
    temps = ctrl["temperatures"]
    results = []
    for T in temps:
        T = float(T)
        ts = _time.perf_counter()
        rates = read_rates(rate_path(d, T, len(temps)), nb)
        tot = np.zeros((3, 3))
        xtal = HBAR / KB / T * omega
        wt = np.zeros_like(omega)
        pos = omega > 0
        wt[pos] = omega[pos] * bose(xtal[pos]) * (bose(xtal[pos]) + 1.0)
        for ll in range(1, len(qfrac)):          # iq==1 (Γ) 跳过
            om = omega[ll]
            for jb in range(nb):
                if om[jb] <= 0:
                    continue
                for ib in range(nb):
                    if om[ib] <= 0:
                        continue
                    if abs(om[ib] - om[jb]) < 1e-4:
                        continue
                    gs = rates[ll, ib] + rates[ll, jb]
                    pref = neq[ll] * 0.5 * (om[ib] + om[jb]) * (wt[ll, ib] + wt[ll, jb]) * \
                           gs / (4.0 * (om[ib] - om[jb]) ** 2 + gs ** 2)
                    V = vop_all[ll]
                    for d1 in range(3):
                        for d2 in range(3):
                            tot[d1, d2] += pref * np.real(V[d1, ib, jb] * V[d2, jb, ib])
        sum_time = _time.perf_counter() - ts
        kappa_raw = 1e21 * HBAR ** 2 * tot / (KB * T ** 2 * ctrl["volume"] * ctrl["nq_total"])
        kappa = symmetrize_tensor(kappa_raw, rotations)
        trace3 = float(np.trace(kappa) / 3.0)
        if verbose:
            if len(temps) > 1:
                print("\n=== T = %.1f K ===" % T)
            print("coherence sum: %.3f s" % sum_time)
            print("\nCOH raw tensor (W/mK):")
            print(kappa_raw)
            print("COH symmetrized tensor (W/mK):")
            print(kappa)
            print("COH xx = %.7f" % kappa[0, 0])
            print("COH yy = %.7f" % kappa[1, 1])
            print("COH zz = %.7f" % kappa[2, 2])
        results.append(dict(
            dir=str(d), nat=nat, nb=nb, n_qirr=len(qfrac), nq_total=ctrl["nq_total"],
            T=T, nac=bool(nac.active), volume=float(ctrl["volume"]),
            kappa=kappa, kappa_raw=kappa_raw, trace3=trace3,
            diag=[float(kappa[i, i]) for i in range(3)],
            diag_raw=[float(kappa_raw[i, i]) for i in range(3)],
            hex_xxyy=float(0.5 * (kappa[0, 0] + kappa[1, 1])),
            hex_zz=float(kappa[2, 2]),
            sym_ops=int(len(rotations)),
            zeff_max=float(np.abs(nac.zeff).max()),
            omega_maxdiff=omega_err, omega_max_ref=omega_max_ref,
            v_median_diff=v_med, v_p95_diff=v_p95,
            sum_time_s=sum_time, wall_time_s=_time.perf_counter() - t_all,
        ))
    return results


def compute(d, verbose: bool = True) -> dict:
    """向后兼容接口：返回单温度结果；多温度时返回第一个温度的结果。"""
    return compute_temperatures(d, verbose=verbose)[0]


def _fortran_e14_5(x: float) -> str:
    """Format a float like Fortran E14.5 (e.g. 0.39928E-01, 0.00000E+00)."""
    x = float(x)
    if not np.isfinite(x):
        return f"{str(x):>14}"[:14]
    if x == 0.0:
        return "0.00000E+00".rjust(14)
    sign = "-" if x < 0 else ""
    mant, exp = f"{abs(x):.4E}".split("E")
    digits = mant.replace(".", "")
    exp10 = int(exp) + 1
    return f"{sign}0.{digits}E{exp10:+03d}".rjust(14)


def format_kappa_v2_line(T: float, kappa: np.ndarray) -> str:
    """One line in ShengBTE v2.0.0 BTE.KappaTensorVsT_COH format: (F7.1,9E14.5)."""
    vals = np.asarray(kappa, dtype=float).reshape(-1, order="F")
    return f"{float(T):7.1f}" + "".join(_fortran_e14_5(v) for v in vals)


def build_record(results, total_wall_s=None) -> str:
    """Traceable run record written to Record.txt (one section per temperature)."""
    if isinstance(results, dict):
        results = [results]
    results = sorted(results, key=lambda r: float(r["T"]))
    first = results[0]
    d = Path(first["dir"]).resolve()
    lines = [
        "Wigner COH post-processing record",
        f"directory: {d}",
        "temperatures (K): " + " ".join(f"{float(r['T']):g}" for r in results),
        f"n_qirr: {first['n_qirr']}",
        f"n_q_total: {first['nq_total']}",
        f"volume (nm^3): {first['volume']:.8f}",
        "[nac] %s (|zeff|max = %.3f)" % ("ON" if first["nac"] else "OFF",
                                         first["zeff_max"]),
        "[sym] point-group rotations: %d" % first["sym_ops"],
    ]
    if first.get("omega_maxdiff") is not None:
        lines.append("[check] omega max|diff| = %.4f rad/ps  (max ref %.2f)"
                     % (first["omega_maxdiff"], first["omega_max_ref"]))
    else:
        lines.append("[check] omega: not available (BTE.omega not found)")
    if first.get("v_median_diff") is not None:
        lines.append("[check] v_diag median|diff| = %.4e, p95 = %.4e nm/ps"
                     % (first["v_median_diff"], first["v_p95_diff"]))
    else:
        lines.append("[check] v_diag: not available (BTE.v not found)")
    for res in results:
        kappa_raw = np.asarray(res["kappa_raw"])
        kappa = np.asarray(res["kappa"])
        lines += [
            "",
            "=== T = %.1f K ===" % float(res["T"]),
            "coherence sum: %.3f s" % res["sum_time_s"],
            "COH raw tensor (W/mK):",
            np.array2string(kappa_raw, precision=8, suppress_small=False),
            "COH symmetrized tensor (W/mK):",
            np.array2string(kappa, precision=8, suppress_small=False),
            "",
            "COH xx = %.7f W/mK" % kappa[0, 0],
            "COH yy = %.7f W/mK" % kappa[1, 1],
            "COH zz = %.7f W/mK" % kappa[2, 2],
        ]
    lines.append("")
    lines.append("total wall time: %.3f s" % (total_wall_s if total_wall_s is not None
                                              else first["wall_time_s"]))
    return "\n".join(lines) + "\n"


def write_outputs(d, results, total_wall_s=None) -> None:
    """Write BTE.KappaTensorVsT_COH_Process (one line per T) and Record.txt."""
    if isinstance(results, dict):
        results = [results]
    results = sorted(results, key=lambda r: float(r["T"]))
    d = Path(d)
    content = "".join(format_kappa_v2_line(r["T"], r["kappa"]) + "\n"
                      for r in results)
    (d / "BTE.KappaTensorVsT_COH_Process").write_text(content, encoding="utf-8")
    (d / "Record.txt").write_text(build_record(results, total_wall_s), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description="从 ShengBTE 既有输出后处理 Wigner COH")
    ap.add_argument("case_dir", nargs="?", default=".",
                    help="ShengBTE 运行/输出目录（默认当前目录）；逐温度读取 T<T>K/BTE.w")
    args = ap.parse_args()
    d = Path(args.case_dir)
    import time as _time
    t0 = _time.perf_counter()
    results = compute_temperatures(d, verbose=False)
    write_outputs(d, results, total_wall_s=_time.perf_counter() - t0)


if __name__ == "__main__":
    main()
