# shengbte-coh

**从 ShengBTE 旧版（< v2.0.0）的既有输出，直接后处理得到 Wigner 相干热导率（COH），无需重新执行 ShengBTE 计算。**  
**Compute Wigner coherent thermal conductivity (COH) by post-processing existing ShengBTE (< v2.0.0) outputs — no ShengBTE rerun required.**

[简体中文](#简体中文) · [English](#english)

---

## 简体中文

### 适用场景

适用场景：已用 ShengBTE（v2 之前不支持 Wigner 相干项的版本，或 FourPhonon 版本 ShengBTE）算过 RTA / CONV 热导率，`CONTROL`、`espresso.ifc2`、`BTE.qpoints`、`BTE.w` 等文件仍在，需要补算 Wigner 相干项。

### 脚本逻辑

脚本参考了 ShengBTE v2.0.0 的 `wigner=.TRUE.` 计算路径，主要步骤如下：

1. **动力学矩阵与速度算符**（`espresso.ifc2`、`CONTROL`、`BTE.qpoints`）

```text
D_{κα,κ'β}(q) = 1/√(m_κ m_κ') Σ_R Φ_{αβ}(κ,κ';R) e^{i q·R}
V_{ss'}^{α}(q) = <e_s(q)| ∂D/∂q_α |e_{s'}(q)> / (ω_s + ω_{s'})
```

倒空间求和采用 Wigner-Seitz 权重（`build_weights`），速度算符再做相位平滑修正（`to_smooth`）：

```text
V_{ss'}^{α} <- V_{ss'}^{α} - i (ω_{s'} - ω_s) (e_s† R_α e_{s'})
```

2. **非解析修正 NAC**（极性材料）

按 `CONTROL` 中的 Born 有效电荷自动开关：任一 `born` 分量非零时开启（如 GaN），全为零时关闭。复刻 v2 的 Ewald/G 求和，在 `D(q)` 与 `∂D/∂q` 中加入长程静电项以及 G=0 的静态自项（`alpha = (2π/celldm(1))²`，`gmax = 14`）：

```text
ΔD^{NAC}_{κα,κ'β}(q) ∝ Σ_G [(q+G)·Z*_κ]_α [(q+G)·Z*_{κ'}]_β
    × exp[−(q+G)·ε∞·(q+G)/(4α)] / [(q+G)·ε∞·(q+G)] · e^{i(q+G)·(r_κ − r_κ')}
```

3. **Wigner 相干项**（`compute_kappa_coherences` 与 `in_si_units`）

```text
κ^{COH}_{αβ} = 10^21 ħ²/(k_B T² V N_q) Σ_q w_q Σ_{s,s'} (ω_s + ω_{s'})/2
              × [w_s + w_{s'}] × Γ_{ss'} / [4(ω_s - ω_{s'})² + Γ_{ss'}²]
              × Re[V_{ss'}^α V_{s's}^β]
```

其中 `w_s = ω_s n_s(n_s + 1)`，`Γ_{ss'} = Γ_s + Γ_{s'}` 由 `BTE.w` 的零阶散射率给出，`w_q` 为 `BTE.qpoints` 第 3 列的 `n_equivalent`，`N_q = ngrid_1 · ngrid_2 · ngrid_3`；Γ 点的 q 以及 `|ω_s − ω_{s'}| < 10⁻⁴` 的简并对在求和中跳过。结果由 `in_si_units` 换算到 W/mK。

4. **按晶体点群做张量对称化**（`symmetrize_tensor`）

```text
κ^{sym} = (1/|P|) Σ_{R ∈ P} R κ^{COH} R^T
```

点群旋转由 `CONTROL` 中的晶格、原子位置和 `types` 自动识别（`point_group_rotations`）：如 Si 为 48 个，六方 GaN / TaN 为 12 个。

### 安装

需要满足 Python ≥ 3.8 与 NumPy。

```bash
git clone https://github.com/Zxy-1104/shengbte-coh.git
cd shengbte-coh
pip install -r requirements.txt
# 可选：安装命令行入口 shengbte-coh / shengbte-coh-batch
pip install .
```

### 输入文件

将下列文件放在**同一个目录**中即可（不要求 UQ 目录结构）：

| 文件 | 说明 |
|---|---|
| `CONTROL` | ShengBTE 控制文件：提供 `lfactor`、`lattvec`、原子位置、`types`、`scell`、`ngrid`、温度 `T`、`epsilon` 与 `born` 等信息 |
| `espresso.ifc2` | QE `q2r` 格式二阶力常数（`T` 或 `F` Born 块均可）：用于构造动力学矩阵和速度算符；phonopy 格式可先用 [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) 转换 |
| `BTE.qpoints` | 不可约 q 点列表：第 3 列为 `n_equivalent` 权重，第 4–6 列为分数坐标 |
| `BTE.w` | 零阶总散射率（band-major）：提供 Wigner 相干项中的声子线宽/散射率 |
| `BTE.ReciprocalLatticeVectors` | 倒格矢（行 = b₁, b₂, b₃，nm⁻¹）：用于 q 路径与 NAC |
| `BTE.omega` | 可选：ShengBTE 输出的声子频率，用于对脚本计算的频率做自检 |
| `BTE.v` | 可选：ShengBTE 输出的群速度，用于对速度算符的对角元做自检 |

文件也可位于 `T300K/` 等温度子目录，脚本会自动查找。若目录中还有 `BTE.KappaTensorVsT_COH`（v2 的参考输出），脚本不会读取，仅可用于人工对照。

### 快速开始

将上表文件放在同一目录后，进入该目录运行（`coh.py` 使用仓库中的路径，或直接复制到此目录）：

```bash
cd /path/to/your_directory
python /path/to/coh.py              # 默认处理当前目录（.）
python /path/to/coh.py --quiet      # 仅输出一行 JSON，便于程序解析
```

也可以指定任意目录：

```bash
python /path/to/coh.py /path/to/your_directory
```

单目录运行会在终端打印对称化后的 3×3 张量、`trace/3` 各向同性值与分量结果，单位均为 W/mK。

批量处理根目录下的多个子目录（每个子目录中放齐上表文件；支持多进程）：

```bash
python /path/to/batch_coh.py /path/to/root -o coh_results.csv --pattern 'case_*' --jobs 4
```

`--pattern` 默认为 `case_*`，可改为任意通配符（如 `'*'`）。输出的 CSV 逐子目录一行，包含：

- `coh_trace3`：张量迹/3（立方材料直接使用；也是验证时的标量值）
- `coh_xx, coh_xy, coh_xz, coh_yy, coh_yz, coh_zz`：**已做点群对称化**的张量分量（W/mK）；立方材料 `xx=yy=zz=trace3`、非对角≈0；六方材料 `xx=yy`、`zz` 为两个独立主值
- `hex_xxyy, hex_zz`：六方（c 轴沿 z）常用两个分量（立方/六方都与已对称化对角值一致）
- `sym_ops`：识别到的点群/空间群旋转操作数（Si 48，GaN 12）
- `nac`：NAC 开关（由 Born 电荷自动判定）
- `n_qirr`、`T`、`omega_maxdiff`、`v_median_diff`、`sum_time_s`、`wall_time_s`
- `ok`、`error`：失败项不会中断批处理，会记录原因

完整字段、算法说明、排查与面向自动化的清单见 [`POSTPROCESS.md`](POSTPROCESS.md)。

### 验证

与 ShengBTE v2.0.0 写出的 `BTE.KappaTensorVsT_COH`（九分量，已点群对称化）对比：

| 算例 | 本仓库点群对称化张量 | v2.0.0 参考 | 备注 |
|---|---|---|---|
| Si 8³ | diag = `0.0399280 × 3`，非对角≈0 | `0.039928 × 3` | 九分量最大差 3.3×10⁻⁸ |
| Si 24³ | diag = `0.0937007 × 3` | `0.093700 × 3` | v2 文本仅 6 位有效数字，最大差 7.4×10⁻⁷ |
| GaN 16³（NAC 开） | diag = `0.0509251, 0.0509251, 0.0198730` | `0.050925, 0.050925, 0.019873` | 最大差 1.2×10⁻⁷ |

`tests/` 下附带两个最小验证数据（Si 8³、GaN 16³），可直接跑回归测试：

```bash
python -m unittest discover -s tests -v
```

150 例 Si 实际批量后处理（ngrid 12–28，300 K）实测：4–6 进程总耗时约 45–65 s；150 例全部成功，`trace/3` 均值 0.079336、中位数 0.079398、范围 0.034376–0.171667 W/mK，自检 `omega_maxdiff` ≤ 0.00194 rad/ps。

### 仓库结构

```text
.
├── coh.py                  # 单目录后处理核心（也可 import 作为库）
├── batch_coh.py            # 批量遍历并汇总 CSV（多进程）
├── README.md               # 中英双语说明（页内锚点切换）
├── POSTPROCESS.md          # 详细使用说明 / 输入格式 / 排查 / AI 清单
├── requirements.txt
├── pyproject.toml
├── examples/
│   ├── run_single.sh
│   └── run_batch.sh
├── tests/
│   ├── test_coh.py
│   └── data/{si8,gan16}/    # 最小验证数据（含 v2 参考 COH 文件）
├── LICENSE
└── .github/workflows/ci.yml
```

### 限制与注意

- **仅支持 `espresso.ifc2`**（QE 格式）；phonopy 力常数可用配套转换器 [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) 先将 `FORCE_CONSTANTS` / `FORCE_CONSTANTS_2ND` 转为 QE ifc2，再交给本工具后处理。若仍希望直接读取 phonopy 格式，也可自行扩展 `read_ifc2` 读取分支。
- **`CONTROL` 中每个温度一个值**：多温度结果需对每个温度目录分别运行。
- 脚本不重新求解三声子散射矩阵元，也不重新迭代 BTE；如果原输出没有 `BTE.w` 或零阶速率缺失，无法靠本工具补出。
- 点群识别使用 `CONTROL` 的晶格/位置/`types`，容差默认 `1e-5`，适用于充分弛豫的标准晶体结构；高度畸变或坐标不全的输入请先检查 `sym_ops` 是否合理（可用 `BTE.omega`/`BTE.v` 自检辅助判断）。
- 不支持非谐性之外的其他热导机制（如电子热导、边界/纳米线散射等），COH 仅对应 Wigner 体相相干项。

### 引用与致谢

本项目的公式与输出格式对照 ShengBTE v2.0.0 源码中的 `compute_kappa_coherences`、`compute_velocity_operator`、`phonon_espresso`、`solve_coherences` 与 `symmetrize_tensor` 实现。使用 ShengBTE 计算请引用 ShengBTE 原始文献。

### 许可证

[MIT](LICENSE)（如用于课题组/公开仓库，可将版权人改为实际作者/单位）。

[↑ 返回顶部](#shengbte-coh)

---

## English

### Use case

You have already calculated RTA / CONV thermal conductivity with ShengBTE (versions before Wigner coherence support, or FourPhonon ShengBTE), and the files `CONTROL`, `espresso.ifc2`, `BTE.qpoints`, `BTE.w`, etc. are still available; you now need to add the Wigner coherence term.

### Calculation logic

The script follows the ShengBTE v2.0.0 `wigner=.TRUE.` calculation path:

1. **Dynamical matrix and velocity operator** (`espresso.ifc2`, `CONTROL`, `BTE.qpoints`)

```text
D_{κα,κ'β}(q) = 1/√(m_κ m_κ') Σ_R Φ_{αβ}(κ,κ';R) e^{i q·R}
V_{ss'}^{α}(q) = <e_s(q)| ∂D/∂q_α |e_{s'}(q)> / (ω_s + ω_{s'})
```

The reciprocal-space sum uses Wigner-Seitz weights (`build_weights`), and the velocity operator is corrected by phase smoothing (`to_smooth`):

```text
V_{ss'}^{α} <- V_{ss'}^{α} - i (ω_{s'} - ω_s) (e_s† R_α e_{s'})
```

2. **Non-analytical correction (NAC)** for polar materials

Switched on/off automatically according to the Born effective charges in `CONTROL`: enabled when any `born` component is non-zero (e.g. GaN), disabled when all are zero. It reproduces the v2 Ewald/G sum by adding long-range electrostatic terms and the G=0 static self-term to both `D(q)` and `∂D/∂q` (`alpha = (2π/celldm(1))²`, `gmax = 14`):

```text
ΔD^{NAC}_{κα,κ'β}(q) ∝ Σ_G [(q+G)·Z*_κ]_α [(q+G)·Z*_{κ'}]_β
    × exp[−(q+G)·ε∞·(q+G)/(4α)] / [(q+G)·ε∞·(q+G)] · e^{i(q+G)·(r_κ − r_κ')}
```

3. **Wigner coherence term** (`compute_kappa_coherences` and `in_si_units`)

```text
κ^{COH}_{αβ} = 10^21 ħ²/(k_B T² V N_q) Σ_q w_q Σ_{s,s'} (ω_s + ω_{s'})/2
              × [w_s + w_{s'}] × Γ_{ss'} / [4(ω_s - ω_{s'})² + Γ_{ss'}²]
              × Re[V_{ss'}^α V_{s's}^β]
```

Here `w_s = ω_s n_s(n_s + 1)`, `Γ_{ss'} = Γ_s + Γ_{s'}` comes from the zero-order scattering rates in `BTE.w`, `w_q` is the `n_equivalent` weight in column 3 of `BTE.qpoints`, and `N_q = ngrid_1 · ngrid_2 · ngrid_3`. The Γ-point q and degenerate pairs with `|ω_s − ω_{s'}| < 10⁻⁴` are skipped in the sum. `in_si_units` converts the result to W/mK.

4. **Point-group tensor symmetrization** (`symmetrize_tensor`)

```text
κ^{sym} = (1/|P|) Σ_{R ∈ P} R κ^{COH} R^T
```

Point-group rotations are detected automatically from the lattice, atomic positions, and `types` in `CONTROL` (`point_group_rotations`): 48 operations for Si and 12 for hexagonal GaN / TaN.

### Installation

Requires Python ≥ 3.8 and NumPy.

```bash
git clone https://github.com/Zxy-1104/shengbte-coh.git
cd shengbte-coh
pip install -r requirements.txt
# Optional: install CLI entry points shengbte-coh / shengbte-coh-batch
pip install .
```

### Input files

Place the following files in **one directory** (no UQ directory layout is required):

| File | Description |
|---|---|
| `CONTROL` | ShengBTE control file: provides `lfactor`, `lattvec`, atomic positions, `types`, `scell`, `ngrid`, temperature `T`, `epsilon`, and `born` |
| `espresso.ifc2` | Second-order force constants in QE `q2r` format (`T` or `F` Born block): used to build the dynamical matrix and velocity operator; phonopy format can be converted first with [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) |
| `BTE.qpoints` | Irreducible q-point list: column 3 is the `n_equivalent` weight, columns 4–6 are fractional coordinates |
| `BTE.w` | Zero-order total scattering rates (band-major): provide the phonon linewidths/scattering rates in the Wigner coherence term |
| `BTE.ReciprocalLatticeVectors` | Reciprocal lattice vectors (rows = b₁, b₂, b₃, nm⁻¹): used for q vectors and NAC |
| `BTE.omega` | Optional: phonon frequencies from ShengBTE, used to self-check the frequencies computed by the script |
| `BTE.v` | Optional: group velocities from ShengBTE, used to self-check the diagonal elements of the velocity operator |

Files may also be inside a temperature subdirectory such as `T300K/`; the script locates them automatically. If the directory also contains `BTE.KappaTensorVsT_COH` (v2 reference output), the script does not read it; it can be used for manual comparison.

### Quick start

After placing the files above in one directory, enter that directory and run (use the path to `coh.py` from the repository, or copy `coh.py` into this directory):

```bash
cd /path/to/your_directory
python /path/to/coh.py              # processes the current directory (.) by default
python /path/to/coh.py --quiet      # one-line JSON for programmatic parsing
```

Or pass any directory explicitly:

```bash
python /path/to/coh.py /path/to/your_directory
```

A single-directory run prints the symmetrized 3×3 tensor, `trace/3` isotropic value, and component results in the terminal (all in W/mK).

Batch-process multiple subdirectories under a root directory (each subdirectory must contain the files above; multi-process):

```bash
python /path/to/batch_coh.py /path/to/root -o coh_results.csv --pattern 'case_*' --jobs 4
```

`--pattern` defaults to `case_*` and accepts any glob pattern (e.g. `'*'`). The output CSV has one row per subdirectory and includes:

- `coh_trace3`: trace of the tensor divided by 3 (directly usable for cubic materials; also the scalar used in validation)
- `coh_xx, coh_xy, coh_xz, coh_yy, coh_yz, coh_zz`: **point-group-symmetrized** tensor components (W/mK); for cubic materials `xx=yy=zz=trace3` and off-diagonals ≈ 0; for hexagonal materials `xx=yy` and `zz` are the two independent principal values
- `hex_xxyy, hex_zz`: the two common hexagonal components (c axis along z; both agree with the symmetrized diagonal entries)
- `sym_ops`: number of detected point-group/space-group rotations (Si 48, GaN 12)
- `nac`: NAC switch (determined automatically from Born charges)
- `n_qirr`, `T`, `omega_maxdiff`, `v_median_diff`, `sum_time_s`, `wall_time_s`
- `ok`, `error`: failed entries do not interrupt the batch; the reason is recorded

See [`POSTPROCESS.md`](POSTPROCESS.md) for the full field list, algorithm details, troubleshooting, and an AI-oriented checklist (in Chinese).

### Validation

Compared with `BTE.KappaTensorVsT_COH` (nine components, point-group-symmetrized) written by ShengBTE v2.0.0:

| Example | Point-group-symmetrized tensor (this repo) | v2.0.0 reference | Notes |
|---|---|---|---|
| Si 8³ | diag = `0.0399280 × 3`, off-diagonal ≈ 0 | `0.039928 × 3` | max absolute difference over nine components 3.3×10⁻⁸ |
| Si 24³ | diag = `0.0937007 × 3` | `0.093700 × 3` | v2 text output has only 6 significant digits; max difference 7.4×10⁻⁷ |
| GaN 16³ (NAC on) | diag = `0.0509251, 0.0509251, 0.0198730` | `0.050925, 0.050925, 0.019873` | max difference 1.2×10⁻⁷ |

Two minimal validation datasets (Si 8³, GaN 16³) are included under `tests/`; run the regression tests with:

```bash
python -m unittest discover -s tests -v
```

Measured on 150 Si batches (ngrid 12–28, 300 K): total wall time about 45–65 s with 4–6 processes; 150/150 succeeded. `trace/3`: mean 0.079336, median 0.079398, range 0.034376–0.171667 W/mK; self-check `omega_maxdiff` ≤ 0.00194 rad/ps.

### Repository layout

```text
.
├── coh.py                  # Single-directory post-processing core (also importable as a library)
├── batch_coh.py            # Batch traversal and CSV aggregation (multi-process)
├── README.md               # Bilingual README (Chinese / English, in-page anchors)
├── POSTPROCESS.md          # Detailed guide / input formats / troubleshooting / AI checklist (Chinese)
├── requirements.txt
├── pyproject.toml
├── examples/
│   ├── run_single.sh
│   └── run_batch.sh
├── tests/
│   ├── test_coh.py
│   └── data/{si8,gan16}/    # Minimal validation data (with v2 reference COH files)
├── LICENSE
└── .github/workflows/ci.yml
```

### Limitations and notes

- **Only `espresso.ifc2`** (QE format) is supported; phonopy force constants can be converted to QE ifc2 first with [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter), then post-processed here. Alternatively, add a phonopy reader branch to `read_ifc2`.
- **`CONTROL` holds one temperature value**: for multi-temperature results, run on each temperature directory separately.
- The script does not re-solve three-phonon scattering matrix elements or re-iterate the BTE; if `BTE.w` (zero-order rates) is missing from the original output, this tool cannot reconstruct it.
- Point-group detection uses lattice/positions/`types` in `CONTROL` with default tolerance `1e-5`, suitable for well-relaxed standard crystal structures; for heavily distorted or incomplete coordinates, check whether `sym_ops` is reasonable (use `BTE.omega`/`BTE.v` self-checks).
- Thermal-transport mechanisms other than anharmonic phonon scattering (e.g., electronic thermal conductivity, boundary/nanowire scattering) are not included; COH refers only to the bulk Wigner coherence term.

### Citation and acknowledgements

The formulas and output format follow the ShengBTE v2.0.0 source implementations `compute_kappa_coherences`, `compute_velocity_operator`, `phonon_espresso`, `solve_coherences`, and `symmetrize_tensor`. If you use ShengBTE for calculations, please cite the original ShengBTE publications.

### License

[MIT](LICENSE) (for group or public use, replace the copyright holder with the actual author/institution).

[↑ Back to top](#shengbte-coh)
