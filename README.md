# shengbte-coh

**基于不支持 Wigner 相干项的 ShengBTE 旧版（< v2.0.0），直接后处理得到 Wigner 相干热导率（COH），无需重新执行 ShengBTE 计算。**  
**Post-process existing outputs from legacy ShengBTE (< v2.0.0, without Wigner coherence support) to obtain the Wigner coherent thermal conductivity (COH) without rerunning ShengBTE.**

[简体中文](#简体中文) · [English](#english)

---

## 简体中文

### 适用场景

已用 ShengBTE（v2 之前不支持 Wigner 相干项的版本，或 FourPhonon 版本 ShengBTE）算过 RTA / CONV 热导率，`CONTROL`、`espresso.ifc2`、`BTE.qpoints`、`BTE.w` 等文件仍在，需要补算 Wigner 相干项。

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

点群旋转由 `CONTROL` 中的晶格、原子位置和 `types` 自动识别（`point_group_rotations`）：如 Si 为 48 个，六方 GaN 为 12 个。

### 安装

需要满足 Python ≥ 3.8 与 NumPy。

```bash
git clone https://github.com/Zxy-1104/shengbte-coh.git
cd shengbte-coh
pip install -r requirements.txt
# 可选：安装命令行入口 shengbte-coh
pip install .
```

### 输入文件

将下列文件放在**同一个目录**中即可：

| 文件 | 说明 |
|---|---|
| `CONTROL` | ShengBTE 控制文件：提供 `lfactor`、`lattvec`、原子位置、`types`、`scell`、`ngrid`、`epsilon` 与 `born` 等信息；温度由 `T` 或 `T_min` / `T_max` / `T_step` 给出 |
| `espresso.ifc2` | QE `q2r` 格式二阶力常数（`T` 或 `F` Born 块均可）：用于构造动力学矩阵和速度算符；phonopy 格式可先用 [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) 转换 |
| `BTE.qpoints` | 不可约 q 点列表：第 3 列为 `n_equivalent` 权重，第 4–6 列为分数坐标 |
| `BTE.w` | 零阶总散射率（band-major）：提供 Wigner 相干项中的声子线宽/散射率；多温度时位于 `T<T>K/BTE.w`（如 `T300K/BTE.w`） |
| `BTE.ReciprocalLatticeVectors` | 倒格矢（行 = b₁, b₂, b₃，nm⁻¹）：用于 q 路径与 NAC |
| `BTE.omega` | 可选：ShengBTE 输出的声子频率，用于对脚本计算的频率做自检 |
| `BTE.v` | 可选：ShengBTE 输出的群速度，用于对速度算符的对角元做自检 |

脚本可直接在 ShengBTE 运行目录中运行：会在当前目录及其 `T300K/` 等温度子目录中查找所需文件。若 `CONTROL` 用 `T_min` / `T_max` / `T_step` 定义了多个温度，脚本按 ShengBTE 规则（`T<T>K`，`<T>` 为四舍五入整数）逐温度读取对应的 `BTE.w` 并分别计算 COH。

### 快速开始

将上表文件放在同一目录（可直接使用 ShengBTE 运行目录），执行：

```bash
python /path/to/coh.py /path/to/your_directory
```

运行结束后终端不输出内容，结果写入该目录下的两个文件：

| 输出文件 | 内容 |
|---|---|
| `BTE.KappaTensorVsT_COH_Process` | 后处理得到的 COH 热导率张量，格式与 ShengBTE v2.0.0 的 `BTE.KappaTensorVsT_COH` 完全一致：每个温度一行（按温度升序），温度 + 9 个 `E14.5` 分量（W/mK，Fortran 列序） |
| `Record.txt` | 运行记录：`nac`、点群旋转数、频率/速度自检，以及每个温度的未对称化/对称化张量、`COH xx`、`COH yy`、`COH zz` 与耗时 |


### 验证

后处理与 ShengBTE v2.0.0 结果对比：

| 算例 | 后处理结果 | v2.0.0 结果 |
|---|---|---|
| Si（ngrid=8 8 8） | diag = 0.0399280 0.0399280 0.0399280，time=0.4 s | diag = 0.0399280 0.0399280 0.0399280，time=1.0 s |
| Si（ngrid=24 24 24） | diag = 0.0937007 0.0937007 0.0937007，time=0.65 s | diag = 0.0937000 0.0937000 0.0937000，time=41 s |
| GaN（ngrid=16 16 16） | diag = 0.0509251 0.0509251 0.0198730，time=1.7 s | diag = 0.0509250 0.0509250 0.0198730，time=25 s |

`tests/` 下附带两个最小验证数据（Si 8³、GaN 16³），运行以下命令即可自动核对本仓库结果：

```bash
python -m unittest discover -s tests -v
```

### 仓库结构

```text
.
├── coh.py                  # 后处理核心（单温度/多温度，也可 import 作为库）
├── README.md               # 中英双语说明（页内锚点切换）
├── requirements.txt
├── pyproject.toml
├── tests/
│   ├── test_coh.py
│   └── data/{si8,gan16}/    # 最小验证数据（含 v2 参考 COH 文件）
├── LICENSE
└── .github/workflows/ci.yml
```

### 限制与注意

- 仅支持 `espresso.ifc2`（QE 格式）；phonopy 力常数可先用 [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) 转换。
- 仅对既有 ShengBTE 输出做后处理，不重新求解三声子散射矩阵元，也不迭代 BTE；缺少 `BTE.w` 时无法补算。多温度时每个温度需有对应的 `T<T>K/BTE.w`。
- 仅计算 Wigner 体相相干项，不包含电子热导、边界/纳米线散射等其他机制；点群识别容差默认 `1e-5`，结构畸变时请检查 `sym_ops`。
- 本项目参考 ShengBTE v2.0.0 源码实现，若使用 ShengBTE 计算请引用 ShengBTE 原始文献（[ShengBTE 仓库](https://bitbucket.org/sousaw/shengbte)）。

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

Point-group rotations are detected automatically from the lattice, atomic positions, and `types` in `CONTROL` (`point_group_rotations`): 48 operations for Si and 12 for hexagonal GaN.

### Installation

Requires Python ≥ 3.8 and NumPy.

```bash
git clone https://github.com/Zxy-1104/shengbte-coh.git
cd shengbte-coh
pip install -r requirements.txt
# Optional: install CLI entry point shengbte-coh
pip install .
```

### Input files

Place the following files in **one directory**:

| File | Description |
|---|---|
| `CONTROL` | ShengBTE control file: provides `lfactor`, `lattvec`, atomic positions, `types`, `scell`, `ngrid`, `epsilon`, and `born`; temperatures are given by `T` or `T_min` / `T_max` / `T_step` |
| `espresso.ifc2` | Second-order force constants in QE `q2r` format (`T` or `F` Born block): used to build the dynamical matrix and velocity operator; phonopy format can be converted first with [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) |
| `BTE.qpoints` | Irreducible q-point list: column 3 is the `n_equivalent` weight, columns 4–6 are fractional coordinates |
| `BTE.w` | Zero-order total scattering rates (band-major): provide the phonon linewidths/scattering rates in the Wigner coherence term; for multi-temperature runs they are in `T<T>K/BTE.w` (e.g. `T300K/BTE.w`) |
| `BTE.ReciprocalLatticeVectors` | Reciprocal lattice vectors (rows = b₁, b₂, b₃, nm⁻¹): used for q vectors and NAC |
| `BTE.omega` | Optional: phonon frequencies from ShengBTE, used to self-check the frequencies computed by the script |
| `BTE.v` | Optional: group velocities from ShengBTE, used to self-check the diagonal elements of the velocity operator |

The script can be run directly inside the ShengBTE run directory: it searches the current directory and temperature subdirectories such as `T300K/` for the required files. If `CONTROL` defines multiple temperatures via `T_min` / `T_max` / `T_step`, the script follows ShengBTE temperature directories (`T<T>K`, `<T>` rounded to the nearest integer), reads the corresponding `BTE.w` for each temperature, and computes COH at each one.

### Quick start

Place the files above in one directory (the ShengBTE run directory can be used directly) and run:

```bash
python /path/to/coh.py /path/to/your_directory
```

The run is silent in the terminal; results are written to two files in that directory:

| Output file | Content |
|---|---|
| `BTE.KappaTensorVsT_COH_Process` | Post-processed COH thermal conductivity tensor, in exactly the same format as ShengBTE v2.0.0 `BTE.KappaTensorVsT_COH`: one line per temperature (ascending), temperature followed by the 9 `E14.5` components (W/mK, Fortran column order) |
| `Record.txt` | Run record: `nac`, number of point-group rotations, frequency/velocity self-checks, and per-temperature raw/symmetrized tensors, `COH xx`, `COH yy`, `COH zz`, and timings |


### Validation

Post-processing results compared with ShengBTE v2.0.0:

| Case | Post-processing | v2.0.0 |
|---|---|---|
| Si (ngrid=8 8 8) | diag = 0.0399280 0.0399280 0.0399280, time=0.4 s | diag = 0.0399280 0.0399280 0.0399280, time=1.0 s |
| Si (ngrid=24 24 24) | diag = 0.0937007 0.0937007 0.0937007, time=0.65 s | diag = 0.0937000 0.0937000 0.0937000, time=41 s |
| GaN (ngrid=16 16 16) | diag = 0.0509251 0.0509251 0.0198730, time=1.7 s | diag = 0.0509250 0.0509250 0.0198730, time=25 s |

Two minimal validation datasets (Si 8³, GaN 16³) are included under `tests/`; run the following to check the results automatically:

```bash
python -m unittest discover -s tests -v
```

### Repository layout

```text
.
├── coh.py                  # Post-processing core (single/multi-temperature, also importable as a library)
├── README.md               # Bilingual README (Chinese / English, in-page anchors)
├── requirements.txt
├── pyproject.toml
├── tests/
│   ├── test_coh.py
│   └── data/{si8,gan16}/    # Minimal validation data (with v2 reference COH files)
├── LICENSE
└── .github/workflows/ci.yml
```

### Limitations and notes

- Only `espresso.ifc2` (QE format) is supported; phonopy force constants can be converted first with [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter).
- The script only post-processes existing ShengBTE outputs; it does not re-solve three-phonon scattering matrix elements or iterate the BTE, so it cannot recover a missing `BTE.w`. For multiple temperatures, each temperature needs its corresponding `T<T>K/BTE.w`.
- Only the bulk Wigner coherence term is included (no electronic thermal conductivity, boundary/nanowire scattering, etc.). Point-group detection uses tolerance `1e-5`; for distorted structures, check `sym_ops`.
- This project follows the ShengBTE v2.0.0 source implementation; if you use ShengBTE for calculations, please cite the original ShengBTE literature ([ShengBTE repository](https://bitbucket.org/sousaw/shengbte)).

[↑ Back to top](#shengbte-coh)
