# Wigner 相干热导率（COH）后处理说明

本仓库（`coh.py` / `batch_coh.py`）把 ShengBTE 旧版（< v2.0.0，或 FourPhonon 分支）已经写出的输出，直接后处理成 **Wigner 相干热导率张量**（ShengBTE v2.0.0 的 `wigner=.TRUE.` 对应项），用于不想重新运行 ShengBTE 三声子计算的批量 / UQ 场景。

**核心特点**：

- 不重跑三声子矩阵元，不迭代 BTE，不需要 ShengBTE / MPI 可执行文件；
- 只依赖 Python ≥ 3.8 与 NumPy；
- 支持极性材料：按 `CONTROL` 的 Born 有效电荷自动开启 v2 同款 NAC；
- 支持按晶体点群自动对称化张量（复刻 v2 `symmetrize_tensor`），输出与 v2 一致的物理九分量；
- 单 case 约 0.2–3 s，批量支持多进程。

---

## 1. 使用前需要准备什么

对每个待计算材料 / 每个 case，目录中需要以下文件。脚本会在目录根及一级子目录中查找，因此 `BTE.w` 放在 `T300K/` 下也能识别。

### 必需文件

| 文件 | 用途 | 关键格式 / 说明 |
|---|---|---|
| `CONTROL` | 晶格、原子位置、`types`、质量、`scell`、`ngrid`、`T`、`epsilon`、`born` | 支持 `T=` 或 `T_min=`；`born(:,j,iat)` 为第 iat 原子 Born 矩阵第 j 列；`ngrid`/`scell` 各 3 个整数；`types` 缺失时回退用 `espresso.ifc2` 中的类型 |
| `espresso.ifc2` | 二阶力常数（QE q2r 格式） | **仅支持 espresso.ifc2**，不支持 phonopy 格式；脚本处理 `T`/`F` Born 块、超胞尺寸校验及 `t=(0,0,0)` 动量守恒修正 |
| `BTE.qpoints` | 不可约 q 点列表 | 每行至少 6 列：第 3 列是 `n_equivalent`，第 4–6 列是分数坐标 |
| `BTE.w` | **该次运行的零阶总散射率**（band-major 行序） | 不要用 `BTE.w_final` 代替，两者含义不同 |
| `BTE.ReciprocalLatticeVectors` | 倒格矢（行 = b₁,b₂,b₃，nm⁻¹） | 文本 3×3 |

### 可选文件（强烈建议保留，用于自检）

| 文件 | 用途 |
|---|---|
| `BTE.omega` | 自检频率：脚本独立对角化 D(q) 后比对，`omega_maxdiff` 通常 < 0.002 rad/ps |
| `BTE.v` | 自检对角群速度，`v_median_diff` 通常 ~10⁻⁵ nm/ps |

### 关键约束

- **`BTE.w` 必须与该材料的 κ 结果来自同一次运行**。例：TaN 旧 UQ 结果来自 FourPhonon-1.3 二进制；若喂 sousaw v2 的速率，COH 会差约 14%。脚本本身不算速率，只配对给定 `BTE.w`。
- 每个目录只处理 `CONTROL` 中指定的一个温度 `T`。多温度系列需对每个 `T*K` 目录分别运行。
- `CONTROL` 中 `born` 全为 0（Si、TaN）时 NAC 自动关闭；有非零 Born 电荷（GaN）时自动启用 v2 同款 Ewald/G 求和 NAC。
- `CONTROL` 的晶格/位置/`types` 用于自动识别点群旋转（各操作数 `sym_ops`：Si 48，GaN/TaN 12）；若 `CONTROL` 缺少 `types`，自动回退 `espresso.ifc2` 的原子类型。

---

## 2. 对称化与结果读取

### v2.0.0 输出的是已点群对称化的九分量

ShengBTE v2.0.0 在写出 `BTE.KappaTensorVsT_COH` 之前会：

```fortran
call symmetrize_tensor(symm, kappa)
call append_kappa_vs_temperature(par, "BTE.KappaTensorVsT_COH", temperature, kappa)
```

`symmetrize_tensor` 对晶体全部点群旋转 `R` 做平均 `mean_R(R κ Rᵀ)`（v2 还额外加入 `-R`，即时间反演；对二阶张量 `(-R)κ(-R)ᵀ = RκRᵀ` 无影响）。v2 文件每行是 `T` 加 9 个数（Fortran 数组列优先顺序，对称化后三个对角项是第 1、5、9 个数）。

### 本脚本的对称化实现

- `point_group_rotations(lattice, positions, types, tol=1e-5)`：纯 NumPy 枚举保持晶格度规的整数矩阵 `W`（`Wᵀ G W = G`），验证原子分数坐标在某个平移下按 `types` 映射回自身，再转成笛卡尔旋转 `R = A W A⁻¹`；
- `symmetrize_tensor(tensor, rotations)`：计算 `mean_R(R κ Rᵀ)`；
- 结果：`compute()` 返回的 `kappa` 和批量 CSV 的 `coh_xx … coh_zz` 是**已对称化**的物理张量（与 v2 文件逐分量一致）；`kappa_raw` / `diag_raw` 仅保留未对称化的中间量供排查。
- 立方晶体：对称化后 `xx=yy=zz=trace/3`，非对角≈0；可直接使用 `coh_trace3`。
- 六方晶体（c 轴沿 z）：对称化后 `xx=yy=κ⊥`、`zz=κ∥`，非对角≈0；也可用脚本给出的 `hex_xxyy`、`hex_zz`。
- 其他点群：直接读取对称化后的九个分量（CSV 中 `coh_xx/xy/xz/yy/yz/zz`）。

### “迹（trace）”是什么

对 3×3 张量 `κ`，迹是主对角线三个元素之和：

```
tr(κ) = κ_xx + κ_yy + κ_zz
trace/3 = (κ_xx + κ_yy + κ_zz) / 3
```

迹在坐标旋转下不变；对二阶张量，`trace/3` 是三个主值的平均，即各向同性标量部分。立方材料 `trace/3` 就是物理热导率；六方材料 `trace/3 = (2κ⊥ + κ∥)/3` 只是三者平均，**不是**面内或面外值，物理各向异性值请取 `xx=yy` 与 `zz`。

### 为什么未对称化的中间量会“看起来各向异性”

不可约 q 列表只为每个星（star）的代表 q 赋了权重 `n_equivalent`，脚本累加代表 q 的 `V_i V_j` 后得到 `kappa_raw`，**没有把该 q 旋转到星中所有对称等价 q 再平均**。因此即使物理张量必须各向同性，`kappa_raw` 仍会出现对角元不等、非对角元非零；v2 写出前的 `symmetrize_tensor` 正是补上这一步旋转平均。

迹在旋转下不变，故 `trace(kappa_raw) = trace(kappa_sym)`；未对称化前也可用迹/3 得到立方标量（例如 Si 8³ 原始对角元 0.040016/0.051649/0.028119，`trace/3=0.03992803`，与对称化结果一致）。但六方等各向异性材料必须使用对称化后的对角/非对角分量。

---

## 3. 单 case 使用

```bash
# 打印自检 + 原始张量 + 对称化张量
python coh.py /path/to/case_0001

# 仅输出一行 JSON（便于程序解析）
python coh.py /path/to/case_0001 --quiet
```

`--quiet` 输出字段示例（Si 8³ fixture）：

```json
{"dir": "...", "nac": false, "n_qirr": 29, "T": 300.0,
 "trace3": 0.03992803,
 "diag": [0.03992803, 0.03992803, 0.03992803],
 "diag_raw": [0.04001566, 0.05164909, 0.02811936],
 "hex_xxyy": 0.03992803, "hex_zz": 0.03992803,
 "sym_ops": 48,
 "omega_maxdiff": 0.001939, "v_median_diff": 1.4e-05,
 "kappa": [[0.03992803, 0.0, 0.0], [0.0, 0.03992803, 0.0], [0.0, 0.0, 0.03992803]],
 "sum_time_s": 0.007, "wall_time_s": 0.12}
```

**结果选择**：

- 立方：`trace3`（或 `coh_xx/yy/zz`，三者相等）；
- 六方：`hex_xxyy`（面内）与 `hex_zz`（面外），或 CSV 的 `coh_xx/yy/zz`；
- 低对称性：使用 CSV 的六个独立分量。

---

## 4. 批量使用（150 个 case 等）

每个 case 目录可以是两种结构之一：

1. 扁平目录：`case_0001/{CONTROL, espresso.ifc2, BTE.qpoints, BTE.w, BTE.ReciprocalLatticeVectors, ...}`
2. UQ 运行目录：`case_0001/{CONTROL, espresso.ifc2, BTE.qpoints, BTE.ReciprocalLatticeVectors, BTE.omega, BTE.v, T300K/BTE.w, ...}`

命令：

```bash
python batch_coh.py <cases_root> \
  -o coh_150.csv --pattern 'case_*' --jobs 4
```

### 输出 CSV 字段

| 列 | 含义 |
|---|---|
| `case_id` | 目录名 |
| `coh_trace3` | 对称化张量迹/3，W/mK |
| `coh_xx, coh_xy, coh_xz, coh_yy, coh_yz, coh_zz` | 对称化张量的六个独立分量，W/mK |
| `hex_xxyy`, `hex_zz` | `(coh_xx+coh_yy)/2`、`coh_zz`（六方常用；对称化后与对角一致） |
| `sym_ops` | 识别到的点群/空间群旋转操作数 |
| `nac` | 1=启用 NAC，0=未启用 |
| `n_qirr` | 不可约 q 数（可反推 ngrid） |
| `T` | 温度（K） |
| `omega_maxdiff` | 频率自检最大差（rad/ps） |
| `v_median_diff` | 群速度自检中位差（nm/ps） |
| `sum_time_s` / `wall_time_s` | 相干求和耗时 / 单 case 总耗时（s） |
| `ok` / `error` | 1/0 及失败异常信息；失败不中断批处理 |

---

## 5. 本次 Si 150 例结果（2026-12-15）

- 输入：远端 `/public5/home/t6s008812/Si/UQ_v2/run/cases/case_0001..case_0150`（本地归档于 `D:\Si\UQ_v2\result`）
- 每例参数：Si，`T=300 K`，`scell=6³`，`ngrid` 为 12/16/20/24/28（n_qirr 72/145/256/413/624），`born=0` → NAC 关闭，点群 48 个旋转
- 输出（本地 `D:\Si\UQ_v2\result\`，同时保留远端 `~/Si/UQ_v2/result/`）：
  - `coh_150.csv`：150 行逐例结果（`ok=150/150`，含对称化六分量与 `sym_ops`）
  - `coh_150_summary.csv`：分位数摘要
- 结果统计（`coh_trace3`，W/mK）：
  - mean = **0.079336**，sd = **0.026283**，min = **0.034376**，median = **0.079398**，p95 = **0.126345**，max = **0.171667**
  - 150 例均为立方 Si：`coh_xx = coh_yy = coh_zz = coh_trace3`，非对角元 |≤ 9×10⁻¹⁹|；`sym_ops` 全部 48
  - COH/RTA 占比：median 0.071%，范围 0.031–0.158%；COH/CONV 占比：median 0.069%，范围 0.031–0.154%
- 自检：150 例 `omega_maxdiff` ≤ 0.00194 rad/ps，`v_median_diff` ≤ 1.74×10⁻⁵ nm/ps
- 耗时：6 进程 150 例 44.6 s；单 case wall time 0.9–3.4 s
- 按 ngrid（n_qirr）分组均值：72→0.0518，145→0.0712，256→0.0848，413→0.0979，624→0.0910

---

## 6. 已验证基准（与 ShengBTE v2.0.0 九分量文件对比）

| 算例 | 本仓库对称化张量 | ShengBTE v2.0.0 `BTE.KappaTensorVsT_COH` | 最大绝对差 |
|---|---|---|---|
| Si 8³ | diag `0.03992803 ×3`，非对角≈0 | `0.039928 ×3` | 3.3×10⁻⁸ |
| Si 24³ | diag `0.09370074 ×3` | `0.093700 ×3` | 7.4×10⁻⁷ |
| GaN 16³（NAC 开） | diag `0.05092512, 0.05092512, 0.01987303` | `0.050925, 0.050925, 0.019873` | 1.2×10⁻⁷ |
| TaN 12³（v2 速率口径） | diag `0.00311115, 0.00311115, 0.00260460` | `0.0031113, 0.0031113, 0.0026047` | 1.5×10⁻⁷ |
| TaN 12³（FourPhonon 旧速率口径） | trace/3 = 0.0033618（hex `0.0035733, 0.0029389`） | —（与旧 UQ κ 同源） | — |

残差来自 v2 文件把数值格式化为 6 位有效数字（`E14.5`）以及频率插值 10⁻⁵ 级差异；仓库内 `tests/` 的三个 fixture 可在无集群环境下复现上表前三行 Si/GaN/TaN(v2口径)。

---

## 7. 算法与实现要点

- 动力学矩阵由 `espresso.ifc2` 傅里叶插值，含 WS 权重与 `t=(0,0,0)` 自作用修正；
- `V_{ss'} = ⟨e_s|∂D/∂q_d|e_{s'}⟩/(ω_s+ω_{s'})`，并做 `to_smooth_convention` 的 `-i(ω_{s'}-ω_s)⟨e_s|R_d|e_{s'}⟩` 修正；
  - 单位顺序关键：先乘 `TO_THZ*BOHR2NM` 把投影项变为 km/s，再用 rad/ps 与 nm 坐标做平滑修正；
- 相干项 `pref = n_eq·0.5(ω_i+ω_j)·(w_i+w_j)·γ/(4(ω_i-ω_j)²+γ²)`，`γ=w_i+w_j`，`w=ω·n_B(ω)·(n_B(ω)+1)`；
- 跳过 Γ 点、`ω≤0` 模、`|ω_i-ω_j|<1e-4` 近简并对；
- `κ = 1e21·ħ²·Σ_tot/(k_B T² V N_q)`（W/mK）；
- 点群平均 `κ_sym = mean_R(R κ_raw Rᵀ)`；
- 输入行序：`BTE.w` band-major；`BTE.omega` q-major；`BTE.v` band-major。

---

## 8. 常见问题排查

| 现象 | 原因 / 处理 |
|---|---|
| `FileNotFoundError: .../BTE.w` | `BTE.w` 在 `T300K/` 或更深子目录；本脚本只自动查一级子目录，请用含 `BTE.w` 的目录或补符号链接 |
| `assert (qscell == scell).all()` | `espresso.ifc2` 的超胞与 `CONTROL` `scell` 不一致，检查是否配错 FC2 |
| `BTE.w` 行数不是 `nb × n_qirr` | 可能误传 `BTE.w_final` 或另一 ngrid 的旧文件 |
| `omega_maxdiff > 0.1` | `CONTROL`/`ifc2`/`BTE.omega` 不匹配；先别信 COH |
| `v_median_diff` 明显大于 10⁻⁴ | `BTE.v` 非 band-major 或输入不配套 |
| `sym_ops` 少于预期 | 点群识别失败：`CONTROL` 的 `positions` 是否分数坐标、`types` 是否正确、结构是否严重畸变 |
| 六方材料对称化后 `coh_xx ≠ coh_yy` | 检查 `sym_ops` 是否为 12 或结构是否倾斜轴方向；默认 c 轴沿 z |
| 极性材料 `nac` 显示 0 | `CONTROL` 的 `born` 全零或未读出 Born 电荷块 |
| 与文献/旧结果差百分之几十 | 先确认两边所用 `BTE.w` 是否来自同一二进制和同一 case；COH 对 `BTE.w` 很敏感 |

---

## 9. 给另一个 AI / 自动化流程的最短清单

1. 确认目录含：`CONTROL`（有 `types`）、`espresso.ifc2`、`BTE.qpoints`、`BTE.ReciprocalLatticeVectors`、`BTE.w`（零阶总率，可在 `T*K/`）。
2. 运行 `python coh.py <case_dir>`，检查 `[nac]`、`[sym] point-group rotations`、`omega max|diff|`、`v_diag median|diff|`。
3. 单 case 正常后运行 `python batch_coh.py <cases_root> -o <out.csv> --jobs 4`。
4. 读取 CSV：检查 `ok` 全为 1、`error` 为空；立方用 `coh_trace3`，六方用 `coh_xx/yy/zz`（或 `hex_xxyy/hex_zz`），一般晶系用六个独立分量。
5. 若需与 RTA/CONV 合并，按 `case_id` join，并注明 `BTE.w` 来源（v2 / sousaw / FourPhonon）与 `nac` 开关。
