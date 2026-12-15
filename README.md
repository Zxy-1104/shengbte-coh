<p align="center">
  <b>简体中文</b>
  &nbsp;|&nbsp;
  <a href="README_EN.md">English</a>
</p>

# shengbte-coh

**从 ShengBTE 旧版（< v2.0.0）的既有输出，直接后处理得到 Wigner 相干热导率（COH），无需重新执行 ShengBTE 计算。**

适用场景：已经用 ShengBTE（v2 之前版本，或 FourPhonon 分支）算过 RTA / CONV 热导率，`CONTROL`、`espresso.ifc2`、`BTE.qpoints`、`BTE.w` 等文件仍在，但不想重跑（或集群装不了）v2.0.0，需要补算 Wigner 相干项，例如大规模 UQ / 批量 case 后处理。

脚本复刻了 ShengBTE v2.0.0 的 `wigner=.TRUE.` 计算路径，包括：

- `espresso.ifc2` 动力学矩阵与速度算符 `V_{ss'}`（含 WS 权重与相位平滑修正）
- 非解析修正 NAC（极性材料，按 `CONTROL` 中的 Born 有效电荷自动开/关，复刻 v2 的 Ewald/G 求和）
- Wigner 相干项 `compute_kappa_coherences` 与 `in_si_units`
- 按晶体点群的张量对称化 `symmetrize_tensor`（由晶格、原子位置与 `types` 自动识别点群旋转）

对 Si、GaN 的验证算例与 ShengBTE v2.0.0 输出的九分量张量一致到 v2 文本输出精度（见下方“验证”）。

## 安装

只需要 Python ≥ 3.8 与 NumPy，无需 MPI、无需 ShengBTE 可执行文件：

```bash
git clone <your-repo-url>
cd shengbte-coh
pip install -r requirements.txt
# 可选：安装命令行入口 shengbte-coh / shengbte-coh-batch
pip install .
```

## 输入文件

对每个待计算目录（单个 case 目录即可），需要：

| 文件 | 必需 | 说明 |
|---|---|---|
| `CONTROL` | 是 | 晶格、原子位置、`types`、`scell`、`ngrid`、`T`、`epsilon`/`born` 等 |
| `espresso.ifc2` | 是 | QE `q2r` 格式二阶力常数（`T` 或 `F` Born 块均可）；phonopy 格式可用 [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) 先转换为 ifc2 |
| `BTE.qpoints` | 是 | 不可约 q 列表，第 3 列 `n_equivalent`，第 4–6 列分数坐标 |
| `BTE.w` | 是 | **该次运行的零阶总散射率**（band-major）；可位于 case 根目录或 `T300K/` 子目录。不要用 `BTE.w_final` 代替 |
| `BTE.ReciprocalLatticeVectors` | 是 | 倒格矢（行 = b₁,b₂,b₃，nm⁻¹） |
| `BTE.omega` | 否（建议） | 自检用：与脚本独立对角化得到的频率比较 |
| `BTE.v` | 否（建议） | 自检用：与脚本计算的对角群速度比较 |

注意：**`BTE.w` 必须与目标 κ 结果来自同一次运行**。同一 case 若换过不同版本的 ShengBTE（例如 FourPhonon-1.3 与 sousaw v2）或不同 `BTE.w`，COH 会不同；脚本只做后处理，不会替你判断来源。

## 快速开始

单个 case：

```bash
python coh.py /path/to/case_dir
python coh.py /path/to/case_dir --quiet   # 仅输出一行 JSON，便于程序解析
```

批量处理 `case_*` 目录（支持多进程）：

```bash
python batch_coh.py /path/to/cases_root -o coh_results.csv --pattern 'case_*' --jobs 4
```

输出 CSV 逐 case 一行，包含：

- `coh_trace3`：张量迹/3（立方材料直接使用；也是验证时的标量值）
- `coh_xx, coh_xy, coh_xz, coh_yy, coh_yz, coh_zz`：**已做点群对称化**的张量分量（W/mK）；立方材料 `xx=yy=zz=trace3`、非对角≈0；六方材料 `xx=yy`、`zz` 为两个独立主值
- `hex_xxyy, hex_zz`：六方（c 轴沿 z）常用两个分量（立方/六方都与已对称化对角值一致）
- `sym_ops`：识别到的点群/空间群旋转操作数（Si 48，GaN 12）
- `nac`：NAC 开关（由 Born 电荷自动判定）
- `n_qirr`、`T`、`omega_maxdiff`、`v_median_diff`、`sum_time_s`、`wall_time_s`
- `ok`、`error`：失败 case 不会中断批处理，会记录原因

完整字段、算法说明、排查与面向自动化的清单见 [`POSTPROCESS.md`](POSTPROCESS.md)。

## 验证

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

## 仓库结构

```text
.
├── coh.py                  # 单 case 后处理核心（也可 import 作为库）
├── batch_coh.py            # 批量遍历并汇总 CSV（多进程）
├── README.md               # 中文说明（默认入口）
├── README_EN.md            # English README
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

## 限制与注意

- **仅支持 `espresso.ifc2`**（QE 格式）；phonopy 力常数可用配套转换器 [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) 先将 `FORCE_CONSTANTS` / `FORCE_CONSTANTS_2ND` 转为 QE ifc2，再交给本工具后处理。若仍希望直接读取 phonopy 格式，也可自行扩展 `read_ifc2` 读取分支。
- **`BTE.w` 必须与目标 κ 同源**；旧版（如 FourPhonon-1.3）与 sousaw v2 即使输入相同，速率也可能不同，后处理 COH 需使用对应本次运行的文件。
- **`CONTROL` 中每个温度一个值**：多温度结果需对每个温度目录分别运行。
- 脚本不重新求解三声子散射矩阵元，也不重新迭代 BTE；如果原输出没有 `BTE.w` 或零阶速率缺失，无法靠本工具补出。
- 点群识别使用 `CONTROL` 的晶格/位置/`types`，容差默认 `1e-5`，适用于充分弛豫的标准晶体结构；高度畸变或坐标不全的输入请先检查 `sym_ops` 是否合理（可用 `BTE.omega`/`BTE.v` 自检辅助判断）。
- 不支持非谐性之外的其他热导机制（如电子热导、边界/纳米线散射等），COH 仅对应 Wigner 体相相干项。

## 引用与致谢

本项目的公式与输出格式对照 ShengBTE v2.0.0 源码中的 `compute_kappa_coherences`、`compute_velocity_operator`、`phonon_espresso`、`solve_coherences` 与 `symmetrize_tensor` 实现。使用 ShengBTE 计算请引用 ShengBTE 原始文献。

## 许可证

[MIT](LICENSE)（如用于课题组/公开仓库，可将版权人改为实际作者/单位）。
