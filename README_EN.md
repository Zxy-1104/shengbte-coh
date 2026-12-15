<p align="center">
  <a href="README.md">简体中文</a>
  &nbsp;|&nbsp;
  <b>English</b>
</p>

# shengbte-coh

**Compute Wigner coherent thermal conductivity (COH) by post-processing existing ShengBTE (< v2.0.0) outputs — no ShengBTE rerun required.**

Use case: you have already calculated RTA / CONV thermal conductivity with ShengBTE (an older version, or the FourPhonon branch), and the files `CONTROL`, `espresso.ifc2`, `BTE.qpoints`, `BTE.w`, etc. are still available, but you do not want to (or cannot) rerun ShengBTE v2.0.0 to add the Wigner coherence term — for example, for large-scale UQ / batch-case post-processing.

The scripts reproduce the ShengBTE v2.0.0 `wigner=.TRUE.` calculation path, including:

- `espresso.ifc2` dynamical matrix and velocity operator `V_{ss'}` (with WS weights and phase-smoothing correction)
- Non-analytical correction NAC (polar materials; automatically switched on/off according to Born effective charges in `CONTROL`, reproducing v2 Ewald/G-sum)
- Wigner coherence term `compute_kappa_coherences` and `in_si_units`
- Point-group tensor symmetrization `symmetrize_tensor` (point-group rotations detected automatically from lattice, atomic positions, and `types`)

Verified on Si and GaN against the nine-component tensor written by ShengBTE v2.0.0 to within v2 text-output precision (see “Validation” below).

## Installation

Only Python ≥ 3.8 and NumPy are required; no MPI and no ShengBTE executable:

```bash
git clone <your-repo-url>
cd shengbte-coh
pip install -r requirements.txt
# Optional: install CLI entry points shengbte-coh / shengbte-coh-batch
pip install .
```

## Input files

For each directory to process (a single case directory is enough), you need:

| File | Required | Description |
|---|---|---|
| `CONTROL` | Yes | Lattice, atomic positions, `types`, `scell`, `ngrid`, `T`, `epsilon`/`born`, etc. |
| `espresso.ifc2` | Yes | Second-order force constants in QE `q2r` format (`T` or `F` Born block); phonopy format can be converted to ifc2 first with [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter) |
| `BTE.qpoints` | Yes | Irreducible q-point list; column 3 is `n_equivalent`, columns 4–6 are fractional coordinates |
| `BTE.w` | Yes | **Zero-order total scattering rates from that same run** (band-major); may be in the case root or `T300K/` subdirectory. Do not substitute `BTE.w_final` |
| `BTE.ReciprocalLatticeVectors` | Yes | Reciprocal lattice vectors (rows = b₁, b₂, b₃, nm⁻¹) |
| `BTE.omega` | No (recommended) | Self-check: compares with frequencies from independent diagonalization |
| `BTE.v` | No (recommended) | Self-check: compares with diagonal group velocities |

Note: **`BTE.w` must come from the same run as the target κ results**. Even with identical inputs, different ShengBTE versions or branches (e.g., FourPhonon-1.3 versus sousaw v2) may produce different rates; use the `BTE.w` from the corresponding run. The script is post-processing only and does not verify provenance for you.

## Quick start

Single case:

```bash
python coh.py /path/to/case_dir
python coh.py /path/to/case_dir --quiet   # one-line JSON for programmatic parsing
```

Batch over `case_*` directories (multi-process):

```bash
python batch_coh.py /path/to/cases_root -o coh_results.csv --pattern 'case_*' --jobs 4
```

The CSV has one row per case, with:

- `coh_trace3`: trace of the tensor divided by 3 (directly usable for cubic materials; also the scalar used in validation)
- `coh_xx, coh_xy, coh_xz, coh_yy, coh_yz, coh_zz`: **point-group-symmetrized** tensor components (W/mK); for cubic materials `xx=yy=zz=trace3` and off-diagonals ≈ 0; for hexagonal materials `xx=yy` and `zz` are the two independent principal values
- `hex_xxyy, hex_zz`: the two common hexagonal components (c axis along z; both agree with the symmetrized diagonal entries)
- `sym_ops`: number of detected point-group/space-group rotations (Si 48, GaN 12)
- `nac`: NAC switch (determined automatically from Born charges)
- `n_qirr`, `T`, `omega_maxdiff`, `v_median_diff`, `sum_time_s`, `wall_time_s`
- `ok`, `error`: failed cases do not interrupt the batch; the reason is recorded

See [`POSTPROCESS.md`](POSTPROCESS.md) for the full field list, algorithm details, troubleshooting, and an AI-oriented checklist (in Chinese).

## Validation

Compared with `BTE.KappaTensorVsT_COH` (nine components, point-group-symmetrized) written by ShengBTE v2.0.0:

| Case | Point-group-symmetrized tensor (this repo) | v2.0.0 reference | Notes |
|---|---|---|---|
| Si 8³ | diag = `0.0399280 × 3`, off-diagonal ≈ 0 | `0.039928 × 3` | max absolute difference over nine components 3.3×10⁻⁸ |
| Si 24³ | diag = `0.0937007 × 3` | `0.093700 × 3` | v2 text output has only 6 significant digits; max difference 7.4×10⁻⁷ |
| GaN 16³ (NAC on) | diag = `0.0509251, 0.0509251, 0.0198730` | `0.050925, 0.050925, 0.019873` | max difference 1.2×10⁻⁷ |

Two minimal validation datasets (Si 8³, GaN 16³) are included under `tests/`; run the regression tests with:

```bash
python -m unittest discover -s tests -v
```

Measured on 150 Si cases (ngrid 12–28, 300 K): total wall time about 45–65 s with 4–6 processes; all 150 cases succeeded. `trace/3`: mean 0.079336, median 0.079398, range 0.034376–0.171667 W/mK; self-check `omega_maxdiff` ≤ 0.00194 rad/ps.

## Repository layout

```text
.
├── coh.py                  # Single-case post-processing core (also importable as a library)
├── batch_coh.py            # Batch traversal and CSV aggregation (multi-process)
├── README.md               # Chinese README (default entry)
├── README_EN.md            # English README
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

## Limitations and notes

- **Only `espresso.ifc2`** (QE format) is supported; phonopy force constants can be converted to QE ifc2 first with [qe-phonopy-fc2-converter](https://github.com/Zxy-1104/qe-phonopy-fc2-converter), then post-processed here. Alternatively, add a phonopy reader branch to `read_ifc2`.
- **`BTE.w` must be from the same run as the target κ**; older versions (e.g., FourPhonon-1.3) and sousaw v2 can produce different rates even with identical inputs, so COH post-processing must use the matching file.
- **`CONTROL` holds one temperature value**: for multi-temperature results, run on each temperature directory separately.
- The script does not re-solve three-phonon scattering matrix elements or re-iterate the BTE; if `BTE.w` (zero-order rates) is missing from the original output, this tool cannot reconstruct it.
- Point-group detection uses lattice/positions/`types` in `CONTROL` with default tolerance `1e-5`, suitable for well-relaxed standard crystal structures; for heavily distorted or incomplete coordinates, check whether `sym_ops` is reasonable (use `BTE.omega`/`BTE.v` self-checks).
- Thermal-transport mechanisms other than anharmonic phonon scattering (e.g., electronic thermal conductivity, boundary/nanowire scattering) are not included; COH refers only to the bulk Wigner coherence term.

## Citation and acknowledgements

The formulas and output format follow the ShengBTE v2.0.0 source implementations `compute_kappa_coherences`, `compute_velocity_operator`, `phonon_espresso`, `solve_coherences`, and `symmetrize_tensor`. If you use ShengBTE for calculations, please cite the original ShengBTE publications.

## License

[MIT](LICENSE) (for group or public use, replace the copyright holder with the actual author/institution).
