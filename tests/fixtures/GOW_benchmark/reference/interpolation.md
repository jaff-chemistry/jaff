# GOW table interpolation: what every code must implement

The jaff GOW network calls six functions it does not define. To agree with the reference
(Gong+17 `gow17`, `pdr/worktrees/testing-jaff`) to round-off, every code must reproduce the
reference's interpolation exactly. That means the same tables, the same index search, the same
linear formula, the same argument transforms, and **extrapolation (not clamping) past the table edges**.

Authoritative source: reference `interp.h` / `interp.cpp` (`LinearInterpIndex_`, `LinearInterp_`,
`LP1Di_`, `LP2Di_`, `LP2D`) and `thermo.cpp` (`CoolingCOR`, `CoolingDust`, table arrays).

Verified ports, bit-exact against the reference on 506 points:

| Code | File |
|---|---|
| Microphysics | `networks/GOW_jaff{,2}/gow_interp.H` + `gow_tables.H` |
| QUOKKA | `src/networks/GOW_nr/gow_interp.H` + `gow_ref_tables.H` |
| FLASH | `KromeChemistryMain/GOW/gow_interp.f90` |
| Python (jaff tests) | `tests/helpers/gow_tables.py` |

## 1. Functions the network calls

| Function (generated name) | Arguments | Returns |
|---|---|---|
| `l0_co_interp1d(T)` | T: gas temperature [K] | L0 = 10^(−g_L0) [erg cm³ s⁻¹] |
| `llte_co_interp2d(T, x)` | T [K]; x = LVG parameter | LLTE = 10^(−g_LLTE) |
| `nhalf_co_interp2d(T, x)` | as above | n½ = 10^(+g_nhalf) [cm⁻³] |
| `alpha_co_interp2d(T, x)` | as above | α = g_alpha (no exponent) |
| `psigd_coll_interp2d(n_H, T)` | n_H: H-nucleus density [cm⁻³]; T [K] | ψ = 10^(−g_ψ) |
| `fshield_co_interp2d(N_CO, N_H2)` | column densities | **1** (single zone, zero column) |

g_* is the bilinear interpolant of the table value. The tables store −log10 for L0, LLTE and ψ,
+log10 for n½, and the plain value for α.

**The CO second argument x.** The network passes x = `km_to_cm(N_CO,eff)` = N_CO,eff × 1e5, where
N_CO,eff = n_CO / max(gradv, v_th / 3e20 cm) [cm⁻² / (cm s⁻¹)]. So x is in cm⁻² / (km s⁻¹). The table
function does **not** multiply by 1e5 again. It applies only the log transform below. The reference
does the same: `log10(NCOeff*1.0e5 + 1e13)`.

## 2. Index search (reference `LinearInterpIndex_`)

```
index(axis[0..n-1], v):
    if v < axis[0]:      return 0          # below table: first segment (extrapolate)
    if v > axis[n-1]:    return n-2        # above table: last segment (extrapolate)
    i = 0
    while v > axis[i]:   i += 1
    return max(i-1, 0)
```

The reference returns `i-1` without the `max`. At v == axis[0] exactly it returns −1 and reads
outside the arrays. Use `max(i-1, 0)`. This changes nothing anywhere else, and at that point it gives
the correct (continuous) value. At an interior node (v == axis[k]) the search returns k−1, so the
value comes from the segment on the left. That is exact, because the interpolant is continuous.

## 3. Linear formula (must be written exactly this way for bit agreement)

```
lin(x0, x1, y0, y1, v) = y0 + ((y1 - y0) / (x1 - x0)) * (v - x0)
```

Evaluate the bilinear interpolant as **two interpolations along the first (x) axis, then one along
the second (y) axis** (reference `LP2Di_`):

```
i = index(xs, X);  j = index(ys, Y)
f1 = lin(xs[i], xs[i+1], z[j][i],   z[j][i+1],   X)
f2 = lin(xs[i], xs[i+1], z[j+1][i], z[j+1][i+1], X)
g  = lin(ys[j], ys[j+1], f1, f2, Y)
```

Here z[j][i] is the value at (xs[i], ys[j]). Other algebraically equal forms (weights, y first)
differ at round-off and break the ~1e-14 agreement.

**No clamping.** Outside the axis range the end segment's line is extended, both below and above.
The CO temperature is the only exception (next section).

## 4. CO tables (`thermo.cpp` `CoolingCOR`)

| | Value |
|---|---|
| First axis X | T_c = min(T, 2000) [K]. Linear in T, **not** log T. Capped at 2000 K. Below 10 K the first segment is extrapolated. |
| Second axis Y | log10(x + 1e13). The 1e13 floor only keeps the log finite. It is added, not used as a max. |
| T axis (11) | 10, 20, 30, 50, 80, 100, 300, 600, 1000, 1500, 2000 |
| log N_eff axis (11) | 14.0, 14.5, …, 19.0 (step 0.5) |
| L0 | 1-D in T_c only: g_L0 = lin over the T segment |
| LLTE, n½, α | 2-D, z[iN][iT] |

The reference indexes `data[iN*lenT + iT]`: N-major, T varies fastest. Its first row (N = 14)
of LLTE is 21.08, 20.35, 19.94, … over T.

**GOW.hdf5 stores the CO 2-D tables the other way round**: `co/LLTECO` etc. are flattened T-major
(N varies fastest), `[iT*11 + iN]`, so the first 11 values (21.08, 21.09, 21.11, …) are T = 10 K at
increasing N. When reading from GOW.hdf5, use z[iN][iT] = hdf5[iT*11 + iN].

Reading the HDF5 array as if it were the reference layout transposes the table. That was the bug in
the old FLASH, jaff-test and QUOKKA readers.

All four lookups share one pair of indices (iT, iN) computed from (T_c, Y). This is equivalent to
computing them separately.

## 5. Dust table (`thermo.cpp` `CoolingDust`)

| | Value |
|---|---|
| First axis X | log10 T (10 points, 0.5 → 4.0, step 0.3888…) |
| Second axis Y | log10 n_H (15 points, 0 → 6, step 0.428571…) |
| Layout | z[inH][iT] = logps[inH*10 + iT]. This is the same in the reference and in GOW.hdf5 (`dust/logTg`, `dust/lognH` are the 150-point meshgrid; take the unique values). |
| Edges | extrapolated in both directions, no T cap |

Use the axis values exactly as the reference writes them (8 decimals, e.g. 0.88888889,
0.42857143), not recomputed as 0.5 + k·3.5/9. The reference arrays and GOW.hdf5 hold the same numbers.

## 6. Partial derivatives (Jacobian only)

The analytic Jacobian also calls `<name>_partial_<k>` (derivative with respect to argument k).
These change only the solver's convergence, not the solution. At rtol 1e-12 every choice used so far
reached the same equilibrium.

| Code | What it uses |
|---|---|
| Microphysics, QUOKKA, FLASH | finite differences of the functions above |
| Python (Radau) | 0 |
| fshield partials | 0 |

If you implement them exactly, use the derivative of the active segment. Write ∂g/∂X and ∂g/∂Y for
the bilinear slopes. For f = 10^(∓g):

- ∂f/∂T = ∓ ln10 · f · ∂g/∂X. This is 0 for T > 2000 K (CO) because of the cap. For the dust table,
  ∂X/∂T = 1/(T ln10).
- ∂f/∂x = ∓ ln10 · f · ∂g/∂Y / ((x + 1e13) ln10) for the CO tables.
- For dust, ∂Y/∂n_H = 1/(n_H ln10).
- α has no exponent: ∂α = ∂g.

## 7. Test values (reference interpolation, 17 significant digits)

Every port must reproduce these to the last digit or one ulp.

`l0_co_interp1d(T)`:

| T [K] | L0 |
|---|---|
| 5 (extrapolated) | 1.0839269140212039e-25 |
| 10 (axis start) | 1.6982436524617461e-25 |
| 62.75 | 1.0702863829113818e-24 |
| 150 | 1.9925295803972894e-24 |
| 2500 (capped at 2000) | 3.6525093806869952e-23 |

`llte_co_interp2d`, `nhalf_co_interp2d`, `alpha_co_interp2d` at (T, x):

| T [K] | x | LLTE | n½ | α |
|---|---|---|---|---|
| 10 | 0 (Y = 13, extrapolated) | 8.7096358995609034e-22 | 2.1379620895022326e+03 | 4.4500000000000001e-01 |
| 62.75 | 1e14 | 5.4575786109126881e-20 | 1.2875792942610042e+04 | 3.6600942925936708e-01 |
| 62.75 | 3.7e16 | 3.5289545882337144e-20 | 3.7205137071129866e+03 | 3.3208708531968700e-01 |
| 150 | 2e18 | 2.8395978564684131e-20 | 5.7077879841543017e+02 | 4.3953412162117345e-01 |
| 2500 (capped) | 1e20 (extrapolated) | 2.5703955308701292e-19 | 7.0794571358956844e+01 | 3.1900000026057668e-01 |
| 5 (extrapolated) | 5e12 | 3.7994196301427644e-22 | 1.7029246698572547e+03 | 4.5976736118661027e-01 |

`psigd_coll_interp2d(n_H, T)`:

| n_H [cm⁻³] | T [K] | ψ |
|---|---|---|
| 10 | 100 | 3.0980829896881313e-30 |
| 100 | 62.75 | 1.4922391965162275e-29 |
| 900 | 30 | 3.9763695562630878e-29 |
| 1e7 (extrapolated) | 2e4 (extrapolated) | 9.0384507679760826e-21 |
| 0.5 (extrapolated) | 2 (extrapolated) | 2.7918209879421115e-35 |

## 8. Common mistakes found so far

1. Transposed CO tables, from reading GOW.hdf5 in the reference's N-major layout.
2. Clamping to the table edges instead of extrapolating. This gives a different result whenever
   log10(x + 1e13) < 14, i.e. small n_CO. That is the case for much of this sweep at early times,
   and in the reference at Y = 13.
3. Interpolating CO in log T, or not capping T at 2000 K.
4. Multiplying x by 1e5 again inside the function, or using max(x, 1e13) instead of x + 1e13.
5. Recomputing the dust axes instead of using the 8-decimal values.
6. A different but algebraically equal bilinear formula, which only shows up at the 1e-13 level.
