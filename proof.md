# PC-3817: Audited Prescribed-Deceleration Sensitivity Study, `t = span` Wall-Speed Jump Fix, and Constant-$v_w$ Fit Test in 3D Deflagrations

Machine-verified **partial computational result** for Physics Commons problem **`PC-3817`** (`PC-003817`: *Plasma reheating and time-dependent bubble-wall speed effects on gravitational-wave fits in deflagrations and hybrids*).

> **Honest scope boundary (and critical defect disclosure):** The 8 archived $N = 192$ 3D runs (`data/results_0.json.gz`–`data/results_7.json.gz`, exact solver `data/solve.cpp.gz`) perform a **paired uniform-deceleration sensitivity test** in a **Higgsless bag-EoS relativistic fluid** ($\alpha = 0.08$, $c_s^2 = 1/3$, $d_{\mathrm{wall}} = 1.0$, $\Delta x = 1$, $\Delta t = 0.25$, $H R_* = 0$, single realization `seed = 3817`, $N_b = 83$, $R_* = 44.0158$, $t_{\mathrm{end}} = t_c + 5 R_*$). They prescribe wall motion on a **single global clock** $a(t)$ — there is **no microscopic friction law, no local plasma-temperature feedback $v_w(T)$, no reheated-droplet stalling, no cosmic expansion ($H=0$), no multi-seed ensemble, and no hybrid/detonation branch** ($v_w \in \{0.32, 0.48\} < c_s$).
>
> Moreover, our line-by-line audit uncovered a **major bug in `advance(t)`** affecting **all 6 nonzero-`slow` archived shards (`results_1..3, 5..7`)**: `std::clamp(t/span, 0., 1.)` clamps the *average* deceleration factor rather than the wall speed, causing the instantaneous speed $v_w^{\mathrm{eff}}(t) = da/dt$ to **jump discontinuously UP** at $t = \mathrm{span}$ (`+8.82%` at `slow=0.15`, `+26.92%` at `slow=0.35`, **`+61.11%`** at `slow=0.55`). We fix this (`C^1` velocity-hold continuation), the latent even-$N$ Nyquist-plane Hermitian defect in `projL()`/`LTspec()`, and duplicate final diagnostic rows in `data/solve_fixed.cpp.gz`, and quantify every fix differentially in 1D spherical hydro ($N_r = 1600$) and 3D $N = 64$ runs (`data/audit_aux.json.gz`).

## 1. Solver Lineage Disclosure

- **`#6191` (`PC-6059`, accepted):** Distinct problem (extremely supercooled ultrarelativistic thin-shell transitions, $\alpha_0 \gg 1$, separate fluid-coupled simulation suite and normalization analysis).
- **`#7280` (`PC-5502`, open):** Distinct problem (direct collision-generated vorticity across $\alpha \in [0.01, 0.30]$, $v_w \in [0.40, 0.85]$ at $N = 512$, constant $v_w$). `PC-3817/solve.cpp` is **directly generalized from `PC-5502/solve.cpp`**, adding `cs2`, `advance(t)` (`slow`, `growth`), `H`, and `gw_history`, and replacing `prims()`'s small-$x$ branch with the algebraically better-conditioned form $2x / [1+c_s^2 + \sqrt{(1+c_s^2)^2 - 4 c_s^2 x^2}]$.
- **Concurrent sibling jobs `PC-3816` and `PC-5808`:** Share the **byte-identical** `solve.cpp` source file (`PC-3816` varies `cs2`, `PC-5808` explores late-time GW saturation; `PC-3817` varies `slow` at fixed `cs2 = 1/3`, `growth = 0`, `HR = 0`).

## 2. Line-by-Line Audit of `solve.cpp` & Fixes in `solve_fixed.cpp`

1. **Bug 1 (MAJOR, fixable) — Discontinuous upward velocity jump in `advance(t)` at $t = \mathrm{span}$ (lines 42–44):**
   ```cpp
   static inline double advance(double t){
     return vw*t*(1-0.5*slow*std::clamp(t/span,0.,1.)+growth*0.5*std::clamp(t/span,0.,1.));
   }
   ```
   With `growth = 0` and `span = Dmax / vw`, for $0 \le t \le \mathrm{span}$ the wall decelerates uniformly at $v_w^{\mathrm{eff}}(t) = v_w(1 - s\,t/\mathrm{span})$. For $t > \mathrm{span}$, clamping `t/span` to `1` fixes $a(t) = v_w t(1 - s/2)$, so **$da/dt$ jumps discontinuously UP from $v_w(1 - s)$ to $v_w(1 - s/2)$**:
   - `slow = 0.15`: jump ratio `0.925 / 0.85 = 1.0882×` (`+8.82%`), last `7.5%` of $D_{\max}$ affected.
   - `slow = 0.35`: jump ratio `0.825 / 0.65 = 1.2692×` (`+26.92%`), last `17.5%` of $D_{\max}$ affected.
   - `slow = 0.55`: jump ratio `0.725 / 0.45 = 1.6111×` (`+61.11%`), last `27.5%` of $D_{\max}$ affected (`0.144 → 0.232` at $v_w=0.32$; `0.216 → 0.348` at $v_w=0.48$).
   - **Smoking gun inside the archived $N=192$ data:** Mean $dK/dt$ across $[t_{\mathrm{span}}-30, t_{\mathrm{span}}]$ vs $[t_{\mathrm{span}}, t_{\mathrm{span}}+30]$ declines smoothly in `results_0` (`slow=0`: `+6.642e-5 → +2.913e-5`), reverses upward `2.87×` in `results_2` (`slow=0.35`: `+2.188e-5 → +6.280e-5`), and **flips sign** in `results_3` (`slow=0.55`: **`-1.172e-5 → +3.527e-5`**).
   - **Fix (`data/solve_fixed.cpp.gz`):** $C^1$-smooth velocity-hold continuation for $t > \mathrm{span}$: $a(t) = v_w \mathrm{span}(1 + \frac{1}{2}\mathrm{net}) + v_w(1+\mathrm{net})(t - \mathrm{span})$ with $\mathrm{net} = \mathrm{growth} - \mathrm{slow}$ (verified jump ratio `1.611111 → 1.000000`).

2. **Bug 2 (LATENT, fixable) — Even-$N$ Nyquist-plane Hermitian defect in `projL()` / `LTspec()` (lines 133–163):**
   On even-$N$ Nyquist planes (`|nx| == N/2`, `|ny| == N/2`, or `nz == N/2`), `kvec()` assigns $+\pi$ to conjugate-paired modes, breaking Hermitian symmetry in `projL()` (which feeds real-space `qLr` inside `gw_accumulate()` and `diag()`). Zeroing/skipping Nyquist planes reduces $N=16$ white-noise Hermitian violation from **`130.57` → `0.000000`** and real-space `L·T` non-orthogonality from **`2.046e-2` → `2.395e-17`**. Differential $N=64$ impact is negligible: **`< 0.001%`** on `K_avg`, `fT_v_avg`, `GW FULL`, `MIX_LT`, and **`+0.04%`** on `GW TT` at $v_w=0.32, s=0$ (`0.00%` at $s=0.55$). In the $N=192$ archives, modes $b \ge 95$ ($k \gtrsim \pi$) carry $\le 1.71 \times 10^{-6}$ of `PL_v` ($\le 2.20 \times 10^{-4}$ of `PT_v`).

3. **Bug 3 (MINOR, fixable) — Duplicate final diagnostic timestamp:** Line 400 calls `diag(t, true)` unconditionally after the loop, duplicating the final row in `timeseries` and `snapshots` on all 8 shards. Fixed in `solve_fixed.cpp` and deduplicated before all time integrals/differentiation.

4. **Verified clean components (`--unit-test` in `data/audit_aux.json.gz`):**
   - `prims()` round-trip ($e_{\mathrm{th}} \in [10^{-4}, 10^2], v \le 0.995, \varepsilon \le 0.3$): **`1.219e-12`**.
   - `LTspec()` Parseval relative error (non-Nyquist): **`8.905e-16`**; pure trigonometric gradient `fracT`: **`1.513e-31`**.
   - `TT` polarization projector vs exact $T^*_{ij}\Lambda_{ij,kl}T_{kl}$ (incl. $\hat k = \pm \hat z$): **`2.014e-15`**; pure $k_i k_j$ residual: **`6.163e-33`**.
   - Time-stepping & GW quadrature check (`N=64, v_w=0.32, s=0`: `dt=0.25, gw_every=2` → `dt=0.125, gw_every=1`): `K_avg` `+0.01%`, `fT_v_avg` `+0.03%`, `GW FULL` `+0.03%`, `TT` `-0.05%`, `MIX` `+0.05%`, `L2(FULL) = 0.03%`.
   - Common-clock **effective nucleation-time shift** (all 83 bubbles share identical positions and $v_w t_n$ to `3.2e-5`): solving $a(t_n^{\mathrm{eff}}) = v_w t_n$ delays the last bubble by `22.63 / 59.21 / 105.88` (`0.51 / 1.35 / 2.41 R_*`) for $v_w=0.32$ and `15.09 / 39.48 / 70.59` (`0.34 / 0.90 / 1.60 R_*`) for $v_w=0.48$.

## 3. Archived 8-Shard $N = 192$ Audit & Physical GW Normalization

All 8 shards completed (`final = true`, `fv_end = 0.0`, zero NaN/Inf), with energy drift $|\Delta E|/E_0 \le 9.260 \times 10^{-13}$, momentum $|\langle S_x\rangle| \le 7.883 \times 10^{-17}$, snapshot `fT_v`/`fT_q` reconstruction error $\le 4.896 \times 10^{-9}$ (`248` snapshots), Parseval gap $\le 6.251 \times 10^{-5}$, and exact Cauchy-Schwarz triangle inequalities across all `1,344` GW bins.

**Exact flat-space physical GW conversion:** In `solve.cpp`, `gw` stores raw shell sums of $\sum_{\lambda=+,\times}(|A_\lambda^+|^2 + |A_\lambda^-|^2)/N^6$ with $A_\lambda^\pm(\mathbf{k}) = \int dt\, e^{\pm ikt}\tilde\Pi_\lambda(\mathbf{k},t)$ and $\Pi_{ij} = w u_i u_j$. From $\ddot h_{ij}^{TT} = 16\pi G\,\Pi_{ij}^{TT}$, $\rho_{\mathrm{GW}} = \langle \dot h_{ij}^{TT}\dot h_{ij}^{TT}\rangle / (32\pi G)$, $\overline{|\dot h_{\mathbf{k}}|^2} = \frac{1}{4}(|A_+|^2+|A_-|^2)$, and $H_*^2 = \frac{8\pi G}{3}\rho_c$ ($\rho_c = 1+\alpha = 1.08$):
$$\frac{\Omega_{\mathrm{GW},*}}{(H_* R_*)^2} = \frac{3}{4}\,\frac{\sum_b \mathrm{FULL}[b]}{\rho_c^2 R_*^2}, \qquad \frac{d\Omega_{\mathrm{GW},*}/d\ln k}{(H_* R_*)^2} = \frac{3}{4}\,\frac{b\,\mathrm{FULL}[b]}{\rho_c^2 R_*^2}$$
(since each shell has width $\Delta k = 2\pi/N$, so $\Delta\ln k = 1/b$). We define $\tilde\Omega_{\mathrm{pk}}^{\mathrm{proxy}} = \frac{(d\Omega_{\mathrm{GW},*}/d\ln k)_{\mathrm{pk}}}{(H_* R_*)^2} \big/ \bigl[3\Gamma^2 \bar U_f^4 (\Delta t_{\mathrm{sw}}/R_*)\bigr]$ with $\Gamma = 4/3$, $\bar U_f^2 = \langle K\rangle_{\mathrm{post}}/(4/3+\alpha)$, and $\Delta t_{\mathrm{sw}} = t_{\mathrm{now}} - t_c \approx 5 R_*$.

| Shard | Tier | $v_w$ | `slow` | $t_c$ | $t_c^{C^1}$ | $v_{w,\mathrm{avg}}$ | $v_w$ jump at `span` | $\Delta t_{\mathrm{eff,max}}$ | $\langle K\rangle_{\mathrm{post}}/\alpha$ | $\kappa_{\mathrm{Esp}}(v_{w,\mathrm{avg}})$ | $\bar U_f$ | $\langle f_{T,v}\rangle$ | $\langle K f_{T,q}\rangle$ | $\Omega_{\mathrm{tot}}/(H_*R_*)^2$ | $(d\Omega/d\ln k)_{\mathrm{pk}}/(H_*R_*)^2$ | $k_{\mathrm{pk}}R_*$ | $\tilde\Omega_{\mathrm{pk}}^{\mathrm{proxy}}$ | `TT/F` | `nonLL` | $b_1/F$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `results_0` | **clean** | 0.32 | 0.00 | 286.17 | 286.17 | 0.320 | 1.000× | 0.00 | 0.1004 | 0.1113 | 0.0754 | 4.13e-3 | 3.09e-5 | 3.41e-5 | 2.63e-5 | 2.88 | 0.0305 | 2.57e-6 | 0.0116 | 0.275 |
| `results_1` | `span`-jump | 0.32 | 0.15 | 309.38 | 311.42 | 0.296 | 1.088× | 22.63 | 0.0865 | 0.0993 | 0.0700 | 4.48e-3 | 2.92e-5 | 2.71e-5 | 2.20e-5 | 2.88 | 0.0344 | 2.59e-6 | 0.0069 | 0.369 |
| `results_2` | `span`-jump | 0.32 | 0.35 | 346.88 | 363.22 | 0.264 | 1.269× | 59.21 | 0.0665 | 0.0845 | 0.0614 | 5.58e-3 | 2.76e-5 | 1.63e-5 | 1.13e-5 | 2.88 | 0.0300 | 3.29e-6 | 0.0065 | 0.562 |
| `results_3` | `span`-jump | 0.32 | 0.55 | 394.72 | 461.06 | 0.232 | **1.611×** | 105.88 | 0.0499 | 0.0709 | 0.0531 | 6.38e-3 | 2.32e-5 | 9.81e-6 | 7.30e-6 | **1.44** | 0.0343 | 3.73e-6 | 0.0128 | **0.744** |
| `results_4` | **clean** | 0.48 | 0.00 | 190.78 | 190.78 | 0.480 | 1.000× | 0.00 | 0.1593 | 0.2234 | 0.0950 | 4.39e-3 | 5.27e-5 | 5.66e-5 | 4.15e-5 | 7.20 | 0.0191 | 6.50e-6 | 0.0176 | 0.063 |
| `results_5` | `span`-jump | 0.48 | 0.15 | 206.25 | 207.62 | 0.444 | 1.088× | 15.09 | 0.1476 | 0.1915 | 0.0914 | 4.54e-3 | 4.98e-5 | 5.52e-5 | 4.25e-5 | 5.76 | 0.0228 | 5.28e-6 | 0.0171 | 0.080 |
| `results_6` | `span`-jump | 0.48 | 0.35 | 231.25 | 242.15 | 0.396 | 1.269× | 39.48 | 0.1218 | 0.1560 | 0.0830 | 4.85e-3 | 4.35e-5 | 4.57e-5 | 3.13e-5 | 4.32 | 0.0247 | 3.89e-6 | 0.0147 | 0.156 |
| `results_7` | `span`-jump | 0.48 | 0.55 | 263.15 | 307.37 | 0.348 | **1.611×** | 70.59 | 0.0973 | 0.1265 | 0.0742 | 4.70e-3 | 3.41e-5 | 3.26e-5 | 2.57e-5 | 2.88 | 0.0318 | 2.83e-6 | 0.0082 | 0.345 |

**Key diagnostics on the archived $N=192$ runs:**
1. **Box-fundamental standing wave & IR truncation:** Post-completion $K(t)$ oscillates with amplitude `12%–46%` of $\langle K\rangle_{\mathrm{post}}$ at period $T_{\mathrm{peak}} = 153\text{--}174$ (for $v_w=0.32$ and $v_w=0.48, s=0.55$), matching the theoretical $k_1$ standing-wave energy period $L/(2c_s) = 192/(2/\sqrt{3}) = 166.3$. As walls slow, thickened shells push the GW peak down into bin 1 ($k_1 R_* = 1.44$): **`74.4%`** of `FULL` in `results_3` sits in bin 1 (causing coherent beating in `gw_history` between `2.84e-2` and `2.18e-2`, while `b>=4` grows monotonically `5.22e-4 → 7.14e-4`).
2. **Rising $f_{T,v}$ vs falling absolute transverse energy:** Time-averaging over the full $5 R_*$ post-completion window removes the trough-phase artifact in `results_3` (endpoint `fT_v_end = 7.54e-3` vs mean `6.38e-3`). Even after averaging, $\langle f_{T,v}\rangle$ rises **`+54.6%`** (`4.13e-3 → 6.38e-3`) while the *absolute* transverse kinetic proxy $\langle K f_{T,q}\rangle$ **falls `-24.8%`** (`3.09e-5 → 2.32e-5`) because longitudinal acoustic energy drops faster (`-50.3%`) than collision-seeded vorticity.
3. **Pure `TT` remains tiny:** `TT/FULL <= 6.50e-6` and total `nonLL = 1 - LL/FULL` lies in `0.65%–1.76%` across all 8 shards (`MIX_LT/FULL = 0.43%–0.74%`).
4. **Dissipative $\mathbf{S}_T$ budget:** $(\Delta\frac{1}{2}\langle S_T^2\rangle - I_r)/I_r$ is strictly negative on every shard (`-0.129` to `-0.137` at $v_w=0.32$; `-0.157` to `-0.490` at $v_w=0.48$).
5. **Cross-branch pair (`results_7` vs `results_0`):** Although `results_7` ($v_w=0.48, s=0.55$, $v_{w,\mathrm{avg}}=0.348$) has Espinosa $\kappa(0.348)^2/\kappa(0.32)^2 = 1.291$ relative to `results_0` ($v_w=0.32, s=0$), its actual `GW FULL` is **`-4.52%` lower** (`0.09816` vs `0.10280`, spectral $L_2 = 15.4\%$). Using the *measured* $\bar U_f$ instead gives $(0.0742/0.0754)^4 = 0.938$, matching `0.955` within `1.8%`.

## 4. Differential Bug Quantification & Constant-$v_w$ Fit Test (`data/audit_aux.json.gz`)

### 4.1 1D Spherical Higgsless Validation ($N_r = 1600, \Delta r = 0.25, R_{\mathrm{end}} = 91.58$)

Constant-$v_w$ runs match Espinosa et al. (2010) within `1.2%–2.8%` (`Nr=800 → 1600` shifts $\kappa_{\mathrm{end}}$ by `0.12%` at $v_w=0.32$). Comparing `orig` clamp vs `C^1` velocity-hold isolates the `t = span` jump bug cleanly:

| Case | $v_w$ | `slow` | $v_{w,\mathrm{end}}$ | $\kappa(t_{\mathrm{span}})$ | $\kappa_{\mathrm{end}}$ | $u_{\max}$ | $e_{\mathrm{th,max}}$ | Comparison |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `const_0.32_Nr1600` | 0.320 | 0.00 | 0.320 | 0.10993 | 0.10993 | 0.08308 | 1.137 | vs Espinosa `0.1113` (`-1.2%`) |
| `const_0.232_Nr1600` | 0.232 | 0.00 | 0.232 | 0.06889 | 0.06889 | 0.05592 | 1.072 | vs Espinosa `0.0709` (`-2.8%`) |
| `const_0.1986_Nr1600` | 0.199 | 0.00 | 0.199 | 0.05498 | 0.05498 | 0.04694 | 1.054 | $C^1$ path-avg control |
| `slow015_0.32_orig` / `c1` | 0.320 | 0.15 | 0.296 / 0.272 | 0.09346 | 0.09391 / 0.09231 | 0.07465 / 0.06799 | 1.116 / 1.099 | `orig/c1 = +1.7%` |
| `slow035_0.32_orig` / `c1` | 0.320 | 0.35 | 0.264 / 0.208 | 0.07384 | 0.07618 / 0.06719 | 0.06392 / 0.04986 | 1.091 / 1.057 | `orig/c1 = +13.4%` |
| `slow055_0.32_orig` | 0.320 | 0.55 | **0.232** | 0.05614 | **0.06072** | **0.07610** | 1.071 | spurious jump shock! (`+56.1%` vs `c1`) |
| `slow055_0.32_c1` | 0.320 | 0.55 | 0.144 | 0.05614 | **0.03891** | **0.03240** | 1.026 | `-29.2%` vs `const_0.1986` |
| `const_0.48_Nr1600` | 0.480 | 0.00 | 0.480 | 0.21843 | 0.21843 | 0.15796 | 1.361 | vs Espinosa `0.2234` (`-2.2%`) |
| `const_0.348_Nr1600` | 0.348 | 0.00 | 0.348 | 0.12482 | 0.12482 | 0.09322 | 1.164 | vs Espinosa `0.1265` (`-1.3%`) |
| `const_0.2979_Nr1600` | 0.298 | 0.00 | 0.298 | 0.09892 | 0.09892 | 0.07568 | 1.118 | $C^1$ path-avg control |
| `slow055_0.48_orig` | 0.480 | 0.55 | **0.348** | 0.10942 | **0.11557** | **0.09196** | 1.161 | `+43.0%` vs `c1` |
| `slow055_0.48_c1` | 0.480 | 0.55 | 0.216 | 0.10944 | **0.08083** | **0.05204** | 1.061 | `-18.3%` vs `const_0.2979` |

The `orig` clamp bug launches a **spurious late shock spike** in `slow055_0.32_orig` (`u_max = 0.07610`, `2.35×` above `C^1`'s `0.03240` and even above `const_0.232`'s `0.05592`), inflating $\kappa_{\mathrm{end}}$ by **`+56.1%`** ($v_w=0.32$) and **`+43.0%`** ($v_w=0.48$). Even under clean `C^1` deceleration, matching by the path-averaged speed $v_{w,\mathrm{avg}}$ overpredicts $\kappa_{\mathrm{end}}$ by `+41.3%` ($0.05498/0.03891$) and `+22.4%` ($0.09892/0.08083$) because the shocked fluid relaxes toward the lower terminal speed.

### 4.2 3D $N = 64$ Differential Ablation, Matched Constant-$v_w$, and Convergence (17 runs)

| Comparison | $\Delta\langle K\rangle_{\mathrm{post}}$ | $\Delta\langle f_{T,v}\rangle_{\mathrm{post}}$ | $\Delta\mathrm{FULL}$ | $\Delta\mathrm{TT}$ | $\Delta\mathrm{MIX}$ | $L_2(\mathrm{FULL})$ |
|---|---:|---:|---:|---:|---:|---:|
| Nyquist fix only (`0.32, s=0.55`) | `0.00%` | `0.00%` | `0.00%` | `0.00%` | `0.00%` | `0.00%` |
| Nyquist fix only (`0.32, s=0.00`) | `0.00%` | `0.00%` | `0.00%` | `+0.04%` | `0.00%` | `0.00%` |
| **`C^1` hold + Nyquist vs `orig` (`0.32, s=0.55`)** | **`-37.98%`** | **`+115.46%`** | **`-45.07%`** | **`+28.22%`** | **`-23.26%`** | **`42.48%`** |
| **`C^1` hold + Nyquist vs `orig` (`0.48, s=0.55`)** | **`-15.31%`** | **`+24.40%`** | **`-30.23%`** | **`+2.12%`** | **`-13.60%`** | **`28.56%`** |
| `orig (0.32, 0.55)` vs `const 0.232` | `-16.46%` | `+41.40%` | `-28.20%` | `-1.37%` | `-28.75%` | `26.28%` |
| **`C^1 (0.32, 0.55)` vs `const 0.1986`** | **`-25.85%`** | **`+112.63%`** | **`-36.58%`** | **`+46.08%`** | **`+9.34%`** | **`33.37%`** |
| `orig (0.48, 0.55)` vs `const 0.348` | `-9.62%` | `+8.55%` | `-12.85%` | `-17.82%` | `-23.40%` | `30.48%` |
| **`C^1 (0.48, 0.55)` vs `const 0.2979`** | **`-10.24%`** | **`+39.74%`** | **`-20.02%`** | **`+26.71%`** | **`+3.11%`** | **`18.51%`** |
| `dt=0.125, gw=1` vs `dt=0.25, gw=2` (`0.32, s=0`) | `+0.01%` | `+0.03%` | `+0.03%` | `-0.05%` | `+0.05%` | `0.03%` |
| `dwall=1.5` vs `1.0` (`0.32, s=0`, $R_*/d=9.8$ vs $14.7$) | `-13.78%` | `-13.95%` | `-22.55%` | `-49.03%` | `-38.57%` | `20.91%` |
| `dwall=1.5` vs `1.0` (`0.48, s=0`, $R_*/d=9.8$ vs $14.7$) | `-11.85%` | `-13.69%` | `-19.59%` | `-44.11%` | `-32.88%` | `18.20%` |

*(Isolated single-bubble control `single_32` at $N=64, v_w=0.32, t=45$ gives `fT_v_end = 6.41e-4` — `15.6×` below `d_32_s55_all`'s `9.98e-3` — and `FULL = 4.31e-9`, `5.3e-7` of multi-bubble `8.16e-3`. Notice the strong finite-$R_*/d_{\mathrm{wall}}$ sensitivity at $N=64$: the archived $N=192$ runs sit at $R_*/d_{\mathrm{wall}} = 44.0$, still single-resolution without a 3D continuum extrapolation.)*

**Answer to the constant-$v_w$ fit question (within the prescribed-deceleration model):** A constant-$v_w$ simulation evaluated at the path-averaged speed $v_{w,\mathrm{avg}} = D_{\max}/t_c$ **fails** to reproduce a strongly decelerating (`slow = 0.55`) transition within $10\%$: in `C^1` 3D runs it overpredicts `GW FULL` by **`+25.0%`–`+57.7%`** ($L_2 = 18.5\%\text{--}33.4\%$) while **underpredicting** $\langle f_{T,v}\rangle$ by **`1.40×`–`2.13×`** and `TT` by **`21%`–`32%`**, because early faster collisions lock in vorticity while late slower walls depress longitudinal acoustic energy. Conversely, substituting the *actual* measured post-completion $\bar U_f$ into $\Omega \propto \bar U_f^4$ predicts the total GW amplitude of `results_7` vs `results_0` to within `1.8%` (though spectral shape still differs by $L_2 = 15.4\%$).

## 5. Literature Comparison

- **Espinosa, Konstandin, No & Servant (2010)** [*JCAP* **06** (2010) 028, arXiv:1004.4187]: Our 1D spherical constant-$v_w$ Higgsless runs reproduce the analytical deflagration efficiency $\kappa$ within `1.2%–2.8%` for $v_w \in [0.232, 0.48]$ at $\alpha = 0.08$.
- **Hindmarsh, Huber, Rummukainen & Weir (2017)** [*PRD* **96**, 103520, arXiv:1704.05871, incl. erratum $\tilde\Omega_{\mathrm{GW}} \simeq 0.012$]: Our physical-unit conversion gives $\tilde\Omega_{\mathrm{pk}}^{\mathrm{proxy}} = 0.0191$ (`results_4`, $v_w=0.48, s=0$, cleanest peak resolved above bin 1) up to `0.0305–0.0344` as slower walls concentrate energy into fewer low-$k$ shells — consistent in order of magnitude with the acoustic sound-wave normalization (the modest factor $\sim 1.6\text{--}2.9$ reflects our discrete shell sum vs smooth spectral fit and box-fundamental concentration at low $v_w$).
- **Cutting, Hindmarsh & Weir (2020)** [*PRL* **125**, 021302, arXiv:1906.00480]: Full 3D scalar-field+fluid simulations found that reheated droplets slow deflagration bubble walls and drive large vorticity and kinetic-energy suppression. Our Higgsless runs omit dynamical wall backreaction and droplets, isolating pure prescribed global deceleration where `TT/FULL <= 6.50e-6`.
- **Jinno, Konstandin & Rubira (2020)** [arXiv:2010.00971] & **Jinno, Konstandin, Rubira & Stomberg (2023)** [*JCAP* **02** (2023) 011, arXiv:2209.04369]: Introduced the hybrid and Higgsless 3D frameworks underlying `solve.cpp`.
- **Athron, Balázs, Fowlie, Morris & Wu (2024)** [*Prog. Part. Nucl. Phys.* **135**, 104094, arXiv:2305.02357] *(posed review)*: Surveys how reheating and $v_w$ govern $\kappa$ and GW templates in FOPTs.
- **Krajewski, Lewicki & Zych (2024)** [*JHEP* (2024), arXiv:2402.15408]: Demonstrated via real-time 1D hydro simulations in local thermal equilibrium that transient wall-speed dynamics can depart significantly from steady-state analytical solutions, motivating time-dependent studies like `PC-3817`.
- **Tian, Wang & Balázs (2024)** [arXiv:2409.14505]: Evolved post-collision 1D fluids with realistic EoS in deflagrations and hybrids (assuming steady pre-collision $v_w$); our prescribed-deceleration runs complement this by isolating pre-collision deceleration effects in the bag EoS.
- **Caprini, Jinno, Konstandin, Roper Pol, Rubira & Stomberg (2025)** [*JHEP* **07** (2025) 217, arXiv:2409.03651]: Simulated Higgsless transitions at $\alpha = 0.0046, 0.05, 0.5$, finding stationary sound waves at weak $\alpha$ and power-law kinetic decay tied to nonlinearity/vorticity at intermediate/strong $\alpha$. At our $\alpha = 0.08$, post-completion $K(t)$ shows large coherent standing-wave oscillations (`12%–46%`) rather than rapid decay over $5 R_*$.
- **Bhusal, Blasi, Konstandin, Perboni & van de Vis (2026)** [*JCAP* (2026), arXiv:2603.22397] & **Wang, Tian & Balázs (2026)** [arXiv:2606.31571]: Recent progress modeling dynamical bubble slowdown/shrinking false-vacuum droplets and cosmic-expansion-induced nonlinear GW amplification — the exact physical ingredients **absent** from our $H = 0$, prescribed-$a(t)$ partial result.

## 6. Independent Verification

Run with pure Python 3 standard library only:

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

`verify.py` validates all `11/11` `data/manifest.json` SHA-256 and decompressed SHA-256 digests, identical 83-bubble geometry (`max|0.32 bt_0 - 0.48 bt_4| = 3.2e-5`), exact `t_complete` root matching `advance(t)`, energy (`<= 9.260e-13`) and momentum (`<= 7.883e-17`) conservation, monotonic `fv -> 0`, dissipative `S_T` budget, `fT_v`/`fT_q` reconstruction (`<= 4.896e-9`) and Parseval bounds (`<= 6.251e-5`) across `248` snapshots, Cauchy-Schwarz triangle inequalities across `1,344` GW bins, `gw_history` endpoint consistency, the `dK/dt` sign flip at `t = span` in `results_3`, all `audit_aux.json.gz` unit/1D/`N=64` differential checks, and **7/7 fail-closed real-observable tamper tests**. Verified byte-identical twice (`check_output.txt` SHA-256 `a073f3ff514e18ecff9f5a7b51a4ca3efa4c0c9f485b007340267a7f0d59df71`).
