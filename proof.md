# PC-3817: Audited Prescribed-Deceleration Sensitivity Study, `t = span` Wall-Speed Jump Fix, Patched $N=192$ Reruns, and Resolution-Convergence Audit in 3D Deflagrations

Machine-verified **partial computational result** for Physics Commons problem **`PC-3817`** (`PC-003817`: *Plasma reheating and time-dependent bubble-wall speed effects on gravitational-wave fits in deflagrations and hybrids*).

> **Honest scope boundary (and critical defect disclosure):** The 8 original archived $N = 192$ 3D runs (`data/results_0.json.gz`–`data/results_7.json.gz`, exact solver `data/solve.cpp.gz`) and **2 new patched $N = 192$, `slow = 0.55` reruns** (`data/results_3_fixed.json.gz`, `data/results_7_fixed.json.gz`, patched solver `data/solve_fixed.cpp.gz`) perform a **paired uniform-deceleration sensitivity test** in a **Higgsless bag-EoS relativistic fluid** ($\alpha = 0.08$, $c_s^2 = 1/3$, $d_{\mathrm{wall}} = 1.0$, $\Delta x = 1$, $\Delta t = 0.25$, $H R_* = 0$, single realization `seed = 3817`, $N_b = 83$, $R_* = 44.0158$, $t_{\mathrm{end}} = t_c + 5 R_*$). They prescribe wall motion on a **single global clock** $a(t)$ — there is **no microscopic friction law, no local plasma-temperature feedback $v_w(T)$, no reheated-droplet stalling, no cosmic expansion ($H=0$), no multi-seed ensemble, no 3D continuum extrapolation ($d_{\mathrm{wall}} = 1.0$ fixed in grid units), and no hybrid/detonation branch** ($v_w \in \{0.32, 0.48\} < c_s$).
>
> Moreover, our line-by-line audit uncovered a **major bug in `advance(t)`** affecting **all 6 original nonzero-`slow` archived $N=192$ shards (`results_1..3, 5..7`)**: `std::clamp(t/span, 0., 1.)` clamps the *average* deceleration factor rather than the wall speed, causing the instantaneous speed $v_w^{\mathrm{eff}}(t) = da/dt$ to **jump discontinuously UP** at $t = \mathrm{span}$ (`+8.82%` at `slow=0.15`, `+26.92%` at `slow=0.35`, **`+61.11%`** at `slow=0.55`). Accordingly, **all original `slow > 0` $N=192$ shards remain segregated as bug-affected diagnostics**. In Revision 2, we reran both `slow = 0.55` cases at full **$N = 192$** with `solve_fixed.cpp` (`C^1` velocity-hold + Nyquist fix + deduplicated final row) plus an **18-run resolution scan** ($N \in \{32, 48, 80, 128\}$ in `data/audit_aux.json.gz`), anchoring physical deceleration trends at $N = 192$ against the clean `slow = 0` baselines (`results_0`, `results_4`). The earlier revision-1 claim that $\langle K f_{T,q}\rangle$ reverses sign at $v_w = 0.32$ (`+3.19%` at $N=64$) is **withdrawn** (patched $N=192$ gives **`-7.09%`**), and **all $N = 64$ percentages and fitted constant-$v_w$ speeds are explicitly NOT resolution-converged**.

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
   - **Smoking gun inside the archived $N=192$ data:** Mean $dK/dt$ across $[t_{\mathrm{span}}-30, t_{\mathrm{span}}]$ vs $[t_{\mathrm{span}}, t_{\mathrm{span}}+30]$ declines smoothly in clean `results_0` (`slow=0`: `+6.642e-5 → +2.913e-5`), reverses upward `2.87×` in bug-affected `results_2` (`slow=0.35`: `+2.188e-5 → +6.280e-5`), and **flips sign** in bug-affected `results_3` (`slow=0.55`: **`-1.172e-5 → +3.527e-5`**).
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

> **Important:** Only `results_0` and `results_4` (`slow = 0`) are clean original $N=192$ baselines; `results_3_fixed` and `results_7_fixed` are the **patched (`C^1`+Nyquist) $N=192$, `slow = 0.55` reruns** (`solve_fixed.cpp`, `dt = 0.25`, `gw_every = 2`, exact identical 83-bubble catalog, zero duplicate final row, $|\Delta E|/E_0 \le 9.260 \times 10^{-13}$, $|\langle S_x\rangle| \le 8.230 \times 10^{-17}$). All six original `slow > 0` rows (`results_1..3, 5..7`) remain **bug-affected by the `t = span` velocity jump** and are archived solely for audit transparency and bug quantification. Physical deceleration trends are anchored on `results_{3,7}_fixed` vs `results_{0,4}` (Section 4.2).

| Shard | Tier | $v_w$ | `slow` | $t_c$ | $t_c^{C^1}$ | $v_{w,\mathrm{avg}}$ | $v_w$ jump at `span` | $\Delta t_{\mathrm{eff,max}}$ | $\langle K\rangle_{\mathrm{post}}/\alpha$ | $\kappa_{\mathrm{Esp}}(v_{w,\mathrm{avg}})$ | $\bar U_f$ | $\langle f_{T,v}\rangle$ | $\langle K f_{T,q}\rangle$ | $\Omega_{\mathrm{tot}}/(H_*R_*)^2$ | $(d\Omega/d\ln k)_{\mathrm{pk}}/(H_*R_*)^2$ | $k_{\mathrm{pk}}R_*$ | $\tilde\Omega_{\mathrm{pk}}^{\mathrm{proxy}}$ | `TT/F` | `nonLL` | $b_1/F$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `results_0` | **clean baseline** | 0.32 | 0.00 | 286.17 | 286.17 | 0.320 | 1.000× | 0.00 | 0.1004 | 0.1113 | 0.0754 | 4.13e-3 | 3.08e-5 | 3.41e-5 | 2.62e-5 | 2.88 | 0.0305 | 2.57e-6 | 0.0116 | 0.275 |
| `results_1` | `span`-jump *(bug-affected)* | 0.32 | 0.15 | 309.38 | 311.42 | 0.296 | 1.088× | 22.63 | 0.0865 | 0.0993 | 0.0700 | 4.48e-3 | 2.92e-5 | 2.71e-5 | 2.20e-5 | 2.88 | 0.0344 | 2.59e-6 | 0.0069 | 0.369 |
| `results_2` | `span`-jump *(bug-affected)* | 0.32 | 0.35 | 346.88 | 363.22 | 0.264 | 1.269× | 59.21 | 0.0665 | 0.0845 | 0.0614 | 5.58e-3 | 2.76e-5 | 1.63e-5 | 1.13e-5 | 2.88 | 0.0300 | 3.29e-6 | 0.0065 | 0.562 |
| `results_3` | `span`-jump *(bug-affected)* | 0.32 | 0.55 | 394.72 | 461.06 | 0.232 | **1.611×** | 105.88 | 0.0499 | 0.0709 | 0.0531 | 6.38e-3 | 2.32e-5 | 9.81e-6 | 7.30e-6 | **1.44** | 0.0343 | 3.73e-6 | 0.0128 | **0.744** |
| **`results_3_fixed`** | **patched `C^1`+Nyq** | **0.32** | **0.55** | **461.06** | **461.06** | **0.199** | **1.000×** | 105.88 | **0.0316** | **0.0579** | **0.0423** | **1.38e-2** | **2.87e-5** | **5.63e-6** | **4.49e-6** | **1.44** | **0.0527** | **7.95e-6** | **0.0048** | **0.798** |
| `results_4` | **clean baseline** | 0.48 | 0.00 | 190.78 | 190.78 | 0.480 | 1.000× | 0.00 | 0.1593 | 0.2234 | 0.0950 | 4.39e-3 | 5.27e-5 | 5.65e-5 | 4.15e-5 | 7.20 | 0.0191 | 6.50e-6 | 0.0176 | 0.063 |
| `results_5` | `span`-jump *(bug-affected)* | 0.48 | 0.15 | 206.25 | 207.62 | 0.444 | 1.088× | 15.09 | 0.1476 | 0.1915 | 0.0914 | 4.54e-3 | 4.98e-5 | 5.52e-5 | 4.25e-5 | 5.76 | 0.0228 | 5.28e-6 | 0.0171 | 0.080 |
| `results_6` | `span`-jump *(bug-affected)* | 0.48 | 0.35 | 231.25 | 242.15 | 0.396 | 1.269× | 39.48 | 0.1218 | 0.1560 | 0.0830 | 4.85e-3 | 4.35e-5 | 4.57e-5 | 3.13e-5 | 4.32 | 0.0247 | 3.89e-6 | 0.0147 | 0.156 |
| `results_7` | `span`-jump *(bug-affected)* | 0.48 | 0.55 | 263.15 | 307.37 | 0.348 | **1.611×** | 70.59 | 0.0973 | 0.1265 | 0.0742 | 4.70e-3 | 3.41e-5 | 3.26e-5 | 2.57e-5 | 2.88 | 0.0318 | 2.83e-6 | 0.0082 | 0.345 |
| **`results_7_fixed`** | **patched `C^1`+Nyq** | **0.48** | **0.55** | **307.37** | **307.37** | **0.298** | **1.000×** | 70.59 | **0.0789** | **0.1003** | **0.0668** | **6.90e-3** | **4.03e-5** | **2.29e-5** | **1.95e-5** | **2.88** | **0.0367** | **4.54e-6** | **0.0051** | **0.364** |

**Archived & patched $N=192$ audit diagnostics:**
1. **Clean `slow = 0` baselines (`results_0`, `results_4`):** Post-completion $K(t)$ oscillates at period $T_{\mathrm{peak}} \approx 153\text{--}174$, matching the theoretical $k_1$ standing-wave energy period $L/(2c_s) = 192/(2/\sqrt{3}) = 166.3$. Pure vortical `TT/FULL` is `2.57e-6` (`results_0`) and `6.50e-6` (`results_4`), with `nonLL = 1 - LL/FULL = 1.16%` and `1.76%`, and box-fundamental fraction `b_1/F = 0.275` (`results_0`) vs `0.063` (`results_4`, peak cleanly resolved at $k_{\mathrm{pk}}R_* = 7.20$).
2. **Patched $N=192$, `slow = 0.55` reruns (`results_3_fixed`, `results_7_fixed`):** Both ran with `solve_fixed.cpp` (`fix_nyq = true`, `fix_adv = true`, `mode = all`, exact same 83-bubble catalog; `results_3_fixed`: `2763` steps, `581.9s`; `results_7_fixed`: `2135` steps, `404.3s`). In `results_3_fixed`, `b_1/F = 0.798` ($k_{\mathrm{pk}} R_* = 1.44$), `TT/FULL = 7.95e-6`, `nonLL = 0.48%`, dissipative $\mathbf{S}_T$ budget `-0.119`, modes $b \ge 95$ hold `8.64e-9` of `PL_v` (`3.90e-7` of `PT_v`), and post-`span` $dK/dt$ drops by more than half from `+3.527e-5` (`results_3`) to `+1.722e-5` (still positive because bubble completion continues until $t_c = 461.06$). In `results_7_fixed`, `b_1/F = 0.364` ($k_{\mathrm{pk}} R_* = 2.88$), `TT/FULL = 4.54e-6`, `nonLL = 0.51%`, dissipative $\mathbf{S}_T$ budget `-0.173`, modes $b \ge 95$ hold `1.25e-7` of `PL_v` (`9.11e-6` of `PT_v`), and post-`span` $dK/dt$ reverses cleanly from `+1.612e-5` (`results_7`) to **`-2.134e-5`**. Note that `results_0 → results_3`'s archived `Omega_tot` drop (`-71.24%`), `<f_T,v>` rise (`+54.63%`), and `<K f_T,q>` drop (`-24.78%`) were severely distorted by the `+61.1%` velocity jump; **Section 4.2 gives the clean patched $N=192$ trends** (including **`-7.09%`** on $\langle K f_{T,q}\rangle$ at $v_w = 0.32$, **withdrawing** the revision-1 $N=64$ sign-reversal claim).
3. **All-shard test of the naive $\bar U_f^4$ scaling rule (no uniform `1.8%` claim):** Computing $(\bar U_{f,i}/\bar U_{f,0})^4 \big/ (\mathrm{FULL}_i/\mathrm{FULL}_0)$ across **all 8 archived shards** relative to clean `results_0` shows that a pure $\bar U_f^4$ rule does **not** hold uniformly — the near-unity value for `results_7 / results_0` (`0.984`, i.e., `1.6%` exact / `1.8%` from 4-digit rounded $\bar U_f$) is an **accidental cancellation** between the clean baseline offset (`results_4 / results_0 = 1.520`, reflecting the different spectral peak and shell coherence time) and the downward within-branch drift across the bug-affected `v_w = 0.48` shards:

| Shard | Tier | $v_w$ | `slow` | $(\bar U_{f,i}/\bar U_{f,0})^4$ | $\mathrm{FULL}_i/\mathrm{FULL}_0$ | `pred / actual` vs `results_0` | `pred / actual` within $v_w$ branch |
|---|---|---:|---:|---:|---:|---:|---:|
| `results_0` | **clean** | 0.32 | 0.00 | 1.000 | 1.000 | **1.000** | 1.000 |
| `results_1` | `span`-jump *(bug-affected)* | 0.32 | 0.15 | 0.743 | 0.793 | **0.937** | 0.937 |
| `results_2` | `span`-jump *(bug-affected)* | 0.32 | 0.35 | 0.439 | 0.479 | **0.917** | 0.917 |
| `results_3` | `span`-jump *(bug-affected)* | 0.32 | 0.55 | 0.247 | 0.288 | **0.858** | 0.858 |
| `results_4` | **clean** | 0.48 | 0.00 | 2.519 | 1.657 | **1.520** | 1.000 |
| `results_5` | `span`-jump *(bug-affected)* | 0.48 | 0.15 | 2.162 | 1.617 | **1.337** | 0.880 |
| `results_6` | `span`-jump *(bug-affected)* | 0.48 | 0.35 | 1.471 | 1.339 | **1.099** | 0.723 |
| `results_7` | `span`-jump *(bug-affected)* | 0.48 | 0.55 | 0.940 | 0.955 | **0.984** | 0.648 |

*(Even between the two **clean** `slow = 0` baselines, `results_4` vs `results_0`, $\bar U_f^4$ overpredicts the GW ratio by **`+52.0%`**. On the **patched $N = 192$, `slow = 0.55` reruns**, within-branch `pred / actual` is **`0.600`** for `results_3_fixed / results_0` and **`0.606`** for `results_7_fixed / results_4` [vs `results_0`: **`0.920`**, again an accidental cancellation with the `1.520` baseline offset]. Thus total GW power cannot be predicted from $\bar U_f^4$ alone without the wavenumber/lifetime factor.)*

## 4. Differential Bug Quantification, Patched Deceleration Physics, and Constant-$v_w$ Scan (`data/audit_aux.json.gz`)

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
| `slow055_0.32_c1` | 0.320 | 0.55 | 0.144 | 0.05614 | **0.03891** | **0.03240** | 1.026 | `-64.6%` vs `s=0`; `-29.2%` vs `const_0.1986` |
| `const_0.48_Nr1600` | 0.480 | 0.00 | 0.480 | 0.21843 | 0.21843 | 0.15796 | 1.361 | vs Espinosa `0.2234` (`-2.2%`) |
| `const_0.348_Nr1600` | 0.348 | 0.00 | 0.348 | 0.12482 | 0.12482 | 0.09322 | 1.164 | vs Espinosa `0.1265` (`-1.3%`) |
| `const_0.2979_Nr1600` | 0.298 | 0.00 | 0.298 | 0.09892 | 0.09892 | 0.07568 | 1.118 | $C^1$ path-avg control |
| `slow055_0.48_orig` | 0.480 | 0.55 | **0.348** | 0.10942 | **0.11557** | **0.09196** | 1.161 | `+43.0%` vs `c1` (`-47.1%` vs `s=0`) |
| `slow055_0.48_c1` | 0.480 | 0.55 | 0.216 | 0.10944 | **0.08083** | **0.05204** | 1.061 | `-63.0%` vs `s=0`; `-18.3%` vs `const_0.2979` |

The `orig` clamp bug launches a **spurious late shock spike** in `slow055_0.32_orig` (`u_max = 0.07610`, `2.35×` above `C^1`'s `0.03240` and even above `const_0.232`'s `0.05592`), inflating $\kappa_{\mathrm{end}}$ by **`+56.1%`** ($v_w=0.32$) and **`+43.0%`** ($v_w=0.48$). Under clean `C^1` deceleration (`slow = 0 → 0.55`), $\kappa_{\mathrm{end}}$ falls **`-64.6%`** ($v_w=0.32$) and **`-63.0%`** ($v_w=0.48$) — vs only `-44.8%` and `-47.1%` in the bug-affected `orig` runs — and matching by the path-averaged speed $v_{w,\mathrm{avg}}$ overpredicts $\kappa_{\mathrm{end}}$ by `+41.3%` ($0.05498/0.03891$) and `+22.4%` ($0.09892/0.08083$).

### 4.2 Patched $N = 192$ Deceleration Trends, Resolution-Convergence Scan ($N = 32 \text{--} 192$), and Differential Ablation

All primary 3D deceleration conclusions are now anchored on the **patched (`C^1` + Nyquist) $N = 192$, `slow = 0.55` reruns** (`results_3_fixed.json.gz`, `results_7_fixed.json.gz`) compared against the clean `slow = 0` baselines (`results_0.json.gz`, `results_4.json.gz`). *(Baseline note: at `slow = 0`, `advance(t) = v_w t` is identical between `solve.cpp` and `solve_fixed.cpp`; the only difference is the Nyquist fix, whose differential impact is `< 0.001%` on `K_avg`, `fT_v_avg`, `GW FULL`, and `MIX_LT` at $N=64$, and modes $b \ge 95$ hold $\le 1.71 \times 10^{-6}$ of `PL_v` and $\le 2.20 \times 10^{-4}$ of `PT_v` at $N=192$.)*

**Primary $N = 192$ deceleration table (`slow: 0 → 0.55`, patched vs bug-affected `orig`):**

| Comparison (`N = 192`) | $\Delta\langle K\rangle_{\mathrm{post}}$ | $\Delta\langle f_{T,v}\rangle_{\mathrm{post}}$ | $\Delta\langle f_{T,q}\rangle_{\mathrm{post}}$ | $\Delta\langle K f_{T,q}\rangle_{\mathrm{post}}$ | $\Delta\mathrm{FULL}$ | $\Delta\mathrm{TT}$ | $\Delta\mathrm{MIX}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Patched `results_3_fixed / results_0` ($v_w=0.32$)** | **`-68.54%`** | **`+233.65%`** | **`+254.53%`** | **`-7.09%`** | **`-83.51%`** | **`-49.09%`** | **`-80.43%`** |
| Bug-affected `results_3 / results_0` ($v_w=0.32$) | `-50.32%` | `+54.63%` | `+69.92%` | `-24.78%` | `-71.24%` | `-58.35%` | `-74.85%` |
| Fix shift `results_3_fixed / results_3` ($v_w=0.32$) | `-36.68%` | `+115.77%` | — | `+23.51%` | `-42.64%` | `+22.25%` | `-22.20%` |
| **Patched `results_7_fixed / results_4` ($v_w=0.48$)** | **`-50.47%`** | **`+57.12%`** | **`+61.15%`** | **`-23.52%`** | **`-59.48%`** | **`-71.69%`** | **`-68.65%`** |
| Bug-affected `results_7 / results_4` ($v_w=0.48$) | `-38.92%` | `+7.11%` | — | `-35.18%` | `-42.39%` | `-74.89%` | `-63.03%` |
| Fix shift `results_7_fixed / results_7` ($v_w=0.48$) | `-18.91%` | `+46.70%` | — | `+17.99%` | `-29.67%` | `+12.73%` | `-15.20%` |

**Resolution-convergence scan (`18` new patched runs in `data/audit_aux.json.gz`, `solve_fixed` `mode=all`, `d_wall = 1.0`; `slow: 0 → 0.55`):**

*Branch $v_w = 0.32$:*

| Resolution | $\Delta t$ | $R_*/d_{\mathrm{wall}}$ | $\Delta\langle K\rangle_{\mathrm{post}}$ | $\Delta\langle f_{T,v}\rangle_{\mathrm{post}}$ | $\Delta\langle K f_{T,q}\rangle_{\mathrm{post}}$ | $\Delta\mathrm{FULL}$ | $\Delta\mathrm{TT}$ | $\Delta\mathrm{MIX}$ | `bin1` (`s=0.55`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $N = 32$ | 0.25 | 7.34 | `-65.94%` | `+428.05%` | **`+33.70%`** | `-84.88%` | `-11.27%` | `-77.27%` | `92.63%` |
| $N = 48$ | 0.25 | 11.00 | `-65.83%` | `+304.91%` | **`+12.07%`** | `-83.72%` | `-28.26%` | `-77.49%` | `88.27%` |
| $N = 64$ *(not converged)* | 0.25 | 14.67 | `-66.39%` | `+264.13%` | **`+3.19%`** | `-83.40%` | `-37.97%` | `-78.25%` | `85.37%` |
| $N = 80$ | 0.50 | 18.34 | `-66.60%` | `+246.63%` | **`-0.09%`** | `-83.18%` | `-43.45%` | `-78.62%` | `83.36%` |
| $N = 80$ | 0.25 | 18.34 | `-66.67%` | `+247.30%` | **`-0.26%`** | `-83.17%` | `-43.32%` | `-78.64%` | `83.36%` |
| $N = 128$ | 0.25 | 29.34 | `-67.71%` | `+237.81%` | **`-4.00%`** | `-83.31%` | `-47.41%` | `-79.73%` | `80.86%` |
| **$N = 192^*$** | **0.25** | **44.02** | **`-68.54%`** | **`+233.65%`** | **`-7.09%`** | **`-83.51%`** | **`-49.09%`** | **`-80.43%`** | **`79.82%`** |

*Branch $v_w = 0.48$:*

| Resolution | $\Delta t$ | $R_*/d_{\mathrm{wall}}$ | $\Delta\langle K\rangle_{\mathrm{post}}$ | $\Delta\langle f_{T,v}\rangle_{\mathrm{post}}$ | $\Delta\langle K f_{T,q}\rangle_{\mathrm{post}}$ | $\Delta\mathrm{FULL}$ | $\Delta\mathrm{TT}$ | $\Delta\mathrm{MIX}$ | `bin1` (`s=0.55`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $N = 32$ | 0.25 | 7.34 | `-15.86%` | `+47.22%` | `+14.49%` | `-35.68%` | `+16.03%` | `-29.09%` | `60.51%` |
| $N = 48$ | 0.25 | 11.00 | `-27.49%` | `+37.64%` | `-7.87%` | `-43.03%` | `-41.12%` | `-42.66%` | `48.11%` |
| $N = 64$ *(not converged)* | 0.25 | 14.67 | `-34.75%` | `+42.10%` | `-13.71%` | `-48.63%` | `-53.87%` | `-52.22%` | `43.03%` |
| $N = 80$ | 0.25 | 18.34 | `-39.35%` | `+46.66%` | `-16.52%` | `-52.04%` | `-59.76%` | `-57.39%` | `40.20%` |
| $N = 128$ | 0.25 | 29.34 | `-46.51%` | `+54.31%` | `-20.52%` | `-56.95%` | `-67.58%` | `-64.70%` | `37.33%` |
| **$N = 192^*$** | **0.25** | **44.02** | **`-50.47%`** | **`+57.12%`** | **`-23.52%`** | **`-59.48%`** | **`-71.69%`** | **`-68.65%`** | **`36.37%`** |

*(Starred $N = 192^*$ uses `results_0`/`results_4` as `slow = 0` baselines.)*

**Withdrawal of the $\langle K f_{T,q}\rangle$ sign-reversal claim:** The revision-1 claim that $\langle K f_{T,q}\rangle$ reverses sign to positive at $v_w = 0.32, s = 0.55$ (`+3.19%` at $N=64$) is **explicitly withdrawn**. As independently flagged in review and confirmed across our 6-resolution scan, $\Delta\langle K f_{T,q}\rangle$ falls monotonically from `+33.70%` ($N=32$) $\to$ `+12.07%` ($N=48$) $\to$ `+3.19%` ($N=64$) $\to$ **`-0.09%`** ($N=80$, `dt = 0.5`) / **`-0.26%`** ($N=80$, `dt = 0.25`) $\to$ **`-4.00%`** ($N=128$) $\to$ **`-7.09%`** ($N=192$). Fixing the `t = span` jump bug *does* consistently soften the drop (`-24.78% → -7.09%` at $v_w=0.32$; `-35.18% → -23.52%` at $v_w=0.48$) and deepens both the `GW FULL` drop (`-71.24% → -83.51%`; `-42.39% → -59.48%`) and the $\langle f_{T,v}\rangle$ rise (`+54.63% → +233.65%`; `+7.11% → +57.12%`), **without** flipping the sign of $\langle K f_{T,q}\rangle$ at $N=192$. Also note that even $N=128 \to 192$ still drifts by `2.5–4.0` percentage points (because $d_{\mathrm{wall}} = 1.0$ stays fixed in grid units, increasing $R_*/d_{\mathrm{wall}}$ linearly with $N$), so **no 3D continuum extrapolation is claimed**.

**$N = 64$ differential ablation and convergence checks (*all $N = 64$ percentages below are NOT resolution-converged*):** Throughout Sections 4.2 and 4.3, **every `L2` is normalized to the first-listed target spectrum**: $L_2^{\mathrm{tgt}} = \|F_{\mathrm{cmp}} - F_{\mathrm{tgt}}\|_2 / \|F_{\mathrm{tgt}}\|_2$.

| Comparison ($N = 64$, *not resolution-converged*; `target` vs `ref`) | $\Delta\langle K\rangle_{\mathrm{post}}$ | $\Delta\langle f_{T,v}\rangle_{\mathrm{post}}$ | $\Delta\langle K f_{T,q}\rangle_{\mathrm{post}}$ | $\Delta\mathrm{FULL}$ | $\Delta\mathrm{TT}$ | $\Delta\mathrm{MIX}$ | $L_2^{\mathrm{tgt}}(\mathrm{FULL})$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Nyquist fix only (`0.32, s=0.55`) | `0.00%` | `0.00%` | `0.00%` | `0.00%` | `0.00%` | `0.00%` | `0.00%` |
| Nyquist fix only (`0.32, s=0.00`) | `0.00%` | `0.00%` | `0.00%` | `0.00%` | `+0.04%` | `0.00%` | `0.00%` |
| `C^1` hold + Nyquist vs `orig` (`0.32, s=0.55`) | `-37.98%` | `+115.46%` | `+19.49%` | `-45.07%` | `+28.22%` | `-23.26%` | `73.58%` *(ref: `42.48%`)* |
| `C^1` hold + Nyquist vs `orig` (`0.48, s=0.55`) | `-15.31%` | `+24.40%` | `+4.03%` | `-30.23%` | `+2.12%` | `-13.60%` | `39.86%` *(ref: `28.56%`)* |
| Patched `slow: 0 → 0.55` (`0.32`, `C^1`+Nyq) | `-66.39%` | `+264.13%` | `+3.19%` | `-83.40%` | `-37.97%` | `-78.25%` | `334.86%` *(vs s=0: `83.95%`)* |
| Bug-affected `orig` `slow: 0 → 0.55` (`0.32`) | `-45.81%` | `+69.00%` | `-13.65%` | `-69.78%` | `-51.62%` | `-71.66%` | `168.60%` *(vs s=0: `73.21%`)* |
| Patched `slow: 0 → 0.55` (`0.48`, `C^1`+Nyq) | `-34.75%` | `+42.10%` | `-13.71%` | `-48.63%` | `-53.87%` | `-52.22%` | `101.24%` *(vs s=0: `72.67%`)* |
| Bug-affected `orig` `slow: 0 → 0.55` (`0.48`) | `-22.95%` | `+14.23%` | `-17.06%` | `-26.38%` | `-54.83%` | `-44.70%` | `76.15%` *(vs s=0: `76.29%`)* |
| `dt=0.125, gw=1` vs `dt=0.25, gw=2` (`0.32, s=0`) | `+0.01%` | `+0.03%` | — | `+0.03%` | `-0.05%` | `+0.05%` | `0.03%` |
| `dwall=1.5` vs `1.0` (`0.32, s=0`, $R_*/d=9.8$ vs $14.7$) | `-13.78%` | `-13.95%` | — | `-22.55%` | `-49.03%` | `-38.57%` | `20.91%` |
| `dwall=1.5` vs `1.0` (`0.48, s=0`, $R_*/d=9.8$ vs $14.7$) | `-11.85%` | `-13.69%` | — | `-19.59%` | `-44.11%` | `-32.88%` | `18.20%` |

*(Isolated single-bubble control `single_32` at $N=64, v_w=0.32, t=45$ gives `fT_v_end = 6.41e-4` — `15.6×` below `d_32_s55_all`'s `9.98e-3` — and `FULL = 4.31e-9`, `5.3e-7` of multi-bubble `8.16e-3`. Notice how strong the finite-$R_*/d_{\mathrm{wall}}$ sensitivity is — matching the $N=32 \to 192$ drift documented above.)*

### 4.3 Patched 3D $N = 64$ Constant-$v_w$ Scan (`26` Total $N=64$ Runs — **NOT Resolution-Converged**)

> **Resolution caveat:** All percentages and fitted constant-$v_w$ speeds in this subsection (`v_w = 0.17728`, `0.27240`) were measured **solely at $N = 64$ ($R_*/d_{\mathrm{wall}} = 14.67$)** and are **NOT resolution-converged** (they were not rerun at $N = 192$; Section 4.2 shows substantial $N = 64 \to 192$ drift, especially on $v_w = 0.48$).

To separate the **path-averaged** constant-$v_w$ test from a **fitted** constant-$v_w$ test, we ran 9 additional constant-$v_w$ runs (`c_0144`, `c_0170`, `c_0176`, `c_01773`, `c_0180`, `c_0216`, `c_0270`, `c_02724`, `c_0280`) using the patched solver (`mode=all`, identical 83-bubble realization, `dE_rel_max = 3.704e-12`, `Px <= 5.67e-16`, `final = true`, `fv_end = 0`). Below we report **total GW power**, **amplitude-normalized spectral shape** $L_{2,\mathrm{shape}}^{\mathrm{tgt}}$ (comparing $F/\sum F$, plus $kF/\sum kF$), and **$\langle f_{T,v}\rangle_{\mathrm{post}}$** separately, with **every $L_2$ normalized to the decelerating `C^1`+Nyquist target**. (All differences are `control / target - 1`.)

**Target A: `d_32_s55_all` ($v_w = 0.32$, `slow = 0.55`, `C^1`+Nyquist; $v_{w,\mathrm{end}} = 0.144$, $v_{w,\mathrm{avg}}^{C^1} = 0.1986$, `bin1 = 85.4%`, $k_{\mathrm{pk}}R_* = 1.44$):**

| Control | $v_w$ | Role | $\Delta\mathrm{FULL}$ | $L_2^{\mathrm{tgt}}$ | $L_{2,\mathrm{shape}}^{\mathrm{tgt}}(F)$ | $L_{2,\mathrm{shape}}^{\mathrm{tgt}}(kF)$ | $\Delta\langle K\rangle$ | $\Delta\langle f_{T,v}\rangle$ | `fTv` ratio | $\Delta\mathrm{TT}$ | $\Delta\mathrm{MIX}$ | `bin1` | `Uf^4 p/a` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `c_0144` | 0.14400 | terminal | `-68.42%` | `66.89%` | `7.54%` | `13.87%` | `-50.77%` | `+14.75%` | `1.147×` | `-63.89%` | `-75.48%` | `90.3%` | `0.767` |
| `c_0170` | 0.17000 | bracket low | `-18.58%` | `17.79%` | `1.36%` | `2.64%` | `-16.05%` | `-21.48%` | `0.785×` | `-32.97%` | `-53.08%` | `86.3%` | `0.866` |
| `c_0176` | 0.17600 | bracket low | `-3.35%` | `3.63%` | `0.72%` | `1.38%` | `-6.26%` | `-30.04%` | `0.700×` | `-30.21%` | `-46.55%` | `85.1%` | `0.909` |
| **`c_01773`** | **0.17728** | **fitted `FULL`** | **`+0.08%`** | **`1.07%`** | **`1.11%`** | **`1.94%`** | `-4.03%` | **`-31.75%`** | **`0.683×`** | `-29.95%` | `-45.19%` | `84.8%` | `0.920` |
| `c_0180` | 0.18000 | bracket high | `+7.41%` | `6.50%` | `2.03%` | `3.41%` | `+0.69%` | `-35.22%` | `0.648×` | `-29.61%` | `-41.95%` | `84.2%` | `0.944` |
| `c_0199` | 0.19862 | path-avg | **`+57.69%`** | **`49.57%`** *(ctrl: `33.37%`)* | `9.86%` | `15.94%` | `+34.87%` | **`-52.97%`** | **`0.470×`** | `-31.54%` | `-8.54%` | `79.1%` | `1.153` |

*(For reference, bug-affected `orig (0.32, 0.55)` vs `c_0232` has `ctrl/tgt - 1 = +39.27%`, $L_2^{\mathrm{tgt}} = 32.58\%$ [ctrl: `26.28%`], $L_{2,\mathrm{shape}}^{\mathrm{tgt}}(F) = 21.70\%$, and `fTv` ratio `0.707×`.)*

**Target B: `d_48_s55_all` ($v_w = 0.48$, `slow = 0.55`, `C^1`+Nyquist; $v_{w,\mathrm{end}} = 0.216$, $v_{w,\mathrm{avg}}^{C^1} = 0.2979$, `bin1 = 43.0%`, $k_{\mathrm{pk}}R_* = 2.88$):**

| Control | $v_w$ | Role | $\Delta\mathrm{FULL}$ | $L_2^{\mathrm{tgt}}$ | $L_{2,\mathrm{shape}}^{\mathrm{tgt}}(F)$ | $L_{2,\mathrm{shape}}^{\mathrm{tgt}}(kF)$ | $\Delta\langle K\rangle$ | $\Delta\langle f_{T,v}\rangle$ | `fTv` ratio | $\Delta\mathrm{TT}$ | $\Delta\mathrm{MIX}$ | `bin1` | `Uf^4 p/a` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `c_0216` | 0.21600 | terminal | `-51.27%` | `54.20%` | `59.27%` | `63.37%` | `-32.61%` | **`-0.85%`** | `0.992×` | `-60.56%` | `-64.55%` | `73.2%` | `0.932` |
| `c_0232` | 0.23200 | bracket low | `-39.50%` | `43.68%` | `46.65%` | `48.20%` | `-21.88%` | `-13.74%` | `0.863×` | `-55.26%` | `-52.71%` | `67.1%` | `1.009` |
| `c_0270` | 0.27000 | bracket low | `-2.42%` | `16.02%` | `16.88%` | `16.10%` | `-1.17%` | `-26.39%` | `0.736×` | `-33.80%` | `-25.66%` | `51.9%` | `1.001` |
| **`c_02724`** | **0.27240** | **fitted `FULL`** | **`-0.03%`** | **`15.08%`** | **`15.10%`** | **`14.22%`** | `-0.04%` | **`-26.75%`** | **`0.732×`** | `-32.50%` | `-23.92%` | `51.0%` | `1.000` |
| `c_0280` | 0.28000 | bracket high | `+7.92%` | `14.94%` | `10.23%` | `8.89%` | `+3.48%` | `-27.58%` | `0.724×` | `-28.96%` | `-18.09%` | `48.4%` | `0.992` |
| `c_0298` | 0.29793 | path-avg | **`+25.03%`** | **`22.65%`** *(ctrl: `18.51%`)* | **`3.95%`** | `6.79%` | `+11.41%` | **`-28.44%`** | **`0.716×`** | `-21.08%` | `-3.01%` | `42.0%` | `0.993` |

*(For reference, bug-affected `orig (0.48, 0.55)` vs `c_0348` has `ctrl/tgt - 1 = +14.74%`, $L_2^{\mathrm{tgt}} = 31.47\%$ [ctrl: `30.48%`], $L_{2,\mathrm{shape}}^{\mathrm{tgt}}(F) = 30.89\%$, and `fTv` ratio `0.921×`.)*

**Constant-$v_w$ fit conclusion (*measured at $N = 64$, `slow = 0.55` only — NOT resolution-converged*):**
1. **Path-averaged speed fails total power:** Evaluating a constant-$v_w$ run at $v_{w,\mathrm{avg}} = D_{\max}/t_c$ overpredicts total `GW FULL` by **`+57.69%`** ($v_w=0.32$ vs `0.1986`, $L_2^{\mathrm{tgt}} = 49.57\%$, $L_{2,\mathrm{shape}}^{\mathrm{tgt}} = 9.86\%$) and **`+25.03%`** ($v_w=0.48$ vs `0.2979`, $L_2^{\mathrm{tgt}} = 22.65\%$, $L_{2,\mathrm{shape}}^{\mathrm{tgt}} = 3.95\%$), while underpredicting $\langle f_{T,v}\rangle$ by `2.13×` (`0.470×`) and `1.40×` (`0.716×`).
2. **A fitted constant $v_w$ *does* match total GW power** — at `v_w ≈ 0.17728` (`+0.08%`) for `(0.32, slow=0.55)` and `v_w ≈ 0.27240` (`-0.03%`) for `(0.48, slow=0.55)` — lying between the terminal and path-averaged speeds.
3. **Observables separate sharply once `bin1` is not saturated (`v_w = 0.48, slow = 0.55`):** No single constant $v_w$ matches total power, spectral shape, and $\langle f_{T,v}\rangle$ simultaneously:
   - `v_w = 0.216` (terminal) matches $\langle f_{T,v}\rangle$ (`-0.85%`), but misses `FULL` (`-51.27%`) and shape ($L_{2,\mathrm{shape}}^{\mathrm{tgt}} = 59.27\%$, `bin1 = 73.2% vs 43.0%`).
   - `v_w = 0.2724` (power-fitted) matches `FULL` (`-0.03%`) and $\langle K\rangle$ (`-0.04%`), but leaves a **`15.10%` spectral-shape mismatch** (`14.22%` on $kF$; `bin1 = 51.0% vs 43.0%`) and underpredicts $\langle f_{T,v}\rangle$ by **`-26.75%`** (`0.732×`, `TT` `-32.50%`).
   - `v_w = 0.2979` (path-averaged) closely matches spectral shape (`3.95%`; `bin1 = 42.0% vs 43.0%`), but overpredicts `FULL` by **`+25.03%`** and underpredicts $\langle f_{T,v}\rangle$ by **`-28.44%`** (`0.716×`).
   - At `v_w = 0.32, slow = 0.55`, `c_01773` matches both `FULL` (`+0.08%`) and normalized shape (`1.11%`) — **with the strong caveat that `85.4%` of total power sits in bin 1** ($k_1 R_* = 1.44$), leaving minimal spectral-shape leverage — while still underpredicting $\langle f_{T,v}\rangle$ by **`-31.75%`** (`0.683×`, `TT` `-29.95%`).
4. **$\bar U_f^4$ scaling on the clean $N=64$ scan:** Relative to `d_32_s55_all`, `pred/actual` ranges from `0.767` (`c_0144`) to `1.153` (`c_0199`, `0.920` at `c_01773`); relative to `d_48_s55_all`, `0.932` (`c_0216`) to `1.009` (`c_0232`, `1.000` at `c_02724`). Across larger `v_w` jumps (such as clean `N=192` `results_4` vs `results_0`, `pred/actual = 1.520`), $\bar U_f^4$ alone fails by `> 50%`.

## 5. Literature Comparison

- **Espinosa, Konstandin, No & Servant (2010)** [*JCAP* **06** (2010) 028, arXiv:1004.4187]: Our 1D spherical constant-$v_w$ Higgsless runs reproduce the analytical deflagration efficiency $\kappa$ within `1.2%–2.8%` for $v_w \in [0.232, 0.48]$ at $\alpha = 0.08$.
- **Hindmarsh, Huber, Rummukainen & Weir (2017)** [*PRD* **96**, 103520, arXiv:1704.05871, incl. erratum $\tilde\Omega_{\mathrm{GW}} \simeq 0.012$]: On the clean $N=192$ baselines, our physical-unit conversion gives $\tilde\Omega_{\mathrm{pk}}^{\mathrm{proxy}} = 0.0191$ (`results_4`, $v_w=0.48, s=0$, cleanest peak resolved above bin 1) and `0.0305` (`results_0`, $v_w=0.32, s=0$, `b_1/F = 0.275`) — consistent in order of magnitude with the acoustic sound-wave normalization (the modest factor $\sim 1.6\text{--}2.5$ reflects our discrete shell sum vs smooth spectral fit and box-fundamental concentration at low $v_w$).
- **Cutting, Hindmarsh & Weir (2020)** [*PRL* **125**, 021302, arXiv:1906.00480]: Full 3D scalar-field+fluid simulations found that reheated droplets slow deflagration bubble walls and drive large vorticity and kinetic-energy suppression. Our Higgsless runs omit dynamical wall backreaction and droplets, isolating pure prescribed global deceleration where `TT/FULL <= 6.50e-6` on the clean $N=192$ baselines.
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

`verify.py` validates all `13/13` `data/manifest.json` SHA-256 and decompressed SHA-256 digests, identical 83-bubble geometry across all 8 archived and 2 patched $N=192$ shards (`max|0.32 bt_0 - 0.48 bt_4| = 3.2e-5`), exact `t_complete` root matching `advance(t)` (both clamp and `C^1` formulas), energy (`<= 9.260e-13`) and momentum (`<= 8.230e-17`) conservation, monotonic `fv -> 0`, dissipative `S_T` budget, `fT_v`/`fT_q` reconstruction (`<= 4.960e-09`) and Parseval bounds (`<= 1.117e-04`) across `248` archived + `60` patched snapshots, Cauchy-Schwarz triangle inequalities across `1,344` archived + `336` patched GW bins, `gw_history` endpoint consistency, the `dK/dt` sign flip at `t = span` in `results_3` and its suppression/reversal in `results_{3,7}_fixed`, patched $N=192$ deceleration trends (`results_{3,7}_fixed` vs `results_{0,4}`), the monotonic $N=32 \to 192$ $\Delta\langle K f_{T,q}\rangle$ ladder at $v_w = 0.32$, all-shard `U_f^4` `pred/actual` ratios (`0.937, 0.917, 0.858, 1.520, 1.337, 1.099, 0.984`), all `audit_aux.json.gz` unit/1D/`26`-$N=64$/`18`-resolution-scan checks, and **7/7 fail-closed real-observable tamper tests**. Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `75dd3db16177a7ab3c2e63a43db98dfc733fbed95bcaa6f1f4a1ee7b174f6398`).
