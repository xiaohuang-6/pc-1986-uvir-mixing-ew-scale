# PC-1986 Research, Debugging, and Verification Log

All timestamps UTC (2026-12-27). Private downloaded arXiv PDFs/tarballs and raw session logs were kept outside the public repository.

## 1. Live Card & Duplicate Audit
- Verified `PC-001986` (`PC-1986`) is `open` with `0` accepted entries on the live Physics Commons founding dataset.
- Checked `OpenRSI-Foundation/physics-commons` GitHub issues across `"PC-1986"`, `"PC-001986"`, `2205.05708`, `2209.03305`, `2611.30764`, and `classicalizer Higgs`: zero prior submissions (the two string matches for `"PC-1986"` are GitHub issue `#1986`, a review of `#886` / `PC-4935`, and `#886` referencing it).

## 2. Primary-Source Inspection (12 arXiv PDFs & E-prints)
- Downloaded and inspected page-by-page (visually checking printed PDF equation numbers, noting cover-page offset `printed p. = PDF p. - 1` where present): `2205.05708v1`, `2209.03305v1`, `2209.03305v2`, `2611.30764v1`, `hep-th/9803132v2`, `1911.05778v1`, `2107.03530v1`, `1904.08426v1`, `1402.2287v2`, `1607.07422v1`, `1909.01365v1`, and `2511.01739v4`.
- Checked publisher metadata via web search confirming *Eur. Phys. J. C* **83**, 825 (2023) for `2205.05708`, *Mod. Phys. Lett. A* **40**, No. 21n22, 2550076 (2025) for `2209.03305`, *Phys. Rev. D* **104**, 076024 (2021) for `2107.03530`, and *Subnucl. Ser.* **53**, 189 (2017) for `1607.07422`. Publisher PDFs for EPJC and MPLA returned Cloudflare HTTP 403 and were not bypassed.
- Confirmed `python-flint`/Arb is not installed in the compute environment; switched explicitly to `mpmath.iv` 80-dps interval arithmetic and disclosed this throughout `README.md`, `proof.md`, and `verify.py`.
- Key primary-source audit findings discovered during inspection:
  - `2611.30764v1` Eq. (B.10) printed p. 21 (PDF p. 22): missing factor of `1/4` on last term (`printed/exact = 4`).
  - `2611.30764v1` Eq. (3.39) printed p. 16 (PDF p. 17): missing factor of `1/2` in exponent (`printed/exact = 2`).
  - `2611.30764v1` Eq. (B.6) printed p. 20 (PDF p. 21): mismatched `\left[ ... \right\}` brace; omitted integration constant `c_0` on pp. 21–22.
  - `2611.30764v1` Eqs. (B.11)–(B.12): all 23 terms verified exact in SymPy.
  - `2611.30764v1` Eq. (3.17) prints `\mathcal{L}_{\rm kin1}`, from which `c_{s,r}^2 = (1+3u^2)/(1+u^2)` is derived (not printed verbatim).

## 3. Implementation & Bugs Caught Before Final Pass
1. **Dead variable & missing `mkdir`:** Removed unused `M_B_POLE` assignment in `uvir_ew.cpp`; added `mkdir -p "$REPO/data"` to the Slurm build script.
2. **Pre-run numerical assertion audit in `verify.py`:** Caught wrong initial hardcoded checks for `veltman_mt` (`-4.1397 -> -3.448443`) and `ein_peak_factor` (`0.4512718 -> 0.45125623`); removed three hardcoded booleans/integers in `audit["checked_by_calculation"]` (`b11_exact`, `b12_exact`, `euler_residual`) and moved the `q` vs. `g` symbol comparison to `manual_reading_only`. Added 80-dps `mpmath.iv` sign-change enclosure for the `Ein` peak root `z_*`.
3. **Slurm Job `64027022` (`FAILED`, `00:00:09`, `ExitCode 139:0`):** `uvir_ew.cpp` compiled cleanly with `-O2 -std=c++17 -Wall -Wextra -Werror` and emitted `slurm_add_ckn.json` and `slurm_threshold_dos.json`, then segfaulted in `ein_real(1.0)` due to `if (z < 1.0)` causing infinite recursion on `ein_real(1.0)`. Fixed to `if (z <= 1.0)`.
4. **IEEE-754 cancellation fixes found by inspecting `slurm_threshold_dos.json`:**
   - `hard_cutoff_4d` lost precision at `M_S = 1e14` and `1e18` GeV (`-4.5e8` instead of `+15.55`). Replaced with cancel-free `b*(u - ln(1+u)) + mu^2*ln(1+u)` series for `|u| < 1e-2` and `std::log1p(u)` otherwise. Result at `M_S = 1e18` GeV now matches asymptotic `1.5553802354767041e-07` to 17 digits.
   - `dos_exact_n2_inf` lost precision at `x = 0.01` (`rel_err = 6.23e-9`) and `part1` at `x = 1e4`. Replaced with cancel-free binomial series (`part2` for `x < 0.25`, `part1` for `x > 5.0`).
   - Switched `ap_ein` to `-std::expm1(-zeta)`.
5. **Cancelled stale Job `64027307`** (queued before cancellation fixes were applied).
6. **Slurm Job `64027371` (`FAILED`, `00:00:15`, `ExitCode 1:0`):** `uvir_ew` succeeded and wrote all 4 JSON datasets; `verify.py` raised `ValueError: Can't calculate derivative wrt log(L)` at line 107. Replaced all 4 `sp.diff(..., sp.log(x))` calls with `x * sp.diff(..., x)`. Quick type check also caught `Piecewise` extraction inside an `Add` node and `c0_iv.a` returning `ivmpf` instead of `mpf` (fixed using `mp.make_mpf(c0_iv._mpi_[0/1])`).
7. **Slurm Job `64027600` (`FAILED`, `00:00:16`, `ExitCode 1:0`):** Theorems 1, 2, and 3 passed completely; SymPy caught a genuine sign typo in our closed-form Theorem 4 optimum formula: `1 + 2 sqrt(c)/(1 - c)` instead of **`1 + 2 sqrt(c)/(1 + c)`** (`uvir_ew.cpp` computed directly from `(xi_opt, eta_opt)` and was already exact). Fixed in `verify.py`, `README.md`, and `proof.md`.
8. **Slurm Job `64027895` (`FAILED`, `00:00:15`, `ExitCode 1:0`):** Line 730 simultaneous `.subs({xi_s: xi_opt_expr, cl_s: 1/100})` left `cl_s` unsubstituted inside `xi_opt_expr`. Fixed to sequential `.subs(xi_s, xi_opt_expr).subs(cl_s, sp.Rational(1, 100))` (`29282000/1030301 > 0`).
9. **Slurm Job `64028028` (`COMPLETED`, `00:00:19`, `ExitCode 0:0`, `0` bytes stderr):** Clean compile with `-O2 -std=c++17 -Wall -Wextra -Werror`, all 4 deterministic JSON datasets generated, `DOUBLE_RUN_BYTE_IDENTICAL=True`, `PYTHON3_O_REFUSED=True`, `TAMPER_TESTS_REJECTED=24/24`, max cross-check errors `3.057e-14` (Thm 1), `1.445e-15` (Thm 2), `2.717e-13` (Thm 3), `1.984e-16` (Thm 4).

## 4. Packaging, Trace Redaction & Replay
- Redacted `pc-trace/1` trajectory generated directly from the real session transcript (`trace/events.jsonl`), redacting emails, local paths, usernames, hostnames, scheduler IDs, tokens, session UUIDs, and omitting third-party source text/media.
- Hygiene verified: `PYC_COUNT=0`, `LEAK_HITS=0`, exact allowlist match (13 tracked files + `manifest.json`).
- Pinned remote commit pushed under noreply commit author; fresh remote `clean-clone` replay executed on Slurm CPU (recorded in submission issue Notes).
