# OP-27 result: wall-normal extrapolation. E1 FAILED (late odd moments), E2 HELD, E3: conclusions unchanged
Rule: OP27_WALL_EXTRAPOLATION_RULE.md (sha b481ca07..., hashed before code). Code: op27_wall.py. Output: op27_wall.out, op27_results.json. Single run.

| t | σ/y error | m3 | m4 | m5 | m6 |
|---|---|---|---|---|---|
| 8.51 | −0.1 % | +0.7 % | 0.0 % | +1.1 % | −0.1 % |
| 16.15 | −0.2 % | +1.0 % | −0.1 % | +1.8 % | −1.0 % |
| 31.03 | −0.2 % | +1.6 % | −0.2 % | +3.3 % | −1.1 % |
| 57.20 | −0.5 % | **+6.9 %** | −0.7 % | **−72 %** (−0.24 vs −0.84 at the wall) | −3.1 % |
| 65.46 | −0.5 % | **+22 %** (0.084 vs 0.069) | −0.9 % | **−14 %** | −3.8 % |

(Error = first-off-wall-point value relative to the quadratic wall extrapolation.)

- **E1 FAILED**, as expected: late-time odd moments exceed tolerance. Both are near zero, so the relative errors are large but the absolute ones are small (m3 differs by 0.016 and 0.015; m5 by 0.60 against m6 ≈ 135). Through t = 31.03 every moment is within 3.3 %.
- **E2 HELD:** the linear and quadratic wall estimates agree within 0.4 % for every quantity except the late m5 (3.6 % and 0.8 %), all inside tolerance. The moments vary smoothly over rows 2–4, so the wall values are well determined by the data. The proxy error is a correctable bias, not noise.
- **E3:** with the wall moments, P2 survives (lower bounds 5.1e-3 and 1.6e-3 at t = 57.20 and 65.46, κ = 0.25). The P3 ratio at t = 31.03, κ = 1 is ×167.5 against ×166.8. Every one of the 30 cells is feasible and changes little.

**Reading:** round 4's proxy concern (§7.1) is real for the late odd moments, but it changes no conclusion of OP-21, OP-22 or OP-25. OP-21's P1 failure at late times is a failure of the row-2-versus-row-3 check, not evidence that the moments are unusable: extrapolated to the wall, they give the same bounds.

**Limits:** three points on a stretched grid; Taylor smoothness is checked only by L-versus-Q agreement.

Note: run 1 printed these results but wrote its JSON to NUL (the verbatim-exec of op25_sdp.py header reassigned OUT). Fixed and re-run; printed output identical (op27_wall_run1_json_lost.out kept).
