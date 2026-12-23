# OP-20b result: blind truncation with a fixed absolute cap X_cap = 7 (rule in OP20B_RULE.sha256; op20b_fixed_cap.py/.out)
**F1 HELD, F2 HELD (97.7 % of 384), F3 HELD (100 % of 96).**

## Findings [D, one simulation]
- **With a cap fixed independently of the record, the combined interval narrows with more data and keeps honest coverage** (95–100 % per cell). The B4 failure in OP-20 was caused by the data-tied cap.
- **The price is width.** The median I_DS width at k = 16 → 4:
  - Θ = 1: ×1.21 → 1.17;
  - Θ = 2: ×28 → 22;
  - Θ = 3: ×3900 → 3000.
  - Narrowing is slow, because the distributional channel, set by the cap, dominates at Θ ≥ 2.
- **Interpretation [I]:** at steep responses, a defensible answer depends almost entirely on how far the stress can physically go. Better or longer records barely help; a physical cap (or a frozen tail model) is the binding input.
- **The practical deliverable** is therefore an honest statement of that dependence, not a narrow interval: "R lies in [R_min, R_max] if the stress never exceeds X_cap."
- **Compared with OP-20:** coverage at short windows improved (no "reference above" misses), because the fixed cap of 7 exceeds every window max.

## Limits
One simulation; X_cap = 7 is one round value (disclosed; not tuned); blocks are correlated; no discretisation channel.
