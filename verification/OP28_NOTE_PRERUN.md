# OP-28 note (before the scored run)
A 2-replication smoke test (op28_smoke.json, kept) exposed a harness bug: the untruncated exp(2X) truth integral overflowed to NaN, so those cases could not be scored. Fixed by integrating exp(2(a+g) + log pdf) and checked against the closed form e^{2a}(1-2θ)^{-k}. No rule change. The smoke test's other numbers were seen (2 reps each) before the scored run.
