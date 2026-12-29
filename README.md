# When can a finite simulation record determine a nonlinear wall response?

Code, test criteria and saved outputs for a manuscript in preparation. The question: given a finite wall-stress record from a simulation, when does it determine the mean of a nonlinear response such as an erosion or detachment rate?

## Quick start
```
pip install -r requirements.txt
python run_checks.py
```
This takes under a minute on a desktop computer. It checks the hashes of the test criteria, recomputes the event-count tables, runs the acceptance tests of the bound code, and redraws Figs. 2–5 from saved results. Written for Python 3.11.

## Where each result comes from
Run these from `verification/` with `tools/` on `PYTHONPATH`. OP numbers are our internal test labels.

| Manuscript | Script | Saved output |
|---|---|---|
| Table 1, Fig. 1, Table 5 (channel example) | `op41_example.py`, `../figures/fig_record.py` (need the channel time series) | `op41_example.out`, `op41_results.json` |
| Tables 3 and 4, Proposition 2 values | `op34_limit.py`, `op37_tables.py` | `op34_limit.out` |
| Dependent-record example (Section 4.2) | `op35_dependent.py 16384 50 3000` | `op35_dependent.out` |
| Table 6, Fig. 3 | `op33_joint.py 300 <workers>` | `op33_results.json`, `op33_joint.out` |
| Earlier bootstrap versions | `op28_synth.py`, `op29_confirm.py` | `op28_results.json`, `op29_results.json` |
| Boundary-layer truncation | `op20_blind_truncation.py`, `op20b_fixed_cap.py` | `.out` files of the same name |
| Tail test on DNS records | `op24_shape.py` | `op24_results.json` |
| Table 7, Fig. 4 | `op31_calibration.py run 60 <workers>` | `op31_results.json` |
| Threshold bounds, Fig. 5 | `op25_sdp.py`, `op26_robust.py`, `op27_wall.py`, `op32_support.py` | matching `.json` and `.out` files |
| Bound implementation | `op30_acceptance.py` | `op30_acceptance.out` |

`tools/` holds the bound and interval code. `robust_bounds_v3.py`, `sufficiency_screen.py` and `capfree_limits.py` are current. OP-28 was run with `sufficiency_screen_v3.py` and OP-29 with `sufficiency_screen_v4.py`, both using `robust_bounds_v2.py`. The current code corrects input checks and a loss of precision for very small excesses.

## Test criteria
For the scored tests, `*_RULE.md` states the claims and pass marks and was hashed (`*.sha256`) before the test code existed. The hashes are our own record and were not lodged with a third party. Failed criteria are reported in the `*_RESULT.md` files. OP-34, OP-35 and OP-37 had no prior criteria.

These files are working notes. Some readings in them were later withdrawn; the manuscript takes precedence.

## Data
No turbulence data are included.
- **Johns Hopkins Turbulence Database** (channel, channel5200, transition_bl): scripts are in `data_download/`. Request a token from the database and set `JHTDB_TOKEN`. `MANIFEST*.sha256` lists the hashes of the files we used. The scripts in `verification/` expect them under `verification/dns_wallshear/`.
- **NASA Turbulence Modeling Resource**, "DNS: High-Order Moments in Unstrained and Strained Channel Flow": https://tmbwg.github.io/turbmodels/Other_DNS_Data/high-order-channel.html. The moments derived from it are in `verification/OP21_files/output/`.

Changes made for publication: local file paths in logs were replaced by placeholders, the database token was replaced by an environment variable, and `op37_tables.py` and the figure script were cut down to the parts this manuscript uses.

## Use of AI
Claude (Anthropic) was used to develop derivations, write and run this code, and draft text. ChatGPT (OpenAI) was used for critical review; "review" and "reviewer" in the working notes refer to those exchanges, not to journal peer review.

## Limits
The code is numerically verified on benchmark cases, not certified. It says nothing about whether any particular material follows a given response law.

MIT License. Please cite using `CITATION.cff`.
