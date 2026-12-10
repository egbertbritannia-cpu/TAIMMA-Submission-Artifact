# Replay scope and evidence index

| Public material | Location |
|---|---|
| Exact integer/rational checker | LLM_Certified_Packing_Duong/code/checker.py |
| External saved-certificate checking algorithms | code/external_certificate_checks.py and point_diagnosis.py |
| Confirmation outcomes and original record/hash index | experiments/peak_guard_confirmation/per_case.csv and cases.jsonl |
| Exported initially-open statuses | paired_analysis_input.json |
| Scientific design, original config and resource-only R1 | protocols/ |
| Secondary window/tolerance/scaling and retention protocol | protocols/ROBUSTNESS_DESIGN.json |
| Aggregate fixed-query bounds | summaries/fixed_query_bounds.json |
| Aggregate continuous-domain bounds | summaries/continuous_bounds.json |
| LLM records | experiments/teacher_revision_20261208/gpu_result_v3/taimma_gpu_results/records.jsonl, LLM_Certified_Packing_Duong/results/model_routing*.json, experiments/novelty_pilot/model_calls.json |
| Prompt example | representative_prompt.txt |
| Development controls, timing and saved budget/mutation summaries | data/ |
| Secondary analysis and reference result | secondary_sensitivity.py and SECONDARY_ANALYSIS.json |
| Original generator functions and seed schedule | code/pgnew_generator.py, config/case_schedule.json and generation.json |
| External source and evidence hashes | config/source_pins.json, external_evidence_pins.json and development_input_pins.json |

The historical certificate files named by the public index are deliberately absent. Indexing a file/hash does not imply its body is distributed. Certificate data containing per-disk geometric constraints can expose coordinate components and is supplied externally only when available under applicable terms.

## Scientific quantities retained

The primary confirmation remains 1,024 pairs in 16 equally weighted strata. Peak closes 925 versus 896 for the guard, delta 2.83203125 percentage points, nominal 95% CI [1.776522,3.887540] and p about 1.24834e-6 using locked df=63. All 443 initially closed cases remain included. The conditional result among 581 initially open cases is 29/581, with saved post hoc 20,000-replicate paired-stratum bootstrap CI [3.236797,6.884682] points, seed 20261210. The bootstrap is recomputed only by the separate NumPy command.

The ordered pre-R1 subset has 24 peak-only and one guard-only case among 924, gain 23/924 and exact sign-test p about 1.55e-6. It is not random or independent confirmation. R1 extended only resources after interim disclosure. The original sample size, scientific protocol and primary analysis were not changed. Public protocol records identify immutable original-source hashes without representing their new public transcription as a historical preregistration.

Aggregate bounds describe 31 fixed-query obstructions, five continuous-domain obstructions and four tightened closures. Public-only replay checks their recorded arithmetic. Establishing geometric validity requires the original certificates and geometry, both external. Fixed-query bounds exclude radius-only rescue at the saved queries with the original witness and upper bound fixed. They do not establish that changing queries is the only possible remedy.

The LLM records distinguish constant-token Smol behavior from Qwen token changes. The 7B record set contains 5,760 repeated calls on 32 requests sharing 16 geometries. Probability analyses use restricted A/B/C distributions remapped to semantic routes. Historical timing does not establish current end-to-end speedup.

## What each command establishes

`python -B verify_review.py` returns PASS_PUBLIC_SCOPE only for delivery hashes, saved numeric outcomes, primary/sensitivity statistics, R1 retention, aggregate-bound arithmetic and routing records. It reports zero geometric certificates checked. It does not call the optional NumPy bootstrap.

`python -B secondary_sensitivity.py --root . --output ../secondary_results` recomputes the post hoc bootstrap and statistical sensitivities from the exported status/outcome records. It is separate from geometric verification.

`prepare_inputs.py` can regenerate confirmation geometry from separately supplied exact source files and checks every original geometry hash. Generated coordinates must stay outside the public tree. It supplies no source permission and creates no new experimental cases.

`verify_review.py --evidence ... --inputs ...` checks the supplied certificate bodies and confirmation geometry against their original hashes, then verifies the confirmation and fixed-query certificates. `--development-inputs ...` additionally checks all 13,515 point enclosures and the five continuous-domain diagnoses. These are saved-certificate checks, not producer or inference reruns. The original development generator is unavailable and the inherited bank source is not provided, so this public package does not support full experimental regeneration.

No report of omitted or skipped geometric checks is treated as successful geometric verification. Public-output consistency is not full independent reproduction.
