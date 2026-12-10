# TAIMMA final public-output artifact

For **Verified Circle-Packing Paths with Envelope-Guided Search and an LLM Routing Audit**.

This distribution provides original project checking/statistical/generator code, saved outcome and timing tables, aggregate-bound summaries, LLM routing records, source hashes and external-input specifications. The [scientific design and R1 records](protocols/) identify their original sources and preserve the 924 retained outcome-index rows.

**Not included:** inherited rational-bank code, raw Packomania data, input-coordinate manifests/templates, per-disk geometric certificate bodies, radius/witness vectors, permutations/cap coefficients, manuscript files, model weights, dependency binaries or old Git history. Some geometric certificate records can expose coordinate components through saturated wall constraints, so they are external prerequisites rather than being labelled coordinate-free public data. See [NOTICE.md](NOTICE.md).

## Public-output verification

Python 3.12 or later, standard library:

```text
python -B verify_review.py
```

Success is `PASS_PUBLIC_SCOPE`. It checks file hashes, saved outcome consistency, primary statistical recomputation, descriptive conditional/pre-R1 summaries, Welch-Satterthwaite sensitivity, retained R1-index provenance, aggregate-bound arithmetic and saved LLM token/probability results. It does **not** verify geometric feasibility or upper-bound coverage. Skipped geometric checks are explicitly reported as not run.

For the optional NumPy conditional-bootstrap recomputation:

```text
python -B secondary_sensitivity.py --root . --output ../secondary_results
```

This uses the public exported initially-open statuses and outcome ledger. Those statuses are recorded results, not independently geometrically established by this command. NumPy is external and is not bundled.

## Separately supplied inputs

The four confirmation source URLs and exact required hashes are in [config/source_pins.json](config/source_pins.json). A user who obtains the sources separately under applicable terms can reconstruct the original confirmation geometry outside the public tree:

```text
python -B prepare_inputs.py --sources /path/to/separately-obtained-files --output ../confirmation_inputs
```

All 1,024 geometry hashes must match the original seed schedule. A URL or hash is an identifier, not a license. No raw source data is distributed here. Source availability may change, and a different source version is rejected.

## External saved-certificate checks

The geometric checker additionally needs the original per-disk certificate records, not just geometry. These records are not downloadable from this public artifact. Required relative filenames and digests are in [config/external_evidence_pins.json](config/external_evidence_pins.json). A user with the exact records under applicable terms can supply their local evidence root:

```text
python -B verify_review.py --evidence /path/to/original-saved-evidence --inputs ../confirmation_inputs
```

To also check development point enclosures and continuous-domain diagnoses, supply the three hash-pinned development manifests:

```text
python -B verify_review.py --evidence /path/to/original-saved-evidence --inputs ../confirmation_inputs --development-inputs /path/to/development-manifests
```

Their required digests are in [config/development_input_pins.json](config/development_input_pins.json). The original 64-case generator is unavailable. This public package cannot regenerate development geometry or reconstruct the withheld certificate bodies. It cannot perform a rational-bank solver rerun because the inherited implementation is omitted.

`PASS_COMPLETE_SAVED_CERTIFICATE_SCOPE` applies only when the original certificate records and both input sets are supplied and checked. It means saved-certificate verification, not full experimental reproduction. Neither mode runs a producer, rational-bank optimization or LLM inference.

## Integrity and provenance

FILE_HASHES.json binds the files in the public replay payload. The scientific outcomes, sample size, estimator and reported results are unchanged. Public protocol transcriptions are identified as transcriptions, not new preregistrations. Original study material is preserved privately. No raw source payload, old archive or old Git objects are imported into this repository. This distribution makes no blanket redistribution or non-inference claim for all possible downstream uses of numerical outputs.
