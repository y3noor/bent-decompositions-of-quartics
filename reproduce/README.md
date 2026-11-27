# Checking the quartic certificates

Use the [root README](../README.md) for prerequisites and the
catalogue download. Run replay from the repository root.

```sh
sh reproduce/replay.sh quick
sh reproduce/replay.sh full
```

Quick verifies the six-summand witnesses for all 998 nonzero catalogue
classes by determinants. It checks the four-summand certificates for
505 classes, with 489 splits of rank at most two and 16 of rank four.
For the 16 rank-four cases, it also checks that no rank-at-most-two split
exists. The split verifier sums the orbit sizes using the published
stabilizer orders. Quick also checks the worked examples, printed truth
tables, and both twelve-variable constructions.

Full regenerates the six-summand witnesses and repeats the searches
for six-dimensional spaces and their complements. Both modes use the
catalogue classification. Full refreshes the saved witness and split
JSON files. Use a separate checkout to keep those files.

## Data and output

Paths in this section are relative to this directory. The
[adapter values](../adapter-values.tex) and
[sparse certificates](../sparse-certificates.tex) are data inputs for
`verify_new.py`. Replay runs without LaTeX.

- `six-summand/six_bound_certificates.json` holds the selector witnesses.
- `isotropic-spaces/isotropic_six_audit.json` holds the six-space
  classification used by the split checks.
- `contraction-ranks/rank_two_audit.json` and
  `contraction-ranks/rank_four_audit.json` hold split data.
  `contraction-ranks/three_variable_adapters.json` holds adapter inputs.
- Quick and full generate `six_bound_independent_check.json` in
  `six-summand/` and `independent_certificate_check.json` and
  `negative_audit_independent_check.json` in `contraction-ranks/`.

## Worked rank-four example

Use zero-based entry 102 in the Langevin and Leander catalogue.
The saved split is in [rank_four_audit.json](contraction-ranks/rank_four_audit.json).
The replay checks the quartic in the displayed coordinates, the printed
permutation, the Walsh spectrum, and the coefficient of `uv`.

| Coordinate | y1 | y3 | x0 | x1 | u | v | y2 | y4 |
|---|---|---|---|---|---|---|---|---|
| Bit value | 1 | 2 | 4 | 8 | 16 | 32 | 64 | 128 |

The seven quartic monomial masks in the order printed are
113, 178, 86, 156, 212, 46, and 228. Each mask is the sum
of the bits for its coordinates.

Run `python3 reproduce/six-summand/check_example_102.py` from the
repository root to check the example in the original catalogue coordinates.
It verifies the three third derivatives of the perturbed polynomial on all
256 inputs. For the quartic representative, it checks the contraction and
the vanishing alternating four-form on the recorded complement. It computes
the restricted algebraic normal form on all 32 points. The restriction has
degree 3 and weight 8, and the quartic takes value 1 at mask 63.
