# What does Lean prove about Caracal?

If four signed bytes are all −128, one choice of four signs gives −512 and the opposite choice gives +512. Can the scorer split either sum into two bytes and recover it exactly?

**Yes.** The high and low bytes are −2 and 0 for −512, or 2 and 0 for +512. [Theorem 05](CaracalBounds/WalshInt16.lean) covers every intermediate value too, then bounds the accumulation of 16 groups.

That's one of **17 public results** in `caracal_bounds`.

[Run the checks](#how-do-i-check-the-proofs) · [Find a theorem](#which-theorem-covers-my-question) · [Read the assumptions](#where-do-the-proofs-stop) · [Caracal math guide](../../math.md)

## How do I check the proofs?

Run these commands from `proofs/caracal_bounds` using the toolchain in [lean-toolchain](lean-toolchain). The [Lake manifest](lake-manifest.json) has no external packages.

The mathematical modules use Lean's prelude without Mathlib. The audit imports `Lean` for metaprogramming.

```sh
lake --wfail build
lake env lean -DwarningAsError=true AxiomAudit.lean
lake env leanchecker CaracalBounds
lake env leanchecker Challenge
lake env leanchecker Solution
lake env leanchecker AxiomAudit
```

[The default build](lakefile.toml) includes all four targets. `--wfail` makes logged build warnings fatal.

The `-DwarningAsError=true` option belongs to `lean`. The audit runs as part of elaborating `AxiomAudit.lean`.

<details>
<summary>How can I replay all 17 results with external type checkers?</summary>

Make `leanexport` and `con-ron` available on the toolchain's search path. These are separate tools. The following shell commands use the compiled modules and write the export under `.lake`.

```sh
grep -c '^theorem sol_' Solution.lean
sed -n 's/^theorem \(sol_[^ ]*\) .*/Solution.\1/p' Solution.lean |
  xargs lake env leanexport Solution -- > .lake/caracal.export
lake env con-ron --verified .lake/caracal.export
```

The first command should print **17**. The next reads the names from [Solution.lean](Solution.lean) so the export includes every public binding and its dependencies.

For an additional replay with `nanoda_bin`, pass the same export on standard input. This configuration permits exactly the three foundations in [comparator.json](comparator.json).

```sh
cat > .lake/nanoda.json <<'JSON'
{
  "use_stdin": true,
  "permitted_axioms": ["propext", "Quot.sound", "Classical.choice"],
  "unpermitted_axiom_hard_error": true,
  "nat_extension": true,
  "string_extension": true,
  "pp_to_stdout": true,
  "print_success_message": true
}
JSON
lake env nanoda_bin .lake/nanoda.json < .lake/caracal.export
```

Check the exit status and diagnostic messages. The checkers can count declarations differently. Neither count is the number of public results.

</details>

## Which theorem covers my question?

The names below live in `CaracalBounds`. [Challenge.lean](Challenge.lean) states the propositions and [Solution.lean](Solution.lean) binds them to the proofs. For example, `Challenge.stmt_05_asym_d4_lohi_exact_no_overflow` is the type of `Solution.sol_05_asym_d4_lohi_exact_no_overflow`.

### How do orientations and crops affect the codebook?

| No. | Theorem | What it checks |
| --- | --- | --- |
| 01 | [`d4_grid_action_group`](CaracalBounds/D4Orbit.lean) | Square symmetries, inverses, preservation of Hamming distance and closure of the 16-row parent code |
| 02 | [`d4_tiebreak_deterministic`](CaracalBounds/D4Orbit.lean) | Ordering by score, ID and state, order-independent top two for distinct candidates and widened magnitude at −32,768 |
| 03 | [`translate_intersection_occlusion`](CaracalBounds/Occlusion.lean) | A finite-set overlap bound with a subtraction for same-orbit matches |
| 04 | [`d4_crop_4x4_zero_vs_3x8_two`](CaracalBounds/Occlusion.lean) | Parent-code injectivity, the 10,496 self-orbit bound, a vanishing difference in each 4 × 4 crop and distance two on three-row and three-column strips |

Taken together with the 58,624 legal states, the crop bounds leave at least 51,712 − 10,496 = **41,216 starting appearances** with a different-ID partner for a given vanishing difference. See the [counting argument](../../docs/math/02-cshc16-windows-and-vtc.md).

### What limits the integer arithmetic and evidence?

| No. | Theorem | What it checks |
| --- | --- | --- |
| 05 | [`asym_d4_lohi_exact_no_overflow`](CaracalBounds/WalshInt16.lean) | Exact byte split, signed high sum within ±32, low sum at most 4,080 and final magnitude at most 8,192 |
| 06 | [`joint_pip_walsh_cell_l1_bound`](CaracalBounds/WalshInt16.lean) | Four-point transform bound, cancellation in a 12-sample cell and rounded sum of magnitudes at most 4 × scale + 2 |
| 07 | [`joint_pip_fwht_int16_safe`](CaracalBounds/WalshInt16.lean) | Whole-board budgets of 23,168 and 31,232 and the recursive transform bound |
| 08 | [`vtc_mir_inv_prior_debit_exact`](CaracalBounds/VtcH0.lean) | Doubling the hypothesis count for either mirror or inversion adds one bit to the penalty |
| 09 | [`vtc_h0_union_bound_pfa`](CaracalBounds/VtcH0.lean) | A conditional finite union and Markov bound, plus a likelihood-ratio identity for independent fair signs |

### What do the search and calibration proofs cover?

| No. | Theorem | What it checks |
| --- | --- | --- |
| 10 | [`ms_prefix_2d_no_row_wrap`](CaracalBounds/MultiScale.lean) | Two-dimensional placement preserves coordinates and prevents a flattened index from wrapping into another row |
| 11 | [`ms_walsh_pip_identity_and_pmax`](CaracalBounds/MultiScale.lean) | Walsh inversion with the same XOR bias in analysis and synthesis for four or eight choices, and a bound using per-cell maxima |
| 12 | [`ms_rem_ub_suffix_pruning_exact`](CaracalBounds/MultiScale.lean) | An additive suffix bound, its tightening as observations are consumed and the integer floor-division test |
| 13 | [`zhang_iac_homography_orthogonality`](CaracalBounds/Calibration.lean) | Integer adjugate inversion, symmetry, positivity and Zhang's equal-length and orthogonality constraints |

### What do the scale and address models establish?

| No. | Theorem | What it checks |
| --- | --- | --- |
| 14 | [`sparse_albedo_farfield_contrast_gain`](CaracalBounds/ScaleContinuousSc2.lean) | Monotonicity of a fill-fraction contrast model and specific squared-contrast inequalities |
| 15 | [`debruijn_gf8_3x3_dihedral_unique_torus_injectivity`](CaracalBounds/ScaleContinuousSc2.lean) | A left inverse for a 512 × 512 construction under four rotations, including orientation and order-nine word lookup |
| 16 | [`golden_angle_concentric_16ring_scale_coverage`](CaracalBounds/ScaleContinuousSc2.lean) | A pair of model rings in the 18–225 px annulus at integer depths of 6–53,333 mm and angular separation bounds |
| 17 | [`sc2_multi_window_consensus_and_sphere_packing_bound`](CaracalBounds/ScaleContinuousSc2.lean) | Alphabet-8 word counts, Hamming ball volumes and inequalities for a specified number of distinct observations |

## Where do the proofs stop?

**Implementation.** Theorems refer to Lean definitions and [fixed constants](CaracalBounds/Fixtures.lean). They don't compile or inspect the C++ kernels.

For example, the signed 16-bit result assumes the stated sample and rounding bounds. [The native tests](../../tests/caracal_tests.cpp) compare the compiled scorers with direct enumeration.

**Noise.** Theorem 09 assumes a bound on the null mass of each likelihood ratio and a bound on the hypotheses searched. In real images with correlated clutter, a score in bits alone doesn't give the probability that a detection is wrong.

**Geometry.** Theorem 13 proves exact algebra used for [initialization](../../docs/math/04-calibration-handeye-and-lean4.md). It doesn't guarantee that a particular set of views constrains the lens or that a floating-point solve converges.

**SC2.** The mathematical constructions in 15 and 16 differ from the [printed design](../../docs/math/05-scale-continuous-sc2.md). The implementation uses two period-511 address sequences and four reference rings.

A single patch can supply two units of address vote weight.

Theorem 17 doesn't establish independence of overlapping windows or a measured false-accept rate. See the [SC2 fixture](../../tests/test_caracal_sc2.cpp).

## How does the audit connect a statement to a proof?

[Challenge.lean](Challenge.lean) imports [definitions](CaracalBounds/Defs.lean) and [fixtures](CaracalBounds/Fixtures.lean). [CaracalBounds.lean](CaracalBounds.lean) collects the proof modules. Each public binding in `Solution` uses its corresponding theorem directly.

[`AxiomAudit`](AxiomAudit.lean) checks the imports, declarations and agreement of theorem types with the stated propositions. It checks a concrete witness for each result, including that the witness invokes its theorem.

The audit rejects proof holes, custom axioms and forbidden compiler-trust references. The allowed standard foundations are `propext`, `Quot.sound` and `Classical.choice`.

[Return to the math chapters →](../../math_details.md)
