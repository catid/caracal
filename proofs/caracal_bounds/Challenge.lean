/-
  Challenge.lean
  Definition-only specification ledger for `caracal_bounds` (`CARACAL_1.0`, `13/13` Closure).
  Imports `CaracalBounds.Defs` and `CaracalBounds.Fixtures` ONLY (`0` implementation imports,
  `0` custom postulates, `0` unfinished proof holes). Stores all 13 closed public theorem
  statements (`01..13` across all 6 proof modules) as named `Prop` definitions.
-/

import CaracalBounds.Defs
import CaracalBounds.Fixtures

namespace Challenge

open CaracalBounds

/-- Ledger 01 (Pillar A): D4 x {+-1} 16-State Discrete Square & 64-Bit Board Group Action, Two-Sided d4Inverse, Hamming Isometry, and [64, 16] Parent-Code Closure -/
def stmt_01_d4_grid_action_group : Prop :=
    (∀ i : Fin 64, rotCell8 (rotCell8 (rotCell8 (rotCell8 i))) = i) ∧
    (∀ i : Fin 64, mirCell8 (mirCell8 i) = i) ∧
    (∀ i : Fin 64, mirCell8 (rotCell8 (mirCell8 i)) = rotCell8 (rotCell8 (rotCell8 i))) ∧
    (∀ (n : Nat) (g : Fin 8) (p : Fin n × Fin n),
      d4Act (d4Inverse g) (d4Act g p) = p ∧ d4Act g (d4Act (d4Inverse g) p) = p) ∧
    (∀ (w1 w2 : BitVec 64) (st : Fin 16),
      bitVecPopcount (d4SignedAction w1 st ^^^ d4SignedAction w2 st) = bitVecPopcount (w1 ^^^ w2)) ∧
    (∀ (u : BitVec 16) (st : Fin 16),
      ∃ u' : BitVec 16, d4SignedAction (evalParentCode kD4Rows u) st = evalParentCode kD4Rows u')

/-- Ledger 02 (Pillar A): Strict Total Order of D4 x {+-1} Tie-Breaking (Lowest ID, Lowest State), Permutation-Invariant Winner & Runner-Up Score, and Widened Int16 Negation Safety -/
def stmt_02_d4_tiebreak_deterministic : Prop :=
    (∀ a : D4Candidate, d4Prefers a a = false) ∧
    (∀ a b : D4Candidate, d4Prefers a b = true → d4Prefers b a = false) ∧
    (∀ a b c : D4Candidate,
      d4Prefers a b = true → d4Prefers b c = true → d4Prefers a c = true) ∧
    (∀ a b : D4Candidate,
      (a.cid, a.cst) ≠ (b.cid, b.cst) → (d4Prefers a b = true ∨ d4Prefers b a = true)) ∧
    (∀ cands1 cands2 : List D4Candidate,
      cands1.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)) →
      cands2.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)) →
      (∀ c, c ∈ cands1 ↔ c ∈ cands2) →
      d4Top2Run cands1 = d4Top2Run cands2) ∧
    (∀ cands : List D4Candidate,
      cands ≠ [] →
      cands.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)) →
      ∃ win ∈ cands,
        (d4Top2Run cands).winner = some win ∧
        (∀ c ∈ cands, c ≠ win → d4Prefers win c = true) ∧
        ((∃ c ∈ cands, c ≠ win) →
          ∃ ns : Int,
            (d4Top2Run cands).nextScore = some ns ∧
            ns ≤ win.score ∧
            (∃ r ∈ cands, r ≠ win ∧ r.score = ns) ∧
            (∀ c ∈ cands, c ≠ win → c.score ≤ ns))) ∧
    (∀ val : Int,
      kInt16Min ≤ val → val ≤ kInt16Max →
      0 ≤ (widenedMagAndInv val).1 ∧
      (widenedMagAndInv val).1 ≤ 32768 ∧
      (widenedMagAndInv val).2 ≤ 1 ∧
      (val = 0 → (widenedMagAndInv val).2 = 0)) ∧
    (widenedMagAndInv kInt16Min = (32768, 1) ∧ widenedMagAndInv 0 = (0, 0))

/-- Ledger 03 (Pillar B): Symbolic Finite Translate-Intersection Lower Bound (|S cap (x xor S)| >= 2|S| - |E|) and Distinct-Orbit Collision Guarantee (51,712 - 10,496 = 41,216) -/
def stmt_03_translate_intersection_occlusion : Prop :=
    (∀ (cardE : Nat) (inS : Fin cardE → Bool) (xXor : Fin cardE → Fin cardE)
       (orbitId : Fin cardE → Nat),
      (∀ u : Fin cardE, xXor (xXor u) = u) →
      2 * sumFinNat (fun u => if inS u then 1 else 0) ≤
        cardE + sumFinNat (fun u => if inS u && inS (xXor u) then 1 else 0) ∧
      (cardE < 2 * sumFinNat (fun u => if inS u then 1 else 0) →
        ∃ u : Fin cardE, inS u = true ∧ inS (xXor u) = true) ∧
      2 * sumFinNat (fun u => if inS u then 1 else 0) ≤
        cardE +
        sumFinNat (fun u => if orbitId (xXor u) == orbitId u then 1 else 0) +
        sumFinNat (fun u => if inS u && inS (xXor u) && !(orbitId (xXor u) == orbitId u) then 1 else 0) ∧
      (cardE + sumFinNat (fun u => if orbitId (xXor u) == orbitId u then 1 else 0) <
          2 * sumFinNat (fun u => if inS u then 1 else 0) →
        ∃ u : Fin cardE, inS u = true ∧ inS (xXor u) = true ∧ orbitId (xXor u) ≠ orbitId u)) ∧
    kD4OrbitCount * kD4StatesPerOrbit = kD4SignedStateCount ∧
    2 * kD4SignedStateCount - kD4ParentCard = kD4TranslateOverlapFloor ∧
    kD4MaxSelfOrbitUpper < kD4TranslateOverlapFloor ∧
    kD4TranslateOverlapFloor - kD4MaxSelfOrbitUpper = 41216

/-- Ledger 04 (Pillar B): Parent-Code Injectivity (|E| = 65,536), Self-Orbit Rank Cap (<= 10,496), Universal d_min = 0 on All 25/25 4x4 Crops, and Sharp d_min = 2 on All 6/6 3x8 & 8x3 Strips -/
def stmt_04_d4_crop_4x4_zero_vs_3x8_two : Prop :=
    (∀ u1 u2 : BitVec 16,
      evalParentCode kD4Rows u1 = evalParentCode kD4Rows u2 → u1 = u2) ∧
    (∀ (uDiff : BitVec 16) (sols : List (BitVec 16)),
      uDiff ≠ 0#16 → uDiff ≠ 0x8000#16 → sols.Nodup →
      (∀ u ∈ sols,
        ∃ st : Fin 16,
          d4SignedAction (evalParentCode kD4Rows u) st = evalParentCode kD4Rows (u ^^^ uDiff)) →
      sols.length ≤ kD4MaxSelfOrbitUpper) ∧
    (∀ x0 y0 : Nat,
      x0 < 5 → y0 < 5 →
      ∃ uDiff : BitVec 16,
        uDiff ≠ 0#16 ∧
        uDiff ≠ 0x8000#16 ∧
        evalParentCode kD4Rows uDiff ≠ 0#64 ∧
        evalParentCode kD4Rows uDiff ≠ 0xffffffffffffffff#64 ∧
        (evalParentCode kD4Rows uDiff) &&& rectMask8 x0 y0 4 4 = 0#64) ∧
    (∀ y0 : Nat,
      y0 < 6 →
      (∀ u1 u2 : BitVec 16,
        u1 ≠ u2 →
        2 ≤ bitVecPopcount
          (((evalParentCode kD4Rows u1) &&& rectMask8 0 y0 8 3) ^^^
           ((evalParentCode kD4Rows u2) &&& rectMask8 0 y0 8 3))) ∧
      (∃ u1 u2 : BitVec 16,
        u1 ≠ u2 ∧
        bitVecPopcount
          (((evalParentCode kD4Rows u1) &&& rectMask8 0 y0 8 3) ^^^
           ((evalParentCode kD4Rows u2) &&& rectMask8 0 y0 8 3)) = 2)) ∧
    (∀ x0 : Nat,
      x0 < 6 →
      (∀ u1 u2 : BitVec 16,
        u1 ≠ u2 →
        2 ≤ bitVecPopcount
          (((evalParentCode kD4Rows u1) &&& rectMask8 x0 0 3 8) ^^^
           ((evalParentCode kD4Rows u2) &&& rectMask8 x0 0 3 8))) ∧
      (∃ u1 u2 : BitVec 16,
        u1 ≠ u2 ∧
        bitVecPopcount
          (((evalParentCode kD4Rows u1) &&& rectMask8 x0 0 3 8) ^^^
           ((evalParentCode kD4Rows u2) &&& rectMask8 x0 0 3 8)) = 2))

/-- Ledger 05 (Pillar C): scoreAsymD4 16-Group [-512, +512] Sharp Range (at y = -128), Exact Two-Byte lo/hi Split, Int8/UInt16 Accumulator Safety, and Lossless Int16 Recombination -/
def stmt_05_asym_d4_lohi_exact_no_overflow : Prop :=
    (∀ (y0 y1 y2 y3 : Int) (nib : Fin 16),
      -128 ≤ y0 → y0 ≤ 127 →
      -128 ≤ y1 → y1 ≤ 127 →
      -128 ≤ y2 → y2 ≤ 127 →
      -128 ≤ y3 → y3 ≤ 127 →
      -kAsymGroupAbsMax ≤ asymGroupSum y0 y1 y2 y3 nib ∧
      asymGroupSum y0 y1 y2 y3 nib ≤ kAsymGroupAbsMax) ∧
    (∃ nNeg nPos : Fin 16,
      asymGroupSum (-128) (-128) (-128) (-128) nNeg = -kAsymGroupAbsMax ∧
      asymGroupSum (-128) (-128) (-128) (-128) nPos = kAsymGroupAbsMax) ∧
    (∀ s : Int,
      -kAsymGroupAbsMax ≤ s → s ≤ kAsymGroupAbsMax →
      asymLoByte s ≤ 255 ∧
      -2 ≤ asymHiByte s ∧
      asymHiByte s ≤ 2 ∧
      256 * asymHiByte s + Int.ofNat (asymLoByte s) = s) ∧
    (∀ s : Fin 16 → Int,
      (∀ g : Fin 16, -kAsymGroupAbsMax ≤ s g ∧ s g ≤ kAsymGroupAbsMax) →
      -kAsymHiSumAbsMax ≤ sumFinInt (fun g => asymHiByte (s g)) ∧
      sumFinInt (fun g => asymHiByte (s g)) ≤ kAsymHiSumAbsMax ∧
      -128 ≤ sumFinInt (fun g => asymHiByte (s g)) ∧
      sumFinInt (fun g => asymHiByte (s g)) ≤ 127 ∧
      sumFinNat (fun g => asymLoByte (s g)) ≤ kAsymLoSumMax ∧
      kAsymLoSumMax ≤ 65535 ∧
      asymRecombine16
        (sumFinInt (fun g => asymHiByte (s g)))
        (sumFinNat (fun g => asymLoByte (s g))) = sumFinInt s ∧
      -kAsymTotalAbsMax ≤ sumFinInt s ∧
      sumFinInt s ≤ kAsymTotalAbsMax ∧
      kInt16Min ≤ sumFinInt s ∧
      sumFinInt s ≤ kInt16Max)

/-- Ledger 06 (Pillar C): Sharp ||H_4||_{infty -> 1} = 8, 12-Subpixel Common-Mode S Cancellation (||H_4 Fn||_1 <= 4 Without Clamping), 1/2-ULP Rounded Per-Cell L1 <= 4*scale + 2, and Kronecker Character Bound -/
def stmt_06_joint_pip_walsh_cell_l1_bound : Prop :=
    (∀ (e0 e1 e2 e3 D : Int),
      0 ≤ D →
      -D ≤ e0 → e0 ≤ D →
      -D ≤ e1 → e1 ≤ D →
      -D ≤ e2 → e2 ≤ D →
      -D ≤ e3 → e3 ≤ D →
      Int.ofNat (tuple4L1 (hadamard4 e0 e1 e2 e3)) ≤ 8 * D) ∧
    tuple4L1 (hadamard4 1 1 1 (-1)) = 8 ∧
    (∀ (R e0 e1 e2 e3 D : Int) (scale : Nat) (h0 h1 h2 h3 : Int),
      0 < D →
      -8 * D ≤ R → R ≤ 8 * D →
      -D ≤ e0 → e0 ≤ D →
      -D ≤ e1 → e1 ≤ D →
      -D ≤ e2 → e2 ≤ D →
      -D ≤ e3 → e3 ≤ D →
      -6 * D ≤ 12 * D * h0 - Int.ofNat scale * (hadamard4 (R + e0 + e1 + e2 + e3 - 2 * e0) (R + e0 + e1 + e2 + e3 - 2 * e1) (R + e0 + e1 + e2 + e3 - 2 * e2) (R + e0 + e1 + e2 + e3 - 2 * e3)).1 →
      12 * D * h0 - Int.ofNat scale * (hadamard4 (R + e0 + e1 + e2 + e3 - 2 * e0) (R + e0 + e1 + e2 + e3 - 2 * e1) (R + e0 + e1 + e2 + e3 - 2 * e2) (R + e0 + e1 + e2 + e3 - 2 * e3)).1 ≤ 6 * D →
      -6 * D ≤ 12 * D * h1 - Int.ofNat scale * (hadamard4 (R + e0 + e1 + e2 + e3 - 2 * e0) (R + e0 + e1 + e2 + e3 - 2 * e1) (R + e0 + e1 + e2 + e3 - 2 * e2) (R + e0 + e1 + e2 + e3 - 2 * e3)).2.1 →
      12 * D * h1 - Int.ofNat scale * (hadamard4 (R + e0 + e1 + e2 + e3 - 2 * e0) (R + e0 + e1 + e2 + e3 - 2 * e1) (R + e0 + e1 + e2 + e3 - 2 * e2) (R + e0 + e1 + e2 + e3 - 2 * e3)).2.1 ≤ 6 * D →
      -6 * D ≤ 12 * D * h2 - Int.ofNat scale * (hadamard4 (R + e0 + e1 + e2 + e3 - 2 * e0) (R + e0 + e1 + e2 + e3 - 2 * e1) (R + e0 + e1 + e2 + e3 - 2 * e2) (R + e0 + e1 + e2 + e3 - 2 * e3)).2.2.1 →
      12 * D * h2 - Int.ofNat scale * (hadamard4 (R + e0 + e1 + e2 + e3 - 2 * e0) (R + e0 + e1 + e2 + e3 - 2 * e1) (R + e0 + e1 + e2 + e3 - 2 * e2) (R + e0 + e1 + e2 + e3 - 2 * e3)).2.2.1 ≤ 6 * D →
      -6 * D ≤ 12 * D * h3 - Int.ofNat scale * (hadamard4 (R + e0 + e1 + e2 + e3 - 2 * e0) (R + e0 + e1 + e2 + e3 - 2 * e1) (R + e0 + e1 + e2 + e3 - 2 * e2) (R + e0 + e1 + e2 + e3 - 2 * e3)).2.2.2 →
      12 * D * h3 - Int.ofNat scale * (hadamard4 (R + e0 + e1 + e2 + e3 - 2 * e0) (R + e0 + e1 + e2 + e3 - 2 * e1) (R + e0 + e1 + e2 + e3 - 2 * e2) (R + e0 + e1 + e2 + e3 - 2 * e3)).2.2.2 ≤ 6 * D →
      (-12 * D ≤ R + e0 + e1 + e2 + e3 - 2 * e0 ∧ R + e0 + e1 + e2 + e3 - 2 * e0 ≤ 12 * D) ∧
      (-12 * D ≤ R + e0 + e1 + e2 + e3 - 2 * e1 ∧ R + e0 + e1 + e2 + e3 - 2 * e1 ≤ 12 * D) ∧
      (-12 * D ≤ R + e0 + e1 + e2 + e3 - 2 * e2 ∧ R + e0 + e1 + e2 + e3 - 2 * e2 ≤ 12 * D) ∧
      (-12 * D ≤ R + e0 + e1 + e2 + e3 - 2 * e3 ∧ R + e0 + e1 + e2 + e3 - 2 * e3 ≤ 12 * D) ∧
      h0.natAbs + h1.natAbs + h2.natAbs + h3.natAbs ≤ 4 * scale + 2) ∧
    (∀ (h0 h1 h2 h3 : Int) (neg0 neg1 neg2 : Bool),
      (cellWalshKronEval h0 h1 h2 h3 neg0 neg1 neg2).natAbs ≤ cellWalshKronUb h0 h1 h2 h3)

/-- Ledger 07 (Pillar C): Exact CARACAL_GRID (64 * 362 = 23,168 <= 32,767) & CARACAL_ARRAY16 (256 * 122 = 31,232 <= 32,767) Walsh Budgets and Inductive 2^m-Point FWHT Stage-by-Stage Int16 Safety -/
def stmt_07_joint_pip_fwht_int16_safe : Prop :=
    4 * kGridWalshScale + 2 = kGridCellWalshL1Max ∧
    kGridCells * kGridCellWalshL1Max = kGridTotalWalshL1Max ∧
    Int.ofNat kGridTotalWalshL1Max ≤ kInt16Max ∧
    4 * kArray16WalshScale + 2 = kArray16CellWalshL1Max ∧
    kArray16Cells * kArray16CellWalshL1Max = kArray16TotalWalshL1Max ∧
    Int.ofNat kArray16TotalWalshL1Max ≤ kInt16Max ∧
    (∀ (m : Nat) (a b : Vec2Pow m),
      vec2PowL1 (vec2PowAdd a b) ≤ vec2PowL1 a + vec2PowL1 b ∧
      vec2PowL1 (vec2PowSub a b) ≤ vec2PowL1 a + vec2PowL1 b) ∧
    (∀ (m : Nat) (t : Vec2Pow m),
      vec2PowMaxAbs (vec2PowFwht t) ≤ vec2PowL1 t) ∧
    (∀ (m : Nat) (t : Vec2Pow m),
      Int.ofNat (vec2PowL1 t) ≤ kInt16Max →
      vec2PowFitsInt16 t ∧ vec2PowFitsInt16 (vec2PowFwht t)) ∧
    (∀ (m : Nat) (lo hi : Vec2Pow m),
      Int.ofNat (vec2PowL1 (.node lo hi)) ≤ kInt16Max →
      vec2PowFitsInt16 (vec2PowFwht lo) ∧
      vec2PowFitsInt16 (vec2PowFwht hi) ∧
      vec2PowFitsInt16 (vec2PowFwht (.node lo hi)))

/-- Ledger 08 (Pillar D): Exact +1/+1 Bit ALLOW_MIRRORED | ALLOW_INVERTED Active-Hypothesis Scaling (14,656 -> 29,312 -> 58,624) and Universal Prior-Debit Invariance -/
def stmt_08_vtc_mir_inv_prior_debit_exact : Prop :=
    vtcActiveHypotheses (kD4OrbitCount * 4) false false = 14656 ∧
    vtcActiveHypotheses (kD4OrbitCount * 4) true false = 29312 ∧
    vtcActiveHypotheses (kD4OrbitCount * 4) false true = 29312 ∧
    vtcActiveHypotheses (kD4OrbitCount * 4) true true = kD4SignedStateCount ∧
    (∀ (baseHyps baseBits : Nat) (allowMir allowInv : Bool),
      vtcActiveHypotheses baseHyps allowMir allowInv * 2 ^ baseBits =
        baseHyps * 2 ^ vtcPriorDebitBits baseBits allowMir allowInv) ∧
    (∀ (baseHyps baseBits : Nat) (allowMir allowInv : Bool),
      baseHyps ≤ 2 ^ baseBits →
      vtcActiveHypotheses baseHyps allowMir allowInv ≤
        2 ^ vtcPriorDebitBits baseBits allowMir allowInv)

/-- Ledger 09 (Pillar D): VTC Multi-Hypothesis Multi-Beta-Look H0 Union + Markov False-Accept Guarantee (2^tau * M_{H0}(accept) <= P_{0,tot}) and n-Cell Fair-Sign E_0[LR] = 1 Product Identity -/
def stmt_09_vtc_h0_union_bound_pfa : Prop :=
    (∀ (baseHyps baseBits H L Ω : Nat) (allowMir allowInv : Bool)
       (p0 : Fin Ω → Nat) (lrNum : Fin H → Fin L → Fin Ω → Nat)
       (tauBits lrDen : Nat),
      0 < lrDen →
      baseHyps ≤ 2 ^ baseBits →
      H ≤ vtcActiveHypotheses baseHyps allowMir allowInv →
      (∀ (h : Fin H) (ℓ : Fin L),
        sumFinNat (fun ω => p0 ω * lrNum h ℓ ω) ≤ sumFinNat p0 * lrDen) →
      2 ^ tauBits *
        vtcFalseAcceptMass p0 lrNum (vtcPriorDebitBits baseBits allowMir allowInv) tauBits lrDen ≤
          sumFinNat p0) ∧
    (∀ cells : List (Nat × Nat × Bool),
      sumFinNat (fun mask : Fin (2 ^ cells.length) => fairSignWordLrNum cells mask.val) =
        2 ^ cells.length * fairSignWordLrDen cells)

/-- Ledger 10 (Pillar E): Multi-Scale M1/M3 Strict 2D Prefix Lattice Bounds Check, Coordinate Recovery, Dominance over 1D Flattened Offsets, and n = 22 Row-Wrap False-Match Prevention -/
def stmt_10_ms_prefix_2d_no_row_wrap : Prop :=
    (∀ (n : Nat) (x y dx dy : Int),
      msInBounds2D n x y dx dy = true →
      msInBounds1D n x y dx dy = true ∧
      ((x + dx) + Int.ofNat n * (y + dy)).toNat < n * n ∧
      ((x + dx) + Int.ofNat n * (y + dy)).toNat % n = (x + dx).toNat ∧
      ((x + dx) + Int.ofNat n * (y + dy)).toNat / n = (y + dy).toNat) ∧
    (∀ (q n : Nat) (syncGrid : Nat → Fin 8) (x y : Int) (pref : List (MsCellObs q)),
      msPrefixMatches2D n syncGrid x y pref ≤ msPrefixMatches1D n syncGrid x y pref) ∧
    msInBounds2D 22 19 4 3 0 = false ∧
    msInBounds1D 22 19 4 3 0 = true ∧
    (∃ (syncGrid : Nat → Fin 8) (pref : List (MsCellObs 4)),
      pref.length = 5 ∧
      msPrefixMatches2D 22 syncGrid 19 4 pref = 2 ∧
      msPrefixMatches1D 22 syncGrid 19 4 pref = 5)

/-- Ledger 11 (Pillar E): q-ary (q = 4 M1, q = 8 M3) Boolean-Cube Walsh Pip Inversion Identity and Universal msPipMax / msUbRawSum Joint-Score Upper Bound -/
def stmt_11_ms_walsh_pip_identity_and_pmax : Prop :=
    (∀ (bias pip : Fin 4) (pScore : Fin 4 → Int),
      sumFinInt (fun j : Fin 4 =>
        walshSign (pip.val ^^^ bias.val) j.val * msCellWalshCoeff bias pScore j) =
      4 * pScore pip) ∧
    (∀ (bias pip : Fin 8) (pScore : Fin 8 → Int),
      sumFinInt (fun j : Fin 8 =>
        walshSign (pip.val ^^^ bias.val) j.val * msCellWalshCoeff bias pScore j) =
      8 * pScore pip) ∧
    (∀ (q : Nat) (hq : 1 ≤ q) (pScore : Fin q → Int) (l : Fin q),
      pScore l ≤ msPipMax hq pScore) ∧
    (∀ (q : Nat) (hq : 1 ≤ q) (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
       (cells : List (MsCellObs q)) (pipChoice : Nat → Fin q),
      msJointExactScore n syncGrid x y cells pipChoice ≤
        Int.ofNat q * msUbRawSum hq n syncGrid x y cells)

/-- Ledger 12 (Pillar E): Exact Additive Suffix Upper-Bound (rem_ub) Envelope, Monotone Checkpoint Tightening, Zero-Slack Floor-Division Equivalence (q * ubRaw <= thresh <-> ubRaw <= thresh / q), and Lossless Pruning -/
def stmt_12_ms_rem_ub_suffix_pruning_exact : Prop :=
    (∀ (q : Nat) (hq : 1 ≤ q) (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
       (smaxFn : MsCellObs q → Int) (pref suff : List (MsCellObs q)),
      (∀ r ∈ suff, (∀ s : Fin 8, r.syncScore s ≤ smaxFn r) ∧
        -10 ≤ smaxFn r + msPipMax hq r.pipScore) →
      msUbRawSum hq n syncGrid x y (pref ++ suff) ≤
        msUbRawSum hq n syncGrid x y pref + msRemUbSuffix hq smaxFn suff) ∧
    (∀ (q : Nat) (hq : 1 ≤ q) (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
       (smaxFn : MsCellObs q → Int) (pref : List (MsCellObs q))
       (r : MsCellObs q) (rest : List (MsCellObs q)),
      (∀ s : Fin 8, r.syncScore s ≤ smaxFn r) →
      -10 ≤ smaxFn r + msPipMax hq r.pipScore →
      msUbRawSum hq n syncGrid x y (pref ++ [r]) + msRemUbSuffix hq smaxFn rest ≤
        msUbRawSum hq n syncGrid x y pref + msRemUbSuffix hq smaxFn (r :: rest)) ∧
    (∀ (q : Nat) (ubRaw thresh : Int),
      0 < q →
      (Int.ofNat q * ubRaw ≤ thresh ↔ ubRaw ≤ thresh / Int.ofNat q) ∧
      (0 ≤ thresh → thresh.tdiv (Int.ofNat q) = thresh / Int.ofNat q)) ∧
    (∀ (q : Nat) (hq : 1 ≤ q) (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
       (smaxFn : MsCellObs q → Int) (pref suff : List (MsCellObs q)) (thresh : Int),
      (∀ r ∈ suff, (∀ s : Fin 8, r.syncScore s ≤ smaxFn r) ∧
        -10 ≤ smaxFn r + msPipMax hq r.pipScore) →
      msUbRawSum hq n syncGrid x y pref + msRemUbSuffix hq smaxFn suff ≤
        thresh / Int.ofNat q →
      ∀ pipChoice : Nat → Fin q,
        msJointExactScore n syncGrid x y (pref ++ suff) pipChoice ≤ thresh)

/-- Ledger 13 (Pillar F): Zhang (2000) Planar-Homography Image-of-the-Absolute-Conic (IAC) Adjugate Inversion, Homography Orthogonality & Equal-Norm Linear Constraints (h1^T B h2 = 0, h1^T B h1 = h2^T B h2), and Strict Positive-Definiteness -/
def stmt_13_zhang_iac_homography_orthogonality : Prop :=
    (∀ (K : PinholeKInt) (r : Vec3Int),
      applyKAdjInt K (applyKInt K r) = vec3Scale (K.fx * K.fy * K.d) r) ∧
    (∀ (K : PinholeKInt) (h1 h2 : Vec3Int),
      zhangIacBilin K h1 h2 = zhangIacBilin K h2 h1) ∧
    (∀ (K : PinholeKInt) (s : Int) (r1 r2 : Vec3Int),
      vec3Dot r1 r2 = 0 →
      vec3Dot r1 r1 = vec3Dot r2 r2 →
      let h1 := vec3Scale s (applyKInt K r1)
      let h2 := vec3Scale s (applyKInt K r2)
      zhangIacBilin K h1 h2 = 0 ∧
      zhangIacBilin K h1 h1 = zhangIacBilin K h2 h2) ∧
    (∀ (K : PinholeKInt) (h : Vec3Int),
      0 ≤ zhangIacBilin K h h ∧
      (K.fx ≠ 0 → K.fy ≠ 0 → K.d ≠ 0 → h ≠ { x := 0, y := 0, z := 0 } →
        0 < zhangIacBilin K h h))


/-- Ledger 14 (Pillar G): Sparse Micro-Lattice Albedo Far-Field Correlation Monotonicity and `+3.28 dB` (`> 2x` Energy) Gain over `0.80`-Fill `Caracal M1` -/
def stmt_14_sparse_albedo_farfield_contrast_gain : Prop :=
    (∀ (n1 d1 n2 d2 : Int),
      0 < d1 → 0 < d2 → n1 * d2 ≤ n2 * d1 →
      scFarContrast n1 d1 * d2 ≤ scFarContrast n2 d2 * d1) ∧
    (scFarEnergyNum 15 16 * (5 * 5) = 4900 ∧
     scFarEnergyNum 4 5 * (16 * 16) = 2304 ∧
     2 * (scFarEnergyNum 4 5 * (16 * 16)) < scFarEnergyNum 15 16 * (5 * 5)) ∧
    (2 * (scFarEnergyNum 4 5 * (1000 * 1000)) < scFarEnergyNum 946 1000 * (5 * 5) ∧
     89 * (1000 * 1000) < 100 * (946 * 946))

/-- Ledger 15 (Pillar G): Closed-Form `512 x 512 x 4` (`1,048,576` Oriented Windows, Covering `64 x 64` Tier M & `256 x 256` Tier F) `3 x 3` `GF(8)` Rotation-Unique De Bruijn Micro-Torus Left-Inverse & Injectivity -/
def stmt_15_debruijn_gf8_3x3_dihedral_unique_torus_injectivity : Prop :=
    (∀ (r : Fin 4) (w : Sc2Win3x3), sc2Rot3x3 (sc2RotInv r) (sc2Rot3x3 r w) = w) ∧
    (∀ (ux uy : Fin 3) (r : Fin 4),
      kSc2OriDecode (sc2OriMask9 (sc2Rot3x3 r (sc2BeaconWin ux uy))) = some (ux, uy, r)) ∧
    (∀ i : Fin 512, kSc2Db9Inv (sc2Word9 kSc2Db9Bit i.val) = i.val) ∧
    (∀ (x0 y0 : Nat) (r : Fin 4),
      x0 < 512 → y0 < 512 →
      sc2Decode3x3 kSc2Db9Inv kSc2OriDecode (sc2Rot3x3 r (sc2Crop3x3 kSc2Db9Bit x0 y0)) =
        some (x0, y0, r)) ∧
    (∀ (x1 y1 x2 y2 : Nat) (r1 r2 : Fin 4),
      x1 < 512 → y1 < 512 → x2 < 512 → y2 < 512 →
      sc2Rot3x3 r1 (sc2Crop3x3 kSc2Db9Bit x1 y1) = sc2Rot3x3 r2 (sc2Crop3x3 kSc2Db9Bit x2 y2) →
      x1 = x2 ∧ y1 = y2 ∧ r1 = r2)

/-- Ledger 16 (Pillar G): `16`-Ring `0.60^j` Golden-Angle Concentric Tower Continuous Dual-Ring Coverage (`50 m -> 3 cm`, `1,667:1`) & All-Pairs Angular Non-Collinearity -/
def stmt_16_golden_angle_concentric_16ring_scale_coverage : Prop :=
    (∀ zMm : Nat, 6 ≤ zMm → zMm ≤ 53333 →
      let pair := sc2SelectRingPair zMm
      pair.1.val < pair.2.val ∧
      sc2RingInAnnulus 18 225 zMm pair.1 ∧
      sc2RingInAnnulus 18 225 zMm pair.2) ∧
    (∀ zMm : Nat, 30 ≤ zMm → zMm ≤ 50000 →
      let pair := sc2SelectRingPair zMm
      pair.1.val < pair.2.val ∧
      sc2RingInAnnulus 18 225 zMm pair.1 ∧
      sc2RingInAnnulus 18 225 zMm pair.2) ∧
    (∀ j : Fin 15,
      6492 ≤ sc2CyclicDistMdeg 36000
        (sc2GoldenPhase10Mdeg ⟨j.val, by omega⟩)
        (sc2GoldenPhase10Mdeg ⟨j.val + 1, by omega⟩)) ∧
    (∀ j1 j2 : Fin 16, j1 ≠ j2 →
      588 ≤ sc2CyclicDistMdeg 36000 (sc2GoldenPhase10Mdeg j1) (sc2GoldenPhase10Mdeg j2))


/-- Ledger 17 (Pillar G): `[GF(8)]^9` Hamming Sphere-Packing Impossibility of `d_sym >= 5` at `N = 256` & `min_win_votes >= 2` Multi-Window Consensus `H0` False-Accept Bound -/
def stmt_17_sc2_multi_window_consensus_and_sphere_packing_bound : Prop :=
    (sc2Gf8SpaceCard 9 = 134217728 ∧
     sc2OrientedKeyCount 256 = 262144 ∧
     sc2HammingBallVol9 8 1 = 64 ∧
     sc2HammingBallVol9 8 2 = 1828 ∧
     sc2OrientedKeyCount 256 * sc2HammingBallVol9 8 1 * 8 = sc2Gf8SpaceCard 9 ∧
     sc2Gf8SpaceCard 9 < sc2OrientedKeyCount 256 * sc2HammingBallVol9 8 2) ∧
    (sc2OrientedKeyCount 256 * 512 = sc2Gf8SpaceCard 9 ∧
     sc2OrientedKeyCount 256 * 262144 = sc2Gf8SpaceCard 12 ∧
     sc2OrientedKeyCount 256 * 68719476736 = sc2Gf8SpaceCard 18) ∧
    (∀ (nSide distinctCells numPairs : Nat),
      9 ≤ distinctCells →
      sc2OrientedKeyCount nSide * (8 ^ (distinctCells - 9)) ≤ sc2Gf8SpaceCard 9 →
      numPairs * sc2OrientedKeyCount nSide ≤ numPairs * sc2Gf8SpaceCard 9 ∧
      sc2OrientedKeyCount nSide ≤ sc2Gf8SpaceCard distinctCells)

end Challenge
