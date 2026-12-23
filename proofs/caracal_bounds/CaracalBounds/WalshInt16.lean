/-
  CaracalBounds/WalshInt16.lean
  Pillar C (Theorems 05..07):
    05. `asym_d4_lohi_exact_no_overflow`: Exact `scoreAsymD4` 16-group two-byte `lo/hi` split
        (`s_g in [-512, +512]` sharp at `y = -128`, `lo_g in [0, 255]`, `hi_g in [-2, +2]`,
        16-group `sum_hi in [-32, +32] <= [-128, +127]`, `sum_lo in [0, 4080] <= [0, 65535]`,
        and lossless `256 * sum_hi + sum_lo = sum s_g in [-8192, +8192] <= [-32768, +32767]`).
    06. `joint_pip_walsh_cell_l1_bound`: Sharp `||H_4||_{infty -> 1} = 8`, 12-subpixel common-mode
        `S` cancellation (`||H_4 Fn||_1 <= 4` without clamping), universal `1/2`-ULP integer-rounded
        per-cell Walsh L1 bound `|h0| + |h1| + |h2| + |h3| <= 4 * scale + 2`, and rank-1 Kronecker
        character upper bound `|cellWalshKronEval| <= cellWalshKronUb`.
    07. `joint_pip_fwht_int16_safe`: Exact `CARACAL_GRID` (`scale = 90 -> 362`, `64 * 362 = 23,168 <= 32,767`)
        and `CARACAL_ARRAY16` (`scale = 30 -> 122`, `256 * 122 = 31,232 <= 32,767`) budgets, multi-cell
        accumulation L1 subadditivity, and inductive `2^m`-point FWHT butterfly stage-by-stage `int16`
        (`[-32768, +32767]`) non-overflow.
-/

import CaracalBounds.Defs
import CaracalBounds.Fixtures
import CaracalBounds.D4Orbit

namespace CaracalBounds

/-! ### 1. `scoreAsymD4` Two-Byte `lo/hi` Split & 16-Group Non-Overflow (Theorem 05) -/

theorem asymGroupSum_bounds (y0 y1 y2 y3 : Int) (nib : Fin 16)
    (h0 : -128 ≤ y0 ∧ y0 ≤ 127)
    (h1 : -128 ≤ y1 ∧ y1 ≤ 127)
    (h2 : -128 ≤ y2 ∧ y2 ≤ 127)
    (h3 : -128 ≤ y3 ∧ y3 ≤ 127) :
    -kAsymGroupAbsMax ≤ asymGroupSum y0 y1 y2 y3 nib ∧
      asymGroupSum y0 y1 y2 y3 nib ≤ kAsymGroupAbsMax := by
  unfold asymGroupSum kAsymGroupAbsMax
  have t0 : -128 ≤ (if Nat.testBit nib.val 0 then -y0 else y0) ∧
      (if Nat.testBit nib.val 0 then -y0 else y0) ≤ 128 := by split <;> omega
  have t1 : -128 ≤ (if Nat.testBit nib.val 1 then -y1 else y1) ∧
      (if Nat.testBit nib.val 1 then -y1 else y1) ≤ 128 := by split <;> omega
  have t2 : -128 ≤ (if Nat.testBit nib.val 2 then -y2 else y2) ∧
      (if Nat.testBit nib.val 2 then -y2 else y2) ≤ 128 := by split <;> omega
  have t3 : -128 ≤ (if Nat.testBit nib.val 3 then -y3 else y3) ∧
      (if Nat.testBit nib.val 3 then -y3 else y3) ≤ 128 := by split <;> omega
  omega

theorem asymLoHi_single_exact (s : Int)
    (hLo : -kAsymGroupAbsMax ≤ s) (hHi : s ≤ kAsymGroupAbsMax) :
    asymLoByte s ≤ 255 ∧
    -2 ≤ asymHiByte s ∧
    asymHiByte s ≤ 2 ∧
    256 * asymHiByte s + Int.ofNat (asymLoByte s) = s := by
  unfold asymLoByte asymHiByte kAsymGroupAbsMax at *
  simp only [Int.ofNat_eq_natCast]
  omega

private theorem asym16_fold_bounds (s : Fin 16 → Int)
    (hS : ∀ g : Fin 16, -kAsymGroupAbsMax ≤ s g ∧ s g ≤ kAsymGroupAbsMax) :
    ∀ (gs : List (Fin 16)),
      -2 * Int.ofNat gs.length ≤ gs.foldl (fun acc g => acc + asymHiByte (s g)) 0 ∧
      gs.foldl (fun acc g => acc + asymHiByte (s g)) 0 ≤ 2 * Int.ofNat gs.length ∧
      gs.foldl (fun acc g => acc + asymLoByte (s g)) 0 ≤ 255 * gs.length ∧
      256 * gs.foldl (fun acc g => acc + asymHiByte (s g)) 0 +
        Int.ofNat (gs.foldl (fun acc g => acc + asymLoByte (s g)) 0) =
          gs.foldl (fun acc g => acc + s g) 0 ∧
      -512 * Int.ofNat gs.length ≤ gs.foldl (fun acc g => acc + s g) 0 ∧
      gs.foldl (fun acc g => acc + s g) 0 ≤ 512 * Int.ofNat gs.length
  | [] => by simp
  | g :: rest => by
      have hg := hS g
      have hSplit := asymLoHi_single_exact (s g) hg.1 hg.2
      unfold kAsymGroupAbsMax at hg
      have ih := asym16_fold_bounds s hS rest
      simp only [List.foldl_cons, Int.zero_add, Nat.zero_add, List.length_cons]
      rw [foldl_add_int_init (fun x => asymHiByte (s x)) rest (asymHiByte (s g)),
          foldl_add_nat_init (fun x => asymLoByte (s x)) rest (asymLoByte (s g)),
          foldl_add_int_init s rest (s g)]
      simp only [Int.ofNat_eq_natCast] at hSplit ih ⊢
      omega

/-- Theorem 05: Exact `scoreAsymD4` 16-group two-byte `lo/hi` split (`[-512, +512]` sharp at `y = -128`),
    `int8_t` high-byte accumulator safety (`[-32, +32] <= [-128, +127]`), `uint16_t` low-byte accumulator
    safety (`[0, 4080] <= [0, 65535]`), and lossless `int16_t` recombination (`[-8192, +8192] <= [-32768, +32767]`). -/
theorem asym_d4_lohi_exact_no_overflow :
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
      sumFinInt s ≤ kInt16Max) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro y0 y1 y2 y3 nib h0a h0b h1a h1b h2a h2b h3a h3b
    exact asymGroupSum_bounds y0 y1 y2 y3 nib ⟨h0a, h0b⟩ ⟨h1a, h1b⟩ ⟨h2a, h2b⟩ ⟨h3a, h3b⟩
  · exact ⟨⟨0, by decide⟩, ⟨15, by decide⟩, by decide, by decide⟩
  · intro s hLo hHi
    exact asymLoHi_single_exact s hLo hHi
  · intro s hS
    have h16 := asym16_fold_bounds s hS (List.finRange 16)
    rw [List.length_finRange] at h16
    unfold sumFinInt sumFinNat asymRecombine16 kAsymHiSumAbsMax kAsymLoSumMax
      kAsymTotalAbsMax kInt16Min kInt16Max
    dsimp only at h16 ⊢
    simp only [Int.ofNat_eq_natCast] at h16 ⊢
    omega

/-! ### 2. 4-Term Joint Body + Pip Walsh L1 Bound & Kronecker Character Bound (Theorem 06) -/

theorem hadamard4_linf_to_l1 (e0 e1 e2 e3 D : Int)
    (hD : 0 ≤ D)
    (he0 : -D ≤ e0 ∧ e0 ≤ D)
    (he1 : -D ≤ e1 ∧ e1 ≤ D)
    (he2 : -D ≤ e2 ∧ e2 ≤ D)
    (he3 : -D ≤ e3 ∧ e3 ≤ D) :
    Int.ofNat (tuple4L1 (hadamard4 e0 e1 e2 e3)) ≤ 8 * D := by
  unfold tuple4L1 hadamard4
  dsimp only
  simp only [Int.ofNat_eq_natCast]
  omega

theorem subpixel12_common_mode_cancel_l1 (R e0 e1 e2 e3 D : Int)
    (_hD : 0 ≤ D)
    (hR : -8 * D ≤ R ∧ R ≤ 8 * D)
    (he0 : -D ≤ e0 ∧ e0 ≤ D)
    (he1 : -D ≤ e1 ∧ e1 ≤ D)
    (he2 : -D ≤ e2 ∧ e2 ≤ D)
    (he3 : -D ≤ e3 ∧ e3 ≤ D) :
    let S := R + e0 + e1 + e2 + e3
    (-12 * D ≤ S - 2 * e0 ∧ S - 2 * e0 ≤ 12 * D) ∧
    (-12 * D ≤ S - 2 * e1 ∧ S - 2 * e1 ≤ 12 * D) ∧
    (-12 * D ≤ S - 2 * e2 ∧ S - 2 * e2 ≤ 12 * D) ∧
    (-12 * D ≤ S - 2 * e3 ∧ S - 2 * e3 ≤ 12 * D) ∧
    Int.ofNat (tuple4L1 (hadamard4 (S - 2 * e0) (S - 2 * e1) (S - 2 * e2) (S - 2 * e3))) ≤ 48 * D := by
  dsimp only
  unfold tuple4L1 hadamard4
  dsimp only
  simp only [Int.ofNat_eq_natCast]
  omega

private theorem natAbs_scaled_round_le (d : Nat) (scale : Nat) (h w : Int)
    (hRound : -6 * Int.ofNat d ≤ 12 * Int.ofNat d * h - Int.ofNat scale * w ∧
              12 * Int.ofNat d * h - Int.ofNat scale * w ≤ 6 * Int.ofNat d) :
    12 * d * h.natAbs ≤ scale * w.natAbs + 6 * d := by
  have hTri : (12 * Int.ofNat d * h).natAbs ≤ (Int.ofNat scale * w).natAbs + 6 * d := by
    let X : Int := 12 * Int.ofNat d * h
    let Y : Int := Int.ofNat scale * w
    have hR : -6 * (d : Int) ≤ X - Y ∧ X - Y ≤ 6 * (d : Int) := by
      simpa [X, Y, Int.ofNat_eq_natCast] using hRound
    change X.natAbs ≤ Y.natAbs + 6 * d
    omega
  have hL : (12 * Int.ofNat d * h).natAbs = 12 * d * h.natAbs := by
    rw [Int.natAbs_mul, Int.natAbs_mul]
    simp
  have hR : (Int.ofNat scale * w).natAbs = scale * w.natAbs := by
    rw [Int.natAbs_mul]
    simp
  omega

/-- Theorem 06: Sharp `||H_4||_{infty -> 1} = 8`, 12-subpixel common-mode `S` cancellation
    (`||H_4 Fn||_1 <= 4` without clamping), universal `1/2`-ULP rounded L1 bound
    `|h0| + |h1| + |h2| + |h3| <= 4 * scale + 2`, and rank-1 Kronecker character upper bound. -/
theorem joint_pip_walsh_cell_l1_bound :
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
      (cellWalshKronEval h0 h1 h2 h3 neg0 neg1 neg2).natAbs ≤ cellWalshKronUb h0 h1 h2 h3) := by
  refine ⟨?_, by decide, ?_, ?_⟩
  · intro e0 e1 e2 e3 D hD h0a h0b h1a h1b h2a h2b h3a h3b
    exact hadamard4_linf_to_l1 e0 e1 e2 e3 D hD ⟨h0a, h0b⟩ ⟨h1a, h1b⟩ ⟨h2a, h2b⟩ ⟨h3a, h3b⟩
  · intro R e0 e1 e2 e3 D scale h0 h1 h2 h3 hDpos hRa hRb h0a h0b h1a h1b h2a h2b h3a h3b
    intro r0a r0b r1a r1b r2a r2b r3a r3b
    have hD0 : 0 ≤ D := by omega
    have hSub := subpixel12_common_mode_cancel_l1 R e0 e1 e2 e3 D hD0
      ⟨hRa, hRb⟩ ⟨h0a, h0b⟩ ⟨h1a, h1b⟩ ⟨h2a, h2b⟩ ⟨h3a, h3b⟩
    dsimp only at hSub
    refine ⟨hSub.1, hSub.2.1, hSub.2.2.1, hSub.2.2.2.1, ?_⟩
    let d : Nat := D.toNat
    have hdPos : 0 < d := by omega
    have hDEq : D = Int.ofNat d := by simp only [d, Int.ofNat_eq_natCast]; omega
    rw [hDEq] at r0a r0b r1a r1b r2a r2b r3a r3b
    let S := R + e0 + e1 + e2 + e3
    let w := hadamard4 (S - 2 * e0) (S - 2 * e1) (S - 2 * e2) (S - 2 * e3)
    have b0 := natAbs_scaled_round_le d scale h0 w.1 ⟨r0a, r0b⟩
    have b1 := natAbs_scaled_round_le d scale h1 w.2.1 ⟨r1a, r1b⟩
    have b2 := natAbs_scaled_round_le d scale h2 w.2.2.1 ⟨r2a, r2b⟩
    have b3 := natAbs_scaled_round_le d scale h3 w.2.2.2 ⟨r3a, r3b⟩
    have hWL1 : w.1.natAbs + w.2.1.natAbs + w.2.2.1.natAbs + w.2.2.2.natAbs ≤ 48 * d := by
      have h5 := hSub.2.2.2.2
      rw [hDEq] at h5
      unfold tuple4L1 at h5
      change Int.ofNat (w.1.natAbs + w.2.1.natAbs + w.2.2.1.natAbs + w.2.2.2.natAbs) ≤
        48 * Int.ofNat d at h5
      simp only [Int.ofNat_eq_natCast] at h5
      omega
    have hMul :
        (12 * d) * (h0.natAbs + h1.natAbs + h2.natAbs + h3.natAbs) ≤
          (12 * d) * (4 * scale + 2) := by
      calc
        (12 * d) * (h0.natAbs + h1.natAbs + h2.natAbs + h3.natAbs)
            = 12 * d * h0.natAbs + 12 * d * h1.natAbs + 12 * d * h2.natAbs + 12 * d * h3.natAbs := by
                simp [Nat.mul_add, Nat.add_assoc]
        _ ≤ (scale * w.1.natAbs + 6 * d) + (scale * w.2.1.natAbs + 6 * d) +
            (scale * w.2.2.1.natAbs + 6 * d) + (scale * w.2.2.2.natAbs + 6 * d) := by
                omega
        _ = scale * (w.1.natAbs + w.2.1.natAbs + w.2.2.1.natAbs + w.2.2.2.natAbs) + 24 * d := by
                simp [Nat.mul_add]
                omega
        _ ≤ scale * (48 * d) + 24 * d := by
                have := Nat.mul_le_mul_left scale hWL1
                omega
        _ = (12 * d) * (4 * scale + 2) := by
                rw [Nat.mul_add]
                have h48 : scale * (48 * d) = 12 * d * (4 * scale) := by
                  calc
                    scale * (48 * d) = 48 * (scale * d) := by ac_rfl
                    _ = 12 * 4 * (scale * d) := rfl
                    _ = 12 * d * (4 * scale) := by ac_rfl
                rw [h48]
                omega
    exact Nat.le_of_mul_le_mul_left hMul (by omega)
  · intro h0 h1 h2 h3 neg0 neg1 neg2
    cases neg0 <;> cases neg1 <;> cases neg2 <;>
      (simp only [cellWalshKronEval, cellWalshKronUb, hadamard4, Bool.false_eq_true, ↓reduceIte, Int.one_mul, Int.neg_mul]; omega)

/-! ### 3. `CARACAL_GRID` / `CARACAL_ARRAY16` Budgets & `2^m`-Point FWHT `int16` Safety (Theorem 07) -/

theorem vec2PowL1_add_sub_le :
    ∀ {m : Nat} (a b : Vec2Pow m),
      vec2PowL1 (vec2PowAdd a b) ≤ vec2PowL1 a + vec2PowL1 b ∧
      vec2PowL1 (vec2PowSub a b) ≤ vec2PowL1 a + vec2PowL1 b
  | 0, .leaf _, .leaf _ => by
      simp only [vec2PowAdd, vec2PowSub, vec2PowL1]
      omega
  | _ + 1, .node a0 a1, .node b0 b1 => by
      have ih0 := vec2PowL1_add_sub_le a0 b0
      have ih1 := vec2PowL1_add_sub_le a1 b1
      simp only [vec2PowAdd, vec2PowSub, vec2PowL1]
      omega

theorem vec2PowMaxAbs_add_sub_le :
    ∀ {m : Nat} (a b : Vec2Pow m),
      vec2PowMaxAbs (vec2PowAdd a b) ≤ vec2PowMaxAbs a + vec2PowMaxAbs b ∧
      vec2PowMaxAbs (vec2PowSub a b) ≤ vec2PowMaxAbs a + vec2PowMaxAbs b
  | 0, .leaf _, .leaf _ => by
      simp only [vec2PowAdd, vec2PowSub, vec2PowMaxAbs]
      omega
  | _ + 1, .node a0 a1, .node b0 b1 => by
      have ih0 := vec2PowMaxAbs_add_sub_le a0 b0
      have ih1 := vec2PowMaxAbs_add_sub_le a1 b1
      simp only [vec2PowAdd, vec2PowSub, vec2PowMaxAbs]
      omega

theorem vec2PowMaxAbs_le_l1 :
    ∀ {m : Nat} (t : Vec2Pow m), vec2PowMaxAbs t ≤ vec2PowL1 t
  | 0, .leaf _ => Nat.le_refl _
  | _ + 1, .node lo hi => by
      have ih0 := vec2PowMaxAbs_le_l1 lo
      have ih1 := vec2PowMaxAbs_le_l1 hi
      simp only [vec2PowMaxAbs, vec2PowL1]
      omega

theorem vec2PowMaxAbs_fwht_le_l1 :
    ∀ {m : Nat} (t : Vec2Pow m), vec2PowMaxAbs (vec2PowFwht t) ≤ vec2PowL1 t
  | 0, .leaf _ => Nat.le_refl _
  | _ + 1, .node lo hi => by
      have ih0 := vec2PowMaxAbs_fwht_le_l1 lo
      have ih1 := vec2PowMaxAbs_fwht_le_l1 hi
      have hB := vec2PowMaxAbs_add_sub_le (vec2PowFwht lo) (vec2PowFwht hi)
      simp only [vec2PowFwht, vec2PowMaxAbs, vec2PowL1]
      omega

theorem vec2PowFitsInt16_of_maxAbs :
    ∀ {m : Nat} (t : Vec2Pow m),
      Int.ofNat (vec2PowMaxAbs t) ≤ kInt16Max → vec2PowFitsInt16 t
  | 0, .leaf _ => by
      simp only [vec2PowMaxAbs, vec2PowFitsInt16, kInt16Max, Int.ofNat_eq_natCast]
      omega
  | _ + 1, .node lo hi => by
      simp only [vec2PowMaxAbs, vec2PowFitsInt16, kInt16Max, Int.ofNat_eq_natCast]
      intro h
      exact ⟨vec2PowFitsInt16_of_maxAbs lo (by simp only [kInt16Max, Int.ofNat_eq_natCast]; omega),
             vec2PowFitsInt16_of_maxAbs hi (by simp only [kInt16Max, Int.ofNat_eq_natCast]; omega)⟩

/-- Theorem 07: Exact `CARACAL_GRID` (`64 * 362 = 23,168 <= 32,767`) and `CARACAL_ARRAY16`
    (`256 * 122 = 31,232 <= 32,767`) joint-Walsh `int16_t` budgets, multi-cell table accumulation
    L1 subadditivity, and inductive `2^m`-point FWHT butterfly stage-by-stage `int16_t` non-overflow. -/
theorem joint_pip_fwht_int16_safe :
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
      vec2PowFitsInt16 (vec2PowFwht (.node lo hi))) := by
  refine ⟨by decide, by decide, by decide, by decide, by decide, by decide,
          fun _ a b => vec2PowL1_add_sub_le a b,
          fun _ t => vec2PowMaxAbs_fwht_le_l1 t,
          ?_, ?_⟩
  · intro _ t hL1
    have h1 := vec2PowMaxAbs_le_l1 t
    have h2 := vec2PowMaxAbs_fwht_le_l1 t
    simp only [kInt16Max, Int.ofNat_eq_natCast] at hL1
    exact ⟨vec2PowFitsInt16_of_maxAbs t (by simp only [kInt16Max, Int.ofNat_eq_natCast]; omega),
           vec2PowFitsInt16_of_maxAbs (vec2PowFwht t) (by simp only [kInt16Max, Int.ofNat_eq_natCast]; omega)⟩
  · intro _ lo hi hL1
    simp only [vec2PowL1, kInt16Max, Int.ofNat_eq_natCast] at hL1
    have h0 := vec2PowMaxAbs_fwht_le_l1 lo
    have h1 := vec2PowMaxAbs_fwht_le_l1 hi
    have h2 := vec2PowMaxAbs_fwht_le_l1 (.node lo hi)
    simp only [vec2PowL1] at h2
    exact ⟨vec2PowFitsInt16_of_maxAbs (vec2PowFwht lo) (by simp only [kInt16Max, Int.ofNat_eq_natCast]; omega),
           vec2PowFitsInt16_of_maxAbs (vec2PowFwht hi) (by simp only [kInt16Max, Int.ofNat_eq_natCast]; omega),
           vec2PowFitsInt16_of_maxAbs (vec2PowFwht (.node lo hi)) (by simp only [kInt16Max, Int.ofNat_eq_natCast]; omega)⟩

end CaracalBounds
