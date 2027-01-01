/-
  CaracalBounds/VtcH0.lean
  Pillar D (Theorems 08..09):
    08. `vtc_mir_inv_prior_debit_exact`: Exact `+1 / +1` bit `ALLOW_MIRRORED | ALLOW_INVERTED`
        hypothesis-space hypothesis debit invariance (`14,656 -> 29,312 -> 58,624` active hypotheses
        compensated identically across all 4 flag combinations by `baseBits + mirBit + invBit`).
    09. `vtc_h0_union_bound_pfa`: Verify-Then-Commit (`VTC`) multi-hypothesis, multi-`beta`-look
        `H0` union + Markov false-accept bound (`2^tau * M_{H0}(accept) <= P_{0,tot}`, i.e.
        `P_{H0}(false accept) <= 2^{-tau}` under `E_0[LR] <= 1`), plus the exact `n`-cell discrete
        fair-sign product identity `sum_{mask < 2^n} LR(mask) = 2^n` (`E_0[LR] = 1`).
-/

import CaracalBounds.Defs
import CaracalBounds.Fixtures
import CaracalBounds.D4Orbit
import CaracalBounds.Occlusion

namespace CaracalBounds

/-! ### 1. `+1 / +1` Bit `ALLOW_MIRRORED | ALLOW_INVERTED` Hypothesis Debit Invariance (Theorem 08) -/

theorem vtc_prior_debit_identity (baseHyps baseBits : Nat) (allowMir allowInv : Bool) :
    vtcActiveHypotheses baseHyps allowMir allowInv * 2 ^ baseBits =
      baseHyps * 2 ^ vtcPriorDebitBits baseBits allowMir allowInv := by
  unfold vtcActiveHypotheses vtcPriorDebitBits
  cases allowMir <;> cases allowInv <;>
    simp only [Bool.false_eq_true, ↓reduceIte, Nat.add_zero, Nat.mul_one, Nat.pow_succ] <;>
    ac_rfl

theorem vtc_active_hyps_le_pow_debit (baseHyps baseBits : Nat) (allowMir allowInv : Bool)
    (hBase : baseHyps ≤ 2 ^ baseBits) :
    vtcActiveHypotheses baseHyps allowMir allowInv ≤
      2 ^ vtcPriorDebitBits baseBits allowMir allowInv := by
  unfold vtcActiveHypotheses vtcPriorDebitBits
  cases allowMir <;> cases allowInv <;>
    simp only [Bool.false_eq_true, ↓reduceIte, Nat.add_zero, Nat.mul_one, Nat.pow_succ] <;>
    omega

/-- Theorem 08: Exact `ALLOW_MIRRORED | ALLOW_INVERTED` hypothesis scaling (`14,656 -> 29,312 -> 58,624`)
    and universal `+1 / +1` bit hypothesis-debit invariance across all 4 flag states. -/
theorem vtc_mir_inv_prior_debit_exact :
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
        2 ^ vtcPriorDebitBits baseBits allowMir allowInv) := by
  exact ⟨by decide, by decide, by decide, by decide,
         vtc_prior_debit_identity, vtc_active_hyps_le_pow_debit⟩

/-! ### 2. VTC Multi-Hypothesis Multi-Look `H0` Union Bound & `n`-Cell Fair-Sign `E_0[LR] = 1` (Theorem 09) -/

private theorem sumFinNat_mul_left {n : Nat} (c : Nat) (f : Fin n → Nat) :
    sumFinNat (fun i => c * f i) = c * sumFinNat f := by
  unfold sumFinNat
  suffices ∀ (l : List (Fin n)),
      l.foldl (fun acc i => acc + c * f i) 0 = c * l.foldl (fun acc i => acc + f i) 0 by
    exact this (List.finRange n)
  intro l
  induction l with
  | nil => simp
  | cons x xs ih =>
      simp only [List.foldl_cons, Nat.zero_add]
      rw [foldl_add_nat_init (fun i => c * f i) xs (c * f x),
          foldl_add_nat_init f xs (f x), ih, Nat.mul_add]

private theorem sumFinNat_const {n : Nat} (c : Nat) :
    sumFinNat (fun _ : Fin n => c) = n * c := by
  have h : (fun _ : Fin n => c) = (fun _ : Fin n => c * 1) := by
    funext _; simp
  rw [h, sumFinNat_mul_left, sumFinNat_const_one, Nat.mul_comm]

private theorem sumFinNat_swap {m n : Nat} (f : Fin m → Fin n → Nat) :
    sumFinNat (fun i => sumFinNat (fun j => f i j)) =
      sumFinNat (fun j => sumFinNat (fun i => f i j)) := by
  unfold sumFinNat
  suffices ∀ (lm : List (Fin m)),
      lm.foldl (fun acc i => acc + (List.finRange n).foldl (fun a j => a + f i j) 0) 0 =
        (List.finRange n).foldl (fun a j => a + lm.foldl (fun acc i => acc + f i j) 0) 0 by
    exact this (List.finRange m)
  intro lm
  induction lm with
  | nil =>
      have hz : (List.finRange n).foldl (fun a _ => a + 0) 0 = 0 := by
        have := sumFinNat_const (n := n) 0
        unfold sumFinNat at this
        simpa using this
      simpa using hz.symm
  | cons x xs ih =>
      simp only [List.foldl_cons, Nat.zero_add]
      rw [foldl_add_nat_init (fun i => (List.finRange n).foldl (fun a j => a + f i j) 0) xs _, ih]
      have hSplit :
          (List.finRange n).foldl (fun a j => a + (f x j + xs.foldl (fun acc i => acc + f i j) 0)) 0 =
            (List.finRange n).foldl (fun a j => a + f x j) 0 +
            (List.finRange n).foldl (fun a j => a + xs.foldl (fun acc i => acc + f i j) 0) 0 :=
        foldl_add_nat_split (fun j => f x j) (fun j => xs.foldl (fun acc i => acc + f i j) 0) (List.finRange n)
      rw [← hSplit]
      congr 1
      funext a j
      rw [foldl_add_nat_init (fun i => f i j) xs (f x j)]

private theorem single_le_sumFinNat {n : Nat} (f : Fin n → Nat) (i0 : Fin n) :
    f i0 ≤ sumFinNat f := by
  unfold sumFinNat
  have hNd1 : ([i0] : List (Fin n)).Nodup := by
    rw [List.nodup_cons]; exact ⟨by simp, List.Pairwise.nil⟩
  have hSub := foldl_add_nat_le_of_nodup_subset f hNd1 (List.nodup_finRange n)
    (fun x _ => List.mem_finRange x)
  have hOne : ([i0] : List (Fin n)).foldl (fun acc i => acc + f i) 0 = f i0 := by simp
  omega

theorem vtc_union_markov_core {H L Ω : Nat}
    (p0 : Fin Ω → Nat)
    (lrNum : Fin H → Fin L → Fin Ω → Nat)
    (debitBits tauBits lrDen : Nat)
    (hDenPos : 0 < lrDen)
    (hHCap : H ≤ 2 ^ debitBits)
    (hMart : ∀ (h : Fin H) (ℓ : Fin L),
      sumFinNat (fun ω => p0 ω * lrNum h ℓ ω) ≤ sumFinNat p0 * lrDen) :
    2 ^ tauBits * vtcFalseAcceptMass p0 lrNum debitBits tauBits lrDen ≤ sumFinNat p0 := by
  by_cases hL0 : L = 0
  · subst hL0
    have hZero : vtcFalseAcceptMass p0 lrNum debitBits tauBits lrDen = 0 := by
      unfold vtcFalseAcceptMass vtcAnyAccepts
      have hEq : (fun ω : Fin Ω =>
          if (List.finRange H).any (fun h =>
            (List.finRange 0).any (fun ℓ =>
              decide (2 ^ (debitBits + tauBits) * 0 * lrDen ≤ lrNum h ℓ ω)))
          then p0 ω else 0) = (fun _ => 0) := by
        funext ω
        have hAny0 : ∀ h : Fin H,
            (List.finRange 0).any (fun ℓ =>
              decide (2 ^ (debitBits + tauBits) * 0 * lrDen ≤ lrNum h ℓ ω)) = false :=
          fun _ => rfl
        have hAllFalse :
            (List.finRange H).any (fun _ => false) = false := by
          induction (List.finRange H) with
          | nil => rfl
          | cons _ xs ih => exact ih
        simp [hAllFalse]
      rw [hEq, sumFinNat_const]
      simp
    rw [hZero]
    omega
  · have hLPos : 0 < L := Nat.pos_of_ne_zero hL0
    let T : Nat := 2 ^ (debitBits + tauBits) * L * lrDen
    have hPt : ∀ ω : Fin Ω,
        T * (if vtcAnyAccepts lrNum debitBits tauBits lrDen ω then p0 ω else 0) ≤
          sumFinNat (fun h => sumFinNat (fun ℓ => p0 ω * lrNum h ℓ ω)) := by
      intro ω
      cases hAcc : vtcAnyAccepts lrNum debitBits tauBits lrDen ω
      · simp
      · simp only [↓reduceIte]
        unfold vtcAnyAccepts at hAcc
        rw [List.any_eq_true] at hAcc
        rcases hAcc with ⟨h0, _, hAccL⟩
        rw [List.any_eq_true] at hAccL
        rcases hAccL with ⟨ℓ0, _, hDec⟩
        have hGe : T ≤ lrNum h0 ℓ0 ω := of_decide_eq_true hDec
        calc
          T * p0 ω = p0 ω * T := Nat.mul_comm _ _
          _ ≤ p0 ω * lrNum h0 ℓ0 ω := Nat.mul_le_mul_left (p0 ω) hGe
          _ ≤ sumFinNat (fun ℓ => p0 ω * lrNum h0 ℓ ω) :=
                single_le_sumFinNat (fun ℓ => p0 ω * lrNum h0 ℓ ω) ℓ0
          _ ≤ sumFinNat (fun h => sumFinNat (fun ℓ => p0 ω * lrNum h ℓ ω)) :=
                single_le_sumFinNat (fun h => sumFinNat (fun ℓ => p0 ω * lrNum h ℓ ω)) h0
    have hSumPt := sumFinNat_le _ _ hPt
    rw [sumFinNat_mul_left] at hSumPt
    change T * vtcFalseAcceptMass p0 lrNum debitBits tauBits lrDen ≤ _ at hSumPt
    have hSwap1 :
        sumFinNat (fun ω => sumFinNat (fun h => sumFinNat (fun ℓ => p0 ω * lrNum h ℓ ω))) =
          sumFinNat (fun h => sumFinNat (fun ℓ => sumFinNat (fun ω => p0 ω * lrNum h ℓ ω))) := by
      rw [sumFinNat_swap]
      congr 1
      funext h
      exact sumFinNat_swap (fun ω ℓ => p0 ω * lrNum h ℓ ω)
    rw [hSwap1] at hSumPt
    have hInnerUb : ∀ h : Fin H,
        sumFinNat (fun ℓ => sumFinNat (fun ω => p0 ω * lrNum h ℓ ω)) ≤
          L * (sumFinNat p0 * lrDen) := by
      intro h
      calc
        sumFinNat (fun ℓ => sumFinNat (fun ω => p0 ω * lrNum h ℓ ω))
            ≤ sumFinNat (fun _ : Fin L => sumFinNat p0 * lrDen) :=
              sumFinNat_le _ _ (fun ℓ => hMart h ℓ)
        _ = L * (sumFinNat p0 * lrDen) := sumFinNat_const _
    have hOuterUb :
        sumFinNat (fun h => sumFinNat (fun ℓ => sumFinNat (fun ω => p0 ω * lrNum h ℓ ω))) ≤
          H * (L * (sumFinNat p0 * lrDen)) := by
      calc
        sumFinNat (fun h => sumFinNat (fun ℓ => sumFinNat (fun ω => p0 ω * lrNum h ℓ ω)))
            ≤ sumFinNat (fun _ : Fin H => L * (sumFinNat p0 * lrDen)) :=
              sumFinNat_le _ _ hInnerUb
        _ = H * (L * (sumFinNat p0 * lrDen)) := sumFinNat_const _
    have hChain :
        T * vtcFalseAcceptMass p0 lrNum debitBits tauBits lrDen ≤
          2 ^ debitBits * (L * (sumFinNat p0 * lrDen)) := by
      calc
        T * vtcFalseAcceptMass p0 lrNum debitBits tauBits lrDen
            ≤ H * (L * (sumFinNat p0 * lrDen)) := Nat.le_trans hSumPt hOuterUb
        _ ≤ 2 ^ debitBits * (L * (sumFinNat p0 * lrDen)) := Nat.mul_le_mul_right _ hHCap
    let K : Nat := 2 ^ debitBits * L * lrDen
    have hKPos : 0 < K := by
      have hPowPos : 0 < 2 ^ debitBits := Nat.pow_pos (by decide)
      exact Nat.mul_pos (Nat.mul_pos hPowPos hLPos) hDenPos
    have hLhs :
        T * vtcFalseAcceptMass p0 lrNum debitBits tauBits lrDen =
          K * (2 ^ tauBits * vtcFalseAcceptMass p0 lrNum debitBits tauBits lrDen) := by
      dsimp only [T, K]
      rw [Nat.pow_add]
      ac_rfl
    have hRhs :
        2 ^ debitBits * (L * (sumFinNat p0 * lrDen)) = K * sumFinNat p0 := by
      dsimp only [K]
      ac_rfl
    rw [hLhs, hRhs] at hChain
    exact Nat.le_of_mul_le_mul_left hChain hKPos

private theorem sumFinNat_double_split {m : Nat} (f : Nat → Nat) :
    sumFinNat (fun idx : Fin (2 ^ (m + 1)) => f idx.val) =
      sumFinNat (fun q : Fin (2 ^ m) => f (2 * q.val) + f (2 * q.val + 1)) := by
  let N := 2 ^ m
  have hPow : 2 ^ (m + 1) = 2 * N := by
    dsimp [N]; rw [Nat.pow_succ]; omega
  -- Split `sumFinNat` over `idx < 2^(m+1)` into even (`idx % 2 == 0`) and odd (`idx % 2 == 1`) terms:
  have hEvOdd :
      sumFinNat (fun idx : Fin (2 ^ (m + 1)) => f idx.val) =
        sumFinNat (fun idx : Fin (2 ^ (m + 1)) => if idx.val % 2 == 0 then f idx.val else 0) +
        sumFinNat (fun idx : Fin (2 ^ (m + 1)) => if idx.val % 2 == 1 then f idx.val else 0) := by
    rw [← sumFinNat_add]
    congr 1
    funext idx
    by_cases he : idx.val % 2 = 0
    · have ho : (idx.val % 2 == 1) = false := beq_false_of_ne (by omega)
      have he' : (idx.val % 2 == 0) = true := beq_iff_eq.2 he
      simp [he', ho]
    · have h1 : idx.val % 2 = 1 := by omega
      have ho : (idx.val % 2 == 1) = true := beq_iff_eq.2 h1
      have he' : (idx.val % 2 == 0) = false := beq_false_of_ne (by omega)
      simp [he', ho]
  -- Map `q : Fin N |-> ⟨2 * q, _⟩` onto the even indices and `q : Fin N |-> ⟨2 * q + 1, _⟩` onto the odd indices:
  let toEven (q : Fin N) : Fin (2 ^ (m + 1)) := ⟨2 * q.val, by have := q.isLt; omega⟩
  let toOdd (q : Fin N) : Fin (2 ^ (m + 1)) := ⟨2 * q.val + 1, by have := q.isLt; omega⟩
  have hEvenEq :
      sumFinNat (fun q : Fin N => f (2 * q.val)) =
        sumFinNat (fun idx : Fin (2 ^ (m + 1)) => if idx.val % 2 == 0 then f idx.val else 0) := by
    unfold sumFinNat
    let gEv (idx : Fin (2 ^ (m + 1))) : Nat := if idx.val % 2 == 0 then f idx.val else 0
    have hLhsMap :
        (List.finRange N).foldl (fun acc q => acc + f (2 * q.val)) 0 =
          ((List.finRange N).map toEven).foldl (fun acc idx => acc + gEv idx) 0 := by
      rw [foldl_add_nat_map]
      congr 1
      funext acc q
      dsimp [gEv, toEven]
      have hm0 : 2 * q.val % 2 = 0 := by omega
      simp [hm0]
    rw [hLhsMap]
    have hNdMap : ((List.finRange N).map toEven).Nodup := by
      apply nodup_map_of_inj toEven _ (List.nodup_finRange N)
      intro a b hab
      have hv := congrArg Fin.val hab
      dsimp [toEven] at hv
      exact Fin.ext (by omega)
    apply Nat.le_antisymm
    · exact foldl_add_nat_le_of_nodup_subset gEv hNdMap (List.nodup_finRange _)
        (fun y _ => List.mem_finRange y)
    ·-- Filter `finRange (2^(m+1))` to even indices; zero terms don't change the sum!
      have hFiltEq :
          ∀ (l : List (Fin (2 ^ (m + 1)))),
            l.foldl (fun acc idx => acc + gEv idx) 0 =
              (l.filter (fun idx => idx.val % 2 == 0)).foldl (fun acc idx => acc + gEv idx) 0 := by
        intro l
        induction l with
        | nil => rfl
        | cons x xs ih =>
            simp only [List.foldl_cons, Nat.zero_add, List.filter_cons]
            rw [foldl_add_nat_init gEv xs (gEv x), ih]
            cases hx : (x.val % 2 == 0)
            · dsimp only [gEv]; rw [hx]; simp
            · simp only [↓reduceIte, List.foldl_cons, Nat.zero_add]
              rw [foldl_add_nat_init gEv _ (gEv x)]
      rw [hFiltEq]
      have hFiltNd : ((List.finRange (2 ^ (m + 1))).filter (fun idx => idx.val % 2 == 0)).Nodup := by
        have hSub : ∀ (l : List (Fin (2 ^ (m + 1)))), l.Nodup → (l.filter (fun idx => idx.val % 2 == 0)).Nodup := by
          intro l
          induction l with
          | nil => intro _; exact List.Pairwise.nil
          | cons x xs ih =>
              intro h
              rw [List.nodup_cons] at h
              simp only [List.filter_cons]
              split
              · rw [List.nodup_cons]
                exact ⟨fun hm => h.1 (List.mem_filter.1 hm).1, ih h.2⟩
              · exact ih h.2
        exact hSub _ (List.nodup_finRange _)
      apply foldl_add_nat_le_of_nodup_subset gEv hFiltNd hNdMap
      intro idx hMem
      rw [List.mem_filter] at hMem
      have hMod : idx.val % 2 = 0 := beq_iff_eq.1 hMem.2
      have hLt : idx.val / 2 < N := by have := idx.isLt; omega
      rw [List.mem_map]
      refine ⟨⟨idx.val / 2, hLt⟩, List.mem_finRange _, ?_⟩
      apply Fin.ext
      dsimp [toEven]
      omega
  have hOddEq :
      sumFinNat (fun q : Fin N => f (2 * q.val + 1)) =
        sumFinNat (fun idx : Fin (2 ^ (m + 1)) => if idx.val % 2 == 1 then f idx.val else 0) := by
    unfold sumFinNat
    let gOd (idx : Fin (2 ^ (m + 1))) : Nat := if idx.val % 2 == 1 then f idx.val else 0
    have hLhsMap :
        (List.finRange N).foldl (fun acc q => acc + f (2 * q.val + 1)) 0 =
          ((List.finRange N).map toOdd).foldl (fun acc idx => acc + gOd idx) 0 := by
      rw [foldl_add_nat_map]
      congr 1
      funext acc q
      dsimp [gOd, toOdd]
      have hm1 : (2 * q.val + 1) % 2 = 1 := by omega
      simp [hm1]
    rw [hLhsMap]
    have hNdMap : ((List.finRange N).map toOdd).Nodup := by
      apply nodup_map_of_inj toOdd _ (List.nodup_finRange N)
      intro a b hab
      have hv := congrArg Fin.val hab
      dsimp [toOdd] at hv
      exact Fin.ext (by omega)
    apply Nat.le_antisymm
    · exact foldl_add_nat_le_of_nodup_subset gOd hNdMap (List.nodup_finRange _)
        (fun y _ => List.mem_finRange y)
    · have hFiltEq :
          ∀ (l : List (Fin (2 ^ (m + 1)))),
            l.foldl (fun acc idx => acc + gOd idx) 0 =
              (l.filter (fun idx => idx.val % 2 == 1)).foldl (fun acc idx => acc + gOd idx) 0 := by
        intro l
        induction l with
        | nil => rfl
        | cons x xs ih =>
            simp only [List.foldl_cons, Nat.zero_add, List.filter_cons]
            rw [foldl_add_nat_init gOd xs (gOd x), ih]
            cases hx : (x.val % 2 == 1)
            · dsimp only [gOd]; rw [hx]; simp
            · simp only [↓reduceIte, List.foldl_cons, Nat.zero_add]
              rw [foldl_add_nat_init gOd _ (gOd x)]
      rw [hFiltEq]
      have hFiltNd : ((List.finRange (2 ^ (m + 1))).filter (fun idx => idx.val % 2 == 1)).Nodup := by
        have hSub : ∀ (l : List (Fin (2 ^ (m + 1)))), l.Nodup → (l.filter (fun idx => idx.val % 2 == 1)).Nodup := by
          intro l
          induction l with
          | nil => intro _; exact List.Pairwise.nil
          | cons x xs ih =>
              intro h
              rw [List.nodup_cons] at h
              simp only [List.filter_cons]
              split
              · rw [List.nodup_cons]
                exact ⟨fun hm => h.1 (List.mem_filter.1 hm).1, ih h.2⟩
              · exact ih h.2
        exact hSub _ (List.nodup_finRange _)
      apply foldl_add_nat_le_of_nodup_subset gOd hFiltNd hNdMap
      intro idx hMem
      rw [List.mem_filter] at hMem
      have hMod : idx.val % 2 = 1 := beq_iff_eq.1 hMem.2
      have hLt : idx.val / 2 < N := by have := idx.isLt; omega
      rw [List.mem_map]
      refine ⟨⟨idx.val / 2, hLt⟩, List.mem_finRange _, ?_⟩
      apply Fin.ext
      dsimp [toOdd]
      omega
  rw [hEvOdd, ← hEvenEq, ← hOddEq, ← sumFinNat_add]

theorem fairSignWord_expectation_one :
    ∀ (cells : List (Nat × Nat × Bool)),
      sumFinNat (fun mask : Fin (2 ^ cells.length) => fairSignWordLrNum cells mask.val) =
        2 ^ cells.length * fairSignWordLrDen cells
  | [] => by
      simp [fairSignWordLrNum, fairSignWordLrDen, sumFinNat]
  | (pDis, qAgr, tmpl) :: rest => by
      simp only [List.length_cons, fairSignWordLrDen]
      rw [sumFinNat_double_split]
      have hPair :
          (fun q : Fin (2 ^ rest.length) =>
            fairSignWordLrNum ((pDis, qAgr, tmpl) :: rest) (2 * q.val) +
            fairSignWordLrNum ((pDis, qAgr, tmpl) :: rest) (2 * q.val + 1)) =
          (fun q : Fin (2 ^ rest.length) =>
            (2 * (pDis + qAgr)) * fairSignWordLrNum rest q.val) := by
        funext q
        simp only [fairSignWordLrNum]
        have h0m : (2 * q.val % 2 == 1) = false := by
          cases h : (2 * q.val % 2 == 1)
          · rfl
          · have := beq_iff_eq.1 h; omega
        have h1m : ((2 * q.val + 1) % 2 == 1) = true := by
          rw [beq_iff_eq]; omega
        have h0d : 2 * q.val / 2 = q.val := by omega
        have h1d : (2 * q.val + 1) / 2 = q.val := by omega
        rw [h0m, h1m, h0d, h1d]
        unfold fairSignCellLrNum
        cases tmpl <;> simp [Nat.add_mul, Nat.mul_add] <;> omega
      rw [hPair, sumFinNat_mul_left, fairSignWord_expectation_one rest, Nat.pow_succ]
      ac_rfl

/-- Theorem 09: VTC multi-hypothesis, multi-`beta`-look `H0` union + Markov false-accept bound
    (`2^tau * M_{H0}(accept) <= P_{0,tot}` across all `(allowMir, allowInv)` flags whenever
    `H <= vtcActiveHypotheses baseHyps allowMir allowInv`, `baseHyps <= 2^baseBits`, and `E_0[LR] <= 1`),
    together with the exact `n`-cell discrete fair-sign `E_0[LR] = 1` product identity. -/
theorem vtc_h0_union_bound_pfa :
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
        2 ^ cells.length * fairSignWordLrDen cells) := by
  refine ⟨?_, fairSignWord_expectation_one⟩
  intro baseHyps baseBits H L Ω allowMir allowInv p0 lrNum tauBits lrDen hDen hBase hH hMart
  have hCap := Nat.le_trans hH (vtc_active_hyps_le_pow_debit baseHyps baseBits allowMir allowInv hBase)
  exact vtc_union_markov_core p0 lrNum
    (vtcPriorDebitBits baseBits allowMir allowInv) tauBits lrDen hDen hCap hMart

end CaracalBounds
