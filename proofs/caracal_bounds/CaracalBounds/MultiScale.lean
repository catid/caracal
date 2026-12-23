/-
  CaracalBounds/MultiScale.lean
  Pillar E (Theorems 10..12):
    10. `ms_prefix_2d_no_row_wrap`: Multi-scale `M1`/`M3` strict 2D lattice bounds check
        (`0 <= x + dx < n ∧ 0 <= y + dy < n`) guarantees exact 2D-to-1D coordinate recovery without
        row wrap, dominates unwrapped 1D prefix matching (`msPrefixMatches2D <= msPrefixMatches1D`),
        and strictly prevents the `M1` mid-band (`n = 22, x0 = 19, y0 = 4, dx = 3`) row-wrap false match.
    11. `ms_walsh_pip_identity_and_pmax`: `q`-ary (`q = 4` for `CARACAL_M1`, `q = 8` for `CARACAL_M3`)
        boolean-cube Walsh pip inversion identity `\sum_{j < q} (-1)^{popcount((pip ^ bias) & j)} v_j = q * p[pip]`
        and universal raw upper-bound dominance `msJointExactScore <= q * msUbRawSum`.
    12. `ms_rem_ub_suffix_pruning_exact`: Exact additive suffix upper-bound (`rem_ub`) envelope &
        monotone step tightening, zero-slack floor-division threshold equivalence
        (`q * ubRaw <= thresh <-> ubRaw <= thresh / q`, matching C++ truncating division for `0 <= thresh`),
        and 100% lossless branch-and-bound candidate pruning.
-/

import CaracalBounds.Defs
import CaracalBounds.Fixtures
import CaracalBounds.D4Orbit
import CaracalBounds.Occlusion

namespace CaracalBounds

/-! ### 1. Multi-Scale `M1`/`M3` 2D Prefix Filter & Row-Wrap Prevention (Theorem 10) -/

theorem msInBounds2D_implies_1D_and_coords (n : Nat) (x y dx dy : Int)
    (h2D : msInBounds2D n x y dx dy = true) :
    msInBounds1D n x y dx dy = true ∧
    let idx := ((x + dx) + Int.ofNat n * (y + dy)).toNat
    idx < n * n ∧
    idx % n = (x + dx).toNat ∧
    idx / n = (y + dy).toNat := by
  unfold msInBounds2D at h2D
  have hB : 0 ≤ x + dx ∧ x + dx < Int.ofNat n ∧ 0 ≤ y + dy ∧ y + dy < Int.ofNat n :=
    of_decide_eq_true h2D
  simp only [Int.ofNat_eq_natCast] at hB
  let a : Nat := (x + dx).toNat
  let b : Nat := (y + dy).toNat
  have haEq : x + dx = (a : Int) := by dsimp [a]; omega
  have hbEq : y + dy = (b : Int) := by dsimp [b]; omega
  have haLt : a < n := by dsimp [a]; omega
  have hbLt : b < n := by dsimp [b]; omega
  have hnPos : 0 < n := by omega
  have hIdxNat : a + n * b < n * n := by
    have hb1 : b + 1 ≤ n := by omega
    calc
      a + n * b < n + n * b := by omega
      _ = n * (b + 1) := by rw [Nat.mul_add, Nat.mul_one, Nat.add_comm]
      _ ≤ n * n := Nat.mul_le_mul_left n hb1
  have hIdxEq : ((x + dx) + Int.ofNat n * (y + dy)).toNat = a + n * b := by
    rw [haEq, hbEq]
    simp only [Int.ofNat_eq_natCast]
    have hCast : ((a : Int) + (n : Int) * (b : Int)) = ((a + n * b : Nat) : Int) := by
      simp [Int.natCast_add, Int.natCast_mul]
    rw [hCast]
    exact Int.toNat_natCast (a + n * b)
  have h1D : msInBounds1D n x y dx dy = true := by
    unfold msInBounds1D
    apply decide_eq_true
    have hLin : (x + Int.ofNat n * y) + (dx + Int.ofNat n * dy) =
        (x + dx) + Int.ofNat n * (y + dy) := by
      simp only [Int.mul_add]
      omega
    rw [hLin, haEq, hbEq]
    simp only [Int.ofNat_eq_natCast]
    have hCast : ((a : Int) + (n : Int) * (b : Int)) = ((a + n * b : Nat) : Int) := by
      simp [Int.natCast_add, Int.natCast_mul]
    have hNN : ((n * n : Nat) : Int) = (n : Int) * (n : Int) := by simp [Int.natCast_mul]
    rw [hCast]
    omega
  refine ⟨h1D, ?_⟩
  dsimp only
  rw [hIdxEq]
  refine ⟨hIdxNat, ?_, ?_⟩
  · rw [Nat.add_mul_mod_self_left]
    exact Nat.mod_eq_of_lt haLt
  · rw [Nat.add_mul_div_left _ _ hnPos, Nat.div_eq_of_lt haLt, Nat.zero_add]

private theorem msPrefixMatches_fold_le {q : Nat} (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int) :
    ∀ (l : List (MsCellObs q)) (a2 a1 : Nat),
      a2 ≤ a1 →
      l.foldl
        (fun acc r =>
          if msInBounds2D n x y r.dx r.dy then
            let idx := ((x + r.dx) + Int.ofNat n * (y + r.dy)).toNat
            acc + (if syncGrid idx == r.hardSync then 1 else 0)
          else acc) a2 ≤
      l.foldl
        (fun acc r =>
          if msInBounds1D n x y r.dx r.dy then
            let idx := ((x + Int.ofNat n * y) + (r.dx + Int.ofNat n * r.dy)).toNat
            acc + (if syncGrid idx == r.hardSync then 1 else 0)
          else acc) a1
  | [], _, _, hLe => hLe
  | r :: rest, a2, a1, hLe => by
      simp only [List.foldl_cons]
      apply msPrefixMatches_fold_le n syncGrid x y rest
      cases h2 : msInBounds2D n x y r.dx r.dy
      · simp only [Bool.false_eq_true, ↓reduceIte]
        cases msInBounds1D n x y r.dx r.dy <;> simp <;> omega
      · have h1 := (msInBounds2D_implies_1D_and_coords n x y r.dx r.dy h2).1
        have hLin : (x + Int.ofNat n * y) + (r.dx + Int.ofNat n * r.dy) =
            (x + r.dx) + Int.ofNat n * (y + r.dy) := by
          simp only [Int.mul_add]
          omega
        simp only [h1, ↓reduceIte, hLin]
        split <;> omega

private def m1WrapSampleCell (dx : Int) : MsCellObs 4 :=
  { dx := dx
    dy := 0
    hardSync := ⟨5, by decide⟩
    syncScore := fun _ => 0
    pipScore := fun _ => 0 }

private def m1WrapSampleGrid (idx : Nat) : Fin 8 :=
  if idx == 107 || idx == 108 || idx == 110 || idx == 111 || idx == 112 then
    ⟨5, by decide⟩
  else
    ⟨0, by decide⟩

/-- Theorem 10: Strict 2D lattice bounds check prevents 1D row-wrap false prefix matches,
    recovers unique `(x + dx, y + dy)` coordinates, dominates `msPrefixMatches1D`, and separates
    true 2D matches (`2 < 3`) from row-wrapped 1D matches (`5 >= 3`) on the `M1` mid-band `n = 22` grid. -/
theorem ms_prefix_2d_no_row_wrap :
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
      msPrefixMatches1D 22 syncGrid 19 4 pref = 5) := by
  refine ⟨?_, ?_, by decide, by decide, ?_⟩
  · intro n x y dx dy h2D
    have h := msInBounds2D_implies_1D_and_coords n x y dx dy h2D
    exact ⟨h.1, h.2.1, h.2.2.1, h.2.2.2⟩
  · intro q n syncGrid x y pref
    exact msPrefixMatches_fold_le n syncGrid x y pref 0 0 (Nat.le_refl 0)
  · let pref : List (MsCellObs 4) :=
      [m1WrapSampleCell 0, m1WrapSampleCell 1, m1WrapSampleCell 3,
       m1WrapSampleCell 4, m1WrapSampleCell 5]
    exact ⟨m1WrapSampleGrid, pref, rfl, by decide, by decide⟩

/-! ### 2. `q`-ary Boolean-Cube Walsh Pip Reconstruction & `pmax` Upper Bound (Theorem 11) -/

private theorem foldl_add_int_split {α : Type} (f g : α → Int) :
    ∀ (l : List α),
      l.foldl (fun acc x => acc + (f x + g x)) 0 =
        l.foldl (fun acc x => acc + f x) 0 + l.foldl (fun acc x => acc + g x) 0
  | [] => rfl
  | x :: xs => by
      simp only [List.foldl_cons, Int.zero_add]
      rw [foldl_add_int_init (fun y => f y + g y) xs (f x + g x),
          foldl_add_int_init f xs (f x),
          foldl_add_int_init g xs (g x),
          foldl_add_int_split f g xs]
      omega

private theorem sumFinInt_mul_left {n : Nat} (c : Int) (f : Fin n → Int) :
    sumFinInt (fun i => c * f i) = c * sumFinInt f := by
  unfold sumFinInt
  suffices ∀ (l : List (Fin n)),
      l.foldl (fun acc i => acc + c * f i) 0 = c * l.foldl (fun acc i => acc + f i) 0 by
    exact this (List.finRange n)
  intro l
  induction l with
  | nil => simp
  | cons x xs ih =>
      simp only [List.foldl_cons, Int.zero_add]
      rw [foldl_add_int_init (fun i => c * f i) xs (c * f x),
          foldl_add_int_init f xs (f x), ih, Int.mul_add]

private theorem sumFinInt_mul_right {n : Nat} (f : Fin n → Int) (c : Int) :
    sumFinInt (fun i => f i * c) = sumFinInt f * c := by
  have h : (fun i : Fin n => f i * c) = (fun i : Fin n => c * f i) := by
    funext i; exact Int.mul_comm _ _
  rw [h, sumFinInt_mul_left, Int.mul_comm]

private theorem sumFinInt_zero (n : Nat) :
    sumFinInt (fun _ : Fin n => (0 : Int)) = 0 := by
  unfold sumFinInt
  induction (List.finRange n) with
  | nil => rfl
  | cons _ xs ih =>
      simp only [List.foldl_cons]
      rw [Int.add_zero]
      exact ih

private theorem sumFinInt_swap {m n : Nat} (f : Fin m → Fin n → Int) :
    sumFinInt (fun i => sumFinInt (fun j => f i j)) =
      sumFinInt (fun j => sumFinInt (fun i => f i j)) := by
  unfold sumFinInt
  suffices ∀ (lm : List (Fin m)),
      lm.foldl (fun acc i => acc + (List.finRange n).foldl (fun a j => a + f i j) 0) 0 =
        (List.finRange n).foldl (fun a j => a + lm.foldl (fun acc i => acc + f i j) 0) 0 by
    exact this (List.finRange m)
  intro lm
  induction lm with
  | nil =>
      have hz := sumFinInt_zero n
      unfold sumFinInt at hz
      exact hz.symm
  | cons x xs ih =>
      simp only [List.foldl_cons, Int.zero_add]
      rw [foldl_add_int_init (fun i => (List.finRange n).foldl (fun a j => a + f i j) 0) xs _, ih]
      have hSplit := foldl_add_int_split (fun j => f x j)
        (fun j => xs.foldl (fun acc i => acc + f i j) 0) (List.finRange n)
      rw [← hSplit]
      congr 1
      funext a j
      rw [foldl_add_int_init (fun i => f i j) xs (f x j)]

private theorem sumFinInt_point_delta {q : Nat} (pip : Fin q) (c : Int) (pScore : Fin q → Int) :
    sumFinInt (fun l : Fin q => (if l == pip then c else 0) * pScore l) = c * pScore pip := by
  unfold sumFinInt
  suffices ∀ (ls : List (Fin q)), ls.Nodup →
      ls.foldl (fun acc l => acc + (if l == pip then c else 0) * pScore l) 0 =
        if pip ∈ ls then c * pScore pip else 0 by
    have h := this (List.finRange q) (List.nodup_finRange q)
    have hMem : pip ∈ List.finRange q := List.mem_finRange pip
    simpa [hMem] using h
  intro ls
  induction ls with
  | nil => intro _; simp
  | cons l rest ih =>
      intro hNd
      rw [List.nodup_cons] at hNd
      simp only [List.foldl_cons, Int.zero_add]
      rw [foldl_add_int_init (fun x => (if x == pip then c else 0) * pScore x) rest _,
          ih hNd.2]
      by_cases hEq : l = pip
      · subst hEq
        have h1 : l ∈ l :: rest := List.mem_cons_self
        simp [hNd.1, h1]
      · have hbeq : (l == pip) = false := beq_false_of_ne hEq
        have hpeq : pip ≠ l := fun h => hEq h.symm
        have hNotMem : (pip ∈ l :: rest) ↔ (pip ∈ rest) := by simp [List.mem_cons, hpeq]
        rw [hbeq]
        by_cases hMem : pip ∈ rest <;> simp [hNotMem, hMem]

set_option maxRecDepth 4096 in
private theorem walshOrtho4 :
    ∀ (bias pip l : Fin 4),
      sumFinInt (fun j : Fin 4 =>
        walshSign (pip.val ^^^ bias.val) j.val * walshSign (l.val ^^^ bias.val) j.val) =
      if l == pip then 4 else 0 := by
  decide

set_option maxRecDepth 4096 in
private theorem walshOrtho8 (bias : Fin 8) :
    ∀ (pip l : Fin 8),
      sumFinInt (fun j : Fin 8 =>
        walshSign (pip.val ^^^ bias.val) j.val * walshSign (l.val ^^^ bias.val) j.val) =
      if l == pip then 8 else 0 := by
  rcases bias with ⟨bv, hbv⟩
  match bv with
  | 0 => decide +revert
  | 1 => decide +revert
  | 2 => decide +revert
  | 3 => decide +revert
  | 4 => decide +revert
  | 5 => decide +revert
  | 6 => decide +revert
  | 7 => decide +revert
  | _ + 8 => omega

private theorem walsh_pip_inversion_of_ortho {q : Nat}
    (hOrtho : ∀ (bias pip l : Fin q),
      sumFinInt (fun j : Fin q =>
        walshSign (pip.val ^^^ bias.val) j.val * walshSign (l.val ^^^ bias.val) j.val) =
      if l == pip then Int.ofNat q else 0)
    (bias pip : Fin q) (pScore : Fin q → Int) :
    sumFinInt (fun j : Fin q =>
      walshSign (pip.val ^^^ bias.val) j.val * msCellWalshCoeff bias pScore j) =
      Int.ofNat q * pScore pip := by
  have hStep :
      (fun j : Fin q => walshSign (pip.val ^^^ bias.val) j.val * msCellWalshCoeff bias pScore j) =
        (fun j : Fin q => sumFinInt (fun l : Fin q =>
          (walshSign (pip.val ^^^ bias.val) j.val * walshSign (l.val ^^^ bias.val) j.val) * pScore l)) := by
    funext j
    unfold msCellWalshCoeff
    rw [← sumFinInt_mul_left]
    congr 1
    funext l
    exact (Int.mul_assoc _ _ _).symm
  rw [hStep, sumFinInt_swap]
  have hInner :
      (fun l : Fin q => sumFinInt (fun j : Fin q =>
        (walshSign (pip.val ^^^ bias.val) j.val * walshSign (l.val ^^^ bias.val) j.val) * pScore l)) =
      (fun l : Fin q => (if l == pip then Int.ofNat q else 0) * pScore l) := by
    funext l
    rw [sumFinInt_mul_right, hOrtho bias pip l]
  rw [hInner]
  exact sumFinInt_point_delta pip (Int.ofNat q) pScore

theorem le_msPipMax {q : Nat} (hq : 1 ≤ q) (pScore : Fin q → Int) (l : Fin q) :
    pScore l ≤ msPipMax hq pScore := by
  unfold msPipMax
  suffices ∀ (ls : List (Fin q)) (init : Int),
      init ≤ ls.foldl (fun acc x => max acc (pScore x)) init ∧
      (l ∈ ls → pScore l ≤ ls.foldl (fun acc x => max acc (pScore x)) init) by
    exact (this (List.finRange q) (pScore ⟨0, hq⟩)).2 (List.mem_finRange l)
  intro ls
  induction ls with
  | nil =>
      intro init
      exact ⟨Int.le_refl init, fun h => nomatch h⟩
  | cons x xs ih =>
      intro init
      simp only [List.foldl_cons]
      have ih' := ih (max init (pScore x))
      refine ⟨by have := ih'.1; omega, ?_⟩
      intro hMem
      simp only [List.mem_cons] at hMem
      rcases hMem with rfl | hRest
      · have := ih'.1; omega
      · exact ih'.2 hRest

private theorem msJointExactScore_loop_le_ub {q : Nat} (hq : 1 ≤ q)
    (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int) (pipChoice : Nat → Fin q) :
    ∀ (rest : List (MsCellObs q)) (idx : Nat) (acc : Int),
      msJointExactScore.loop n syncGrid x y pipChoice rest idx acc ≤
        acc + Int.ofNat q * rest.foldl (fun a r => a + msCellUbRawContrib hq n syncGrid x y r) 0
  | [], _, acc => by
      simp [msJointExactScore.loop]
  | r :: tail, idx, acc => by
      simp only [msJointExactScore.loop, List.foldl_cons, Int.zero_add]
      let term : Int :=
        if msInBounds2D n x y r.dx r.dy then
          Int.ofNat q * (r.syncScore (syncGrid ((x + r.dx + Int.ofNat n * (y + r.dy)).toNat)) +
            r.pipScore (pipChoice idx))
        else Int.ofNat q * (-10)
      have ih := msJointExactScore_loop_le_ub hq n syncGrid x y pipChoice tail (idx + 1) (acc + term)
      have hTerm : term ≤ Int.ofNat q * msCellUbRawContrib hq n syncGrid x y r := by
        dsimp only [term]
        unfold msCellUbRawContrib
        cases msInBounds2D n x y r.dx r.dy
        · simp
        · simp only [↓reduceIte]
          have hPip := le_msPipMax hq r.pipScore (pipChoice idx)
          have hQNonneg : (0 : Int) ≤ Int.ofNat q := by
            simp only [Int.ofNat_eq_natCast]; exact Int.natCast_nonneg q
          exact Int.mul_le_mul_of_nonneg_left (by omega) hQNonneg
      have hRhs :
          Int.ofNat q * tail.foldl (fun a c => a + msCellUbRawContrib hq n syncGrid x y c)
              (msCellUbRawContrib hq n syncGrid x y r) =
            Int.ofNat q * msCellUbRawContrib hq n syncGrid x y r +
            Int.ofNat q * tail.foldl (fun a c => a + msCellUbRawContrib hq n syncGrid x y c) 0 := by
        rw [foldl_add_int_init (msCellUbRawContrib hq n syncGrid x y) tail _, Int.mul_add]
      change msJointExactScore.loop n syncGrid x y pipChoice tail (idx + 1) (acc + term) ≤ _
      rw [hRhs]
      omega

theorem msJointExactScore_le_ubRawSum {q : Nat} (hq : 1 ≤ q)
    (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (cells : List (MsCellObs q)) (pipChoice : Nat → Fin q) :
    msJointExactScore n syncGrid x y cells pipChoice ≤
      Int.ofNat q * msUbRawSum hq n syncGrid x y cells := by
  unfold msJointExactScore msUbRawSum
  have h := msJointExactScore_loop_le_ub hq n syncGrid x y pipChoice cells 0 0
  omega

/-- Theorem 11: Exact `q`-ary (`q = 4` `M1` and `q = 8` `M3`) boolean-cube Walsh pip inversion
    identity and universal `msPipMax` / `msUbRawSum` joint-score upper bound. -/
theorem ms_walsh_pip_identity_and_pmax :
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
        Int.ofNat q * msUbRawSum hq n syncGrid x y cells) := by
  refine ⟨?_, ?_, @le_msPipMax, @msJointExactScore_le_ubRawSum⟩
  · intro bias pip pScore
    exact walsh_pip_inversion_of_ortho walshOrtho4 bias pip pScore
  · intro bias pip pScore
    exact walsh_pip_inversion_of_ortho (fun b p l => walshOrtho8 b p l) bias pip pScore

/-! ### 3. Exact `rem_ub` Suffix Upper-Bound Envelope & Zero-Slack Pruning (Theorem 12) -/

theorem msUbRawSum_append {q : Nat} (hq : 1 ≤ q)
    (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (pref suff : List (MsCellObs q)) :
    msUbRawSum hq n syncGrid x y (pref ++ suff) =
      msUbRawSum hq n syncGrid x y pref + msUbRawSum hq n syncGrid x y suff := by
  unfold msUbRawSum
  rw [List.foldl_append,
      foldl_add_int_init (msCellUbRawContrib hq n syncGrid x y) suff _]

theorem msCellUbRawContrib_le_remTerm {q : Nat} (hq : 1 ≤ q)
    (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (smaxFn : MsCellObs q → Int) (r : MsCellObs q)
    (hSync : ∀ s : Fin 8, r.syncScore s ≤ smaxFn r)
    (hOob : -10 ≤ smaxFn r + msPipMax hq r.pipScore) :
    msCellUbRawContrib hq n syncGrid x y r ≤ smaxFn r + msPipMax hq r.pipScore := by
  unfold msCellUbRawContrib
  cases msInBounds2D n x y r.dx r.dy
  · simp only [Bool.false_eq_true, ↓reduceIte]; exact hOob
  · simp only [↓reduceIte]
    have := hSync (syncGrid ((x + r.dx + Int.ofNat n * (y + r.dy)).toNat))
    omega

theorem msUbRawSum_le_remUbSuffix {q : Nat} (hq : 1 ≤ q)
    (n : Nat) (syncGrid : Nat → Fin 8) (x y : Int)
    (smaxFn : MsCellObs q → Int) :
    ∀ (suff : List (MsCellObs q)),
      (∀ r ∈ suff, (∀ s : Fin 8, r.syncScore s ≤ smaxFn r) ∧
        -10 ≤ smaxFn r + msPipMax hq r.pipScore) →
      msUbRawSum hq n syncGrid x y suff ≤ msRemUbSuffix hq smaxFn suff
  | [], _ => Int.le_refl 0
  | r :: rest, hAll => by
      have hr := hAll r List.mem_cons_self
      have hHead := msCellUbRawContrib_le_remTerm hq n syncGrid x y smaxFn r hr.1 hr.2
      have ih := msUbRawSum_le_remUbSuffix hq n syncGrid x y smaxFn rest
        (fun c hc => hAll c (List.mem_cons.2 (Or.inr hc)))
      unfold msUbRawSum at ih ⊢
      simp only [List.foldl_cons, Int.zero_add, msRemUbSuffix]
      rw [foldl_add_int_init (msCellUbRawContrib hq n syncGrid x y) rest _]
      omega

theorem mul_le_iff_le_ediv_pos (q : Nat) (hqPos : 0 < q) (ubRaw thresh : Int) :
    Int.ofNat q * ubRaw ≤ thresh ↔ ubRaw ≤ thresh / Int.ofNat q := by
  have hqIntPos : (0 : Int) < Int.ofNat q := by
    simp only [Int.ofNat_eq_natCast]; omega
  have hModNonneg : 0 ≤ thresh % Int.ofNat q := Int.emod_nonneg thresh (by omega)
  have hModLt : thresh % Int.ofNat q < Int.ofNat q := Int.emod_lt_of_pos thresh hqIntPos
  have hDivAlg : Int.ofNat q * (thresh / Int.ofNat q) + thresh % Int.ofNat q = thresh :=
    Int.mul_ediv_add_emod thresh (Int.ofNat q)
  constructor
  · intro hLe
    -- Suppose `thresh / q < ubRaw`, i.e., `thresh / q + 1 <= ubRaw`:
    by_cases hGt : ubRaw ≤ thresh / Int.ofNat q
    · exact hGt
    · exfalso
      have h1 : thresh / Int.ofNat q + 1 ≤ ubRaw := by omega
      have h2 : Int.ofNat q * (thresh / Int.ofNat q + 1) ≤ Int.ofNat q * ubRaw :=
        Int.mul_le_mul_of_nonneg_left h1 (by omega)
      rw [Int.mul_add, Int.mul_one] at h2
      omega
  · intro hLe
    have h2 : Int.ofNat q * ubRaw ≤ Int.ofNat q * (thresh / Int.ofNat q) :=
      Int.mul_le_mul_of_nonneg_left hLe (by omega)
    omega

theorem tdiv_eq_ediv_of_nonneg (q : Nat) (thresh : Int) (hNonneg : 0 ≤ thresh) :
    thresh.tdiv (Int.ofNat q) = thresh / Int.ofNat q := by
  have hTN : thresh = Int.ofNat thresh.toNat := by
    simp only [Int.ofNat_eq_natCast]; omega
  rw [hTN]
  rfl

/-- Theorem 12: Exact `rem_ub` suffix upper-bound envelope, monotone checkpoint tightening,
    zero-slack floor-division threshold equivalence (`q * ubRaw <= thresh <-> ubRaw <= thresh / q`,
    agreeing with C++ truncating `tdiv` for `0 <= thresh`), and lossless branch-and-bound pruning. -/
theorem ms_rem_ub_suffix_pruning_exact :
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
        msJointExactScore n syncGrid x y (pref ++ suff) pipChoice ≤ thresh) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro q hq n syncGrid x y smaxFn pref suff hSuff
    rw [msUbRawSum_append]
    have := msUbRawSum_le_remUbSuffix hq n syncGrid x y smaxFn suff hSuff
    omega
  · intro q hq n syncGrid x y smaxFn pref r rest hSync hOob
    rw [msUbRawSum_append]
    have h1 : msUbRawSum hq n syncGrid x y [r] = msCellUbRawContrib hq n syncGrid x y r := by
      simp [msUbRawSum]
    rw [h1]
    have hLe := msCellUbRawContrib_le_remTerm hq n syncGrid x y smaxFn r hSync hOob
    simp only [msRemUbSuffix]
    omega
  · intro q ubRaw thresh hqPos
    exact ⟨mul_le_iff_le_ediv_pos q hqPos ubRaw thresh, tdiv_eq_ediv_of_nonneg q thresh⟩
  · intro q hq n syncGrid x y smaxFn pref suff thresh hSuff hPrune pipChoice
    have hUb1 := msJointExactScore_le_ubRawSum hq n syncGrid x y (pref ++ suff) pipChoice
    have hUb2 : msUbRawSum hq n syncGrid x y (pref ++ suff) ≤
        msUbRawSum hq n syncGrid x y pref + msRemUbSuffix hq smaxFn suff := by
      rw [msUbRawSum_append]
      have := msUbRawSum_le_remUbSuffix hq n syncGrid x y smaxFn suff hSuff
      omega
    have hUb3 : msUbRawSum hq n syncGrid x y (pref ++ suff) ≤ thresh / Int.ofNat q := by omega
    have hUb4 := (mul_le_iff_le_ediv_pos q (by omega) _ thresh).2 hUb3
    omega

end CaracalBounds
