/-
  CaracalBounds/D4Orbit.lean
  Pillar A (Theorems 01..02):
    01. `d4_grid_action_group`: `D4 × {±1}` 16-state discrete square & 64-bit board group action
        (`rot^4 = id`, `mir^2 = id`, `mir ∘ rot ∘ mir = rot^3`, two-sided `d4Inverse` on `Fin n × Fin n`,
        `BitVec 64` Hamming-distance isometry, and `D4 × {±1}` closure of `[64, 16]` parent code `E`).
    02. `d4_tiebreak_deterministic`: Strict total order of `d4Prefers` on distinct `(cid, cst)` candidates,
        permutation-invariant unique ML winner & exact runner-up `nextScore` of `d4Top2Run`, and widened
        `int16 -> Int` negation safety (`INT16_MIN = -32768 -> +32768` without overflow, `val = 0 -> cinv = 0`).
-/

import CaracalBounds.Defs
import CaracalBounds.Fixtures

namespace CaracalBounds

/-! ### 1. Reusable `bitVecOfFn` & `Nodup` Finite-Sum Helpers -/

theorem getLsbD_bitVecOfFnAux (w : Nat) (f : Fin w → Bool) :
    ∀ (k : Nat) (hk : k ≤ w) (i : Nat),
      (bitVecOfFnAux w f k hk).getLsbD i =
        if hlt : i < k then f ⟨i, Nat.lt_of_lt_of_le hlt hk⟩ else false
  | 0, _, i => by
      simp [bitVecOfFnAux]
  | k + 1, hk, i => by
      simp only [bitVecOfFnAux]
      have ih := getLsbD_bitVecOfFnAux w f k (Nat.le_of_lt hk) i
      have hShift : ((1#w <<< k).getLsbD i) = decide (i = k) := by
        rw [BitVec.getLsbD_shiftLeft, BitVec.getLsbD_one]
        by_cases hik : i = k
        · subst hik
          have hw : 0 < w := by omega
          have hltw : i < w := hk
          have hnot : ¬(i < i) := Nat.lt_irrefl i
          simp [hw, hltw, hnot]
        · by_cases hilt : i < k
          · simp [hilt, hik]
          · have hsub : i - k ≠ 0 := by omega
            simp [hik, hsub]
      cases hfk : f ⟨k, hk⟩
      · simp only [Bool.false_eq_true, ↓reduceIte, ih]
        by_cases hik : i = k
        · subst hik
          have hnot : ¬(i < i) := Nat.lt_irrefl i
          have hsucc : i < i + 1 := Nat.lt_succ_self i
          simp [hnot, hsucc, hfk]
        · by_cases hilt : i < k + 1
          · have hiklt : i < k := by omega
            simp [hilt, hiklt]
          · have hnlt : ¬(i < k) := by omega
            simp [hilt, hnlt]
      · simp only [↓reduceIte, BitVec.getLsbD_or, ih, hShift]
        by_cases hik : i = k
        · subst hik
          have hnot : ¬(i < i) := Nat.lt_irrefl i
          have hsucc : i < i + 1 := Nat.lt_succ_self i
          simp [hnot, hsucc, hfk]
        · by_cases hilt : i < k + 1
          · have hiklt : i < k := by omega
            simp [hilt, hiklt, hik]
          · have hnlt : ¬(i < k) := by omega
            simp [hilt, hnlt, hik]

theorem getLsbD_bitVecOfFn (w : Nat) (f : Fin w → Bool) (i : Nat) :
    (bitVecOfFn w f).getLsbD i = if hlt : i < w then f ⟨i, hlt⟩ else false := by
  unfold bitVecOfFn
  exact getLsbD_bitVecOfFnAux w f w (Nat.le_refl w) i

theorem foldl_add_nat_init {α : Type} (g : α → Nat) :
    ∀ (l : List α) (init : Nat),
      l.foldl (fun acc x => acc + g x) init = init + l.foldl (fun acc x => acc + g x) 0
  | [], init => by simp
  | x :: xs, init => by
      simp only [List.foldl_cons, Nat.zero_add]
      rw [foldl_add_nat_init g xs (init + g x), foldl_add_nat_init g xs (g x)]
      omega

theorem foldl_add_int_init {α : Type} (g : α → Int) :
    ∀ (l : List α) (init : Int),
      l.foldl (fun acc x => acc + g x) init = init + l.foldl (fun acc x => acc + g x) 0
  | [], init => by simp
  | x :: xs, init => by
      simp only [List.foldl_cons, Int.zero_add]
      rw [foldl_add_int_init g xs (init + g x), foldl_add_int_init g xs (g x)]
      omega

theorem foldl_add_nat_map {α β : Type} (f : α → β) (g : β → Nat) :
    ∀ (l : List α) (init : Nat),
      (l.map f).foldl (fun acc y => acc + g y) init =
        l.foldl (fun acc x => acc + g (f x)) init
  | [], _ => rfl
  | x :: xs, init => by
      simp only [List.map_cons, List.foldl_cons]
      exact foldl_add_nat_map f g xs (init + g (f x))

private def eraseFirst {α : Type} [DecidableEq α] (y : α) : List α → List α
  | [] => []
  | x :: xs => if x = y then xs else x :: eraseFirst y xs

private theorem mem_eraseFirst_of_ne {α : Type} [DecidableEq α] {y z : α} (hne : z ≠ y) :
    ∀ {l : List α}, z ∈ l → z ∈ eraseFirst y l
  | [], h => nomatch h
  | x :: xs, h => by
      simp only [eraseFirst]
      by_cases hxy : x = y
      · simp only [hxy, ↓reduceIte]
        simp only [List.mem_cons] at h
        rcases h with rfl | hmem
        · exact absurd hxy hne
        · exact hmem
      · simp only [hxy, ↓reduceIte, List.mem_cons]
        simp only [List.mem_cons] at h
        rcases h with rfl | hmem
        · exact Or.inl rfl
        · exact Or.inr (mem_eraseFirst_of_ne hne hmem)

private theorem not_mem_eraseFirst {α : Type} [DecidableEq α] {y z : α} :
    ∀ {l : List α}, z ∉ l → z ∉ eraseFirst y l
  | [], _ => by simp [eraseFirst]
  | x :: xs, hnot => by
      simp only [List.mem_cons, not_or] at hnot
      simp only [eraseFirst]
      split
      · exact hnot.2
      · simp only [List.mem_cons, not_or]
        exact ⟨hnot.1, not_mem_eraseFirst hnot.2⟩

private theorem nodup_eraseFirst {α : Type} [DecidableEq α] (y : α) :
    ∀ {l : List α}, l.Nodup → (eraseFirst y l).Nodup
  | [], _ => List.Pairwise.nil
  | x :: xs, hnd => by
      rw [List.nodup_cons] at hnd
      simp only [eraseFirst]
      split
      · exact hnd.2
      · rw [List.nodup_cons]
        exact ⟨not_mem_eraseFirst hnd.1, nodup_eraseFirst y hnd.2⟩

private theorem foldl_eraseFirst_eq {α : Type} [DecidableEq α] (g : α → Nat) (y : α) :
    ∀ {l : List α}, y ∈ l →
      l.foldl (fun acc x => acc + g x) 0 =
        g y + (eraseFirst y l).foldl (fun acc x => acc + g x) 0
  | [], h => nomatch h
  | x :: xs, h => by
      simp only [List.foldl_cons, Nat.zero_add, eraseFirst]
      by_cases hxy : x = y
      · subst hxy
        simp only [↓reduceIte]
        rw [foldl_add_nat_init g xs (g x)]
      · simp only [hxy, ↓reduceIte, List.foldl_cons, Nat.zero_add]
        simp only [List.mem_cons] at h
        have hyxs : y ∈ xs := by
          rcases h with rfl | hm
          · exact absurd rfl hxy
          · exact hm
        rw [foldl_add_nat_init g xs (g x), foldl_eraseFirst_eq g y hyxs,
            foldl_add_nat_init g (eraseFirst y xs) (g x)]
        omega

theorem foldl_add_nat_le_of_nodup_subset {α : Type} [DecidableEq α] (g : α → Nat) :
    ∀ {l1 l2 : List α}, l1.Nodup → l2.Nodup → (∀ x ∈ l1, x ∈ l2) →
      l1.foldl (fun acc x => acc + g x) 0 ≤ l2.foldl (fun acc x => acc + g x) 0
  | [], _, _, _, _ => by simp
  | x :: xs, l2, hnd1, hnd2, hsub => by
      rw [List.nodup_cons] at hnd1
      have hx2 : x ∈ l2 := hsub x List.mem_cons_self
      have hsub' : ∀ z ∈ xs, z ∈ eraseFirst x l2 := by
        intro z hz
        have hne : z ≠ x := fun hzx => hnd1.1 (hzx ▸ hz)
        exact mem_eraseFirst_of_ne hne (hsub z (List.mem_cons.2 (Or.inr hz)))
      have ih := foldl_add_nat_le_of_nodup_subset g hnd1.2 (nodup_eraseFirst x hnd2) hsub'
      simp only [List.foldl_cons, Nat.zero_add]
      rw [foldl_add_nat_init g xs (g x), foldl_eraseFirst_eq g x hx2]
      omega

theorem foldl_add_nat_eq_of_nodup_perm {α : Type} [DecidableEq α] (g : α → Nat)
    {l1 l2 : List α} (hnd1 : l1.Nodup) (hnd2 : l2.Nodup)
    (heq : ∀ x, x ∈ l1 ↔ x ∈ l2) :
    l1.foldl (fun acc x => acc + g x) 0 = l2.foldl (fun acc x => acc + g x) 0 := by
  have h1 := foldl_add_nat_le_of_nodup_subset g hnd1 hnd2 (fun x hx => (heq x).1 hx)
  have h2 := foldl_add_nat_le_of_nodup_subset g hnd2 hnd1 (fun x hx => (heq x).2 hx)
  omega

theorem nodup_map_of_inj {α β : Type} (f : α → β) (hinj : ∀ a b, f a = f b → a = b) :
    ∀ {l : List α}, l.Nodup → (l.map f).Nodup
  | [], _ => List.Pairwise.nil
  | x :: xs, hnd => by
      rw [List.nodup_cons] at hnd
      simp only [List.map_cons, List.nodup_cons]
      refine ⟨?_, nodup_map_of_inj f hinj hnd.2⟩
      intro hmem
      rw [List.mem_map] at hmem
      rcases hmem with ⟨x', hx', hfx⟩
      exact hnd.1 (hinj x' x hfx ▸ hx')

theorem sumFinNat_comp_bijection {n : Nat} (g : Fin n → Nat) (f fInv : Fin n → Fin n)
    (hLeft : ∀ u, fInv (f u) = u) (hRight : ∀ u, f (fInv u) = u) :
    sumFinNat (fun u => g (f u)) = sumFinNat g := by
  unfold sumFinNat
  rw [← foldl_add_nat_map f g (List.finRange n) 0]
  apply foldl_add_nat_eq_of_nodup_perm g
  · apply nodup_map_of_inj f _ (List.nodup_finRange n)
    intro a b hab
    have := congrArg fInv hab
    simpa [hLeft] using this
  · exact List.nodup_finRange n
  · intro y
    constructor
    · intro _; exact List.mem_finRange y
    · intro _
      rw [List.mem_map]
      exact ⟨fInv y, List.mem_finRange (fInv y), hRight y⟩

/-! ### 2. `D4 × {±1}` Group Action, Hamming Isometry & Parent-Code Closure (Theorem 01) -/

theorem rotCell8_quad (i : Fin 64) :
    rotCell8 (rotCell8 (rotCell8 (rotCell8 i))) = i := by
  revert i; decide

theorem mirCell8_invol (i : Fin 64) :
    mirCell8 (mirCell8 i) = i := by
  revert i; decide

theorem mirCell8_rotCell8_conj (i : Fin 64) :
    mirCell8 (rotCell8 (mirCell8 i)) = rotCell8 (rotCell8 (rotCell8 i)) := by
  revert i; decide

private theorem d4Inverse_table :
    d4Inverse ⟨0, by decide⟩ = ⟨0, by decide⟩ ∧
    d4Inverse ⟨1, by decide⟩ = ⟨3, by decide⟩ ∧
    d4Inverse ⟨2, by decide⟩ = ⟨2, by decide⟩ ∧
    d4Inverse ⟨3, by decide⟩ = ⟨1, by decide⟩ ∧
    d4Inverse ⟨4, by decide⟩ = ⟨4, by decide⟩ ∧
    d4Inverse ⟨5, by decide⟩ = ⟨5, by decide⟩ ∧
    d4Inverse ⟨6, by decide⟩ = ⟨6, by decide⟩ ∧
    d4Inverse ⟨7, by decide⟩ = ⟨7, by decide⟩ := by decide

private theorem d4Act_explicit {n : Nat} (p : Fin n × Fin n) :
    d4Act ⟨0, by decide⟩ p = p ∧
    d4Act ⟨1, by decide⟩ p = d4RotOnce p ∧
    d4Act ⟨2, by decide⟩ p = d4RotOnce (d4RotOnce p) ∧
    d4Act ⟨3, by decide⟩ p = d4RotOnce (d4RotOnce (d4RotOnce p)) ∧
    d4Act ⟨4, by decide⟩ p = d4MirX p ∧
    d4Act ⟨5, by decide⟩ p = d4RotOnce (d4MirX p) ∧
    d4Act ⟨6, by decide⟩ p = d4RotOnce (d4RotOnce (d4MirX p)) ∧
    d4Act ⟨7, by decide⟩ p = d4RotOnce (d4RotOnce (d4RotOnce (d4MirX p))) := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> rfl

private theorem d4Act_inverse_both (n : Nat) (g : Fin 8) (p : Fin n × Fin n) :
    d4Act (d4Inverse g) (d4Act g p) = p ∧ d4Act g (d4Act (d4Inverse g) p) = p := by
  rcases p with ⟨x, y⟩
  rcases g with ⟨gv, hg⟩
  have hx : x.val < n := x.isLt
  have hy : y.val < n := y.isLt
  rcases d4Inverse_table with ⟨hi0, hi1, hi2, hi3, hi4, hi5, hi6, hi7⟩
  have hAct := @d4Act_explicit n
  match gv with
  | 0 => rw [hi0]; constructor <;> rw [(hAct _).1, (hAct _).1]
  | 1 =>
      rw [hi1]
      constructor
      · rw [(hAct _).2.1, (hAct _).2.2.2.1]; dsimp [d4RotOnce]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega
      · rw [(hAct _).2.2.2.1, (hAct _).2.1]; dsimp [d4RotOnce]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega
  | 2 => rw [hi2]; constructor <;> (rw [(hAct _).2.2.1, (hAct _).2.2.1]; dsimp [d4RotOnce]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega)
  | 3 =>
      rw [hi3]
      constructor
      · rw [(hAct _).2.2.2.1, (hAct _).2.1]; dsimp [d4RotOnce]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega
      · rw [(hAct _).2.1, (hAct _).2.2.2.1]; dsimp [d4RotOnce]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega
  | 4 => rw [hi4]; constructor <;> (rw [(hAct _).2.2.2.2.1, (hAct _).2.2.2.2.1]; dsimp [d4MirX]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega)
  | 5 => rw [hi5]; constructor <;> (rw [(hAct _).2.2.2.2.2.1, (hAct _).2.2.2.2.2.1]; dsimp [d4RotOnce, d4MirX]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega)
  | 6 => rw [hi6]; constructor <;> (rw [(hAct _).2.2.2.2.2.2.1, (hAct _).2.2.2.2.2.2.1]; dsimp [d4RotOnce, d4MirX]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega)
  | 7 => rw [hi7]; constructor <;> (rw [(hAct _).2.2.2.2.2.2.2, (hAct _).2.2.2.2.2.2.2]; dsimp [d4RotOnce, d4MirX]; apply Prod.ext <;> apply Fin.ext <;> dsimp <;> omega)
  | _ + 8 => omega

theorem rotMask8_xor (a b : BitVec 64) :
    rotMask8 (a ^^^ b) = rotMask8 a ^^^ rotMask8 b := by
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  unfold rotMask8
  rw [BitVec.getLsbD_xor, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn]
  simp [hi]

theorem mirrorMask8_xor (a b : BitVec 64) :
    mirrorMask8 (a ^^^ b) = mirrorMask8 a ^^^ mirrorMask8 b := by
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  unfold mirrorMask8
  rw [BitVec.getLsbD_xor, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn]
  simp [hi]

theorem rotMask8_and (a b : BitVec 64) :
    rotMask8 (a &&& b) = rotMask8 a &&& rotMask8 b := by
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  unfold rotMask8
  rw [BitVec.getLsbD_and, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn]
  simp [hi]

private theorem rotMask8Iter_xor :
    ∀ (t : Nat) (a b : BitVec 64),
      rotMask8Iter t (a ^^^ b) = rotMask8Iter t a ^^^ rotMask8Iter t b
  | 0, _, _ => rfl
  | t + 1, a, b => by
      simp only [rotMask8Iter]
      rw [rotMask8Iter_xor t a b, rotMask8_xor]

theorem d4UnsignedAction_xor (a b : BitVec 64) (g : Fin 8) :
    d4UnsignedAction (a ^^^ b) g = d4UnsignedAction a g ^^^ d4UnsignedAction b g := by
  unfold d4UnsignedAction
  by_cases hm : (g.val / 4 == 1) = true
  · simp [hm, mirrorMask8_xor, rotMask8Iter_xor]
  · simp [hm, rotMask8Iter_xor]

theorem bitVecPopcount_eq_sumFinNat {w : Nat} (v : BitVec w) :
    bitVecPopcount v = sumFinNat (fun i : Fin w => if v.getLsbD i.val then 1 else 0) := by
  unfold bitVecPopcount sumFinNat
  have hMap : (List.finRange w).map Fin.val = List.range w := by
    apply List.ext_getElem
    · simp
    · intro i _ _
      simp
  rw [← hMap, foldl_add_nat_map Fin.val (fun idx => if v.getLsbD idx then 1 else 0)]

theorem bitVecPopcount_rotMask8 (v : BitVec 64) :
    bitVecPopcount (rotMask8 v) = bitVecPopcount v := by
  rw [bitVecPopcount_eq_sumFinNat, bitVecPopcount_eq_sumFinNat]
  let f : Fin 64 → Fin 64 := fun dst => rotCell8 (rotCell8 (rotCell8 dst))
  let fInv : Fin 64 → Fin 64 := rotCell8
  have hEq : (fun i : Fin 64 => if (rotMask8 v).getLsbD i.val then 1 else 0) =
      (fun i : Fin 64 => if v.getLsbD (f i).val then 1 else 0) := by
    funext i
    unfold rotMask8
    rw [getLsbD_bitVecOfFn]
    simp [i.isLt, f]
  rw [hEq]
  apply sumFinNat_comp_bijection (fun j : Fin 64 => if v.getLsbD j.val then 1 else 0) f fInv
  · intro u; exact rotCell8_quad u
  · intro u; exact rotCell8_quad u

theorem bitVecPopcount_mirrorMask8 (v : BitVec 64) :
    bitVecPopcount (mirrorMask8 v) = bitVecPopcount v := by
  rw [bitVecPopcount_eq_sumFinNat, bitVecPopcount_eq_sumFinNat]
  have hEq : (fun i : Fin 64 => if (mirrorMask8 v).getLsbD i.val then 1 else 0) =
      (fun i : Fin 64 => if v.getLsbD (mirCell8 i).val then 1 else 0) := by
    funext i
    unfold mirrorMask8
    rw [getLsbD_bitVecOfFn]
    simp [i.isLt]
  rw [hEq]
  apply sumFinNat_comp_bijection (fun j : Fin 64 => if v.getLsbD j.val then 1 else 0) mirCell8 mirCell8
  · exact mirCell8_invol
  · exact mirCell8_invol

private theorem bitVecPopcount_rotMask8Iter :
    ∀ (t : Nat) (v : BitVec 64), bitVecPopcount (rotMask8Iter t v) = bitVecPopcount v
  | 0, _ => rfl
  | t + 1, v => by
      simp only [rotMask8Iter]
      rw [bitVecPopcount_rotMask8, bitVecPopcount_rotMask8Iter t v]

theorem bitVecPopcount_d4SignedAction_xor (w1 w2 : BitVec 64) (st : Fin 16) :
    bitVecPopcount (d4SignedAction w1 st ^^^ d4SignedAction w2 st) = bitVecPopcount (w1 ^^^ w2) := by
  unfold d4SignedAction
  have hNotXor : ∀ a b : BitVec 64, (~~~a) ^^^ (~~~b) = a ^^^ b := by
    intro a b
    apply BitVec.eq_of_getLsbD_eq
    intro i hi
    rw [BitVec.getLsbD_xor, BitVec.getLsbD_not, BitVec.getLsbD_not, BitVec.getLsbD_xor]
    simp [hi]
  have hUns : d4UnsignedAction w1 ⟨st.val % 8, by omega⟩ ^^^
      d4UnsignedAction w2 ⟨st.val % 8, by omega⟩ =
      d4UnsignedAction (w1 ^^^ w2) ⟨st.val % 8, by omega⟩ :=
    (d4UnsignedAction_xor w1 w2 ⟨st.val % 8, by omega⟩).symm
  have hPopUns : ∀ v : BitVec 64,
      bitVecPopcount (d4UnsignedAction v ⟨st.val % 8, by omega⟩) = bitVecPopcount v := by
    intro v
    unfold d4UnsignedAction
    by_cases hm : (st.val % 8 / 4 == 1) = true
    · simp [hm, bitVecPopcount_rotMask8Iter, bitVecPopcount_mirrorMask8]
    · simp [hm, bitVecPopcount_rotMask8Iter]
  by_cases hinv : (st.val / 8 == 1) = true
  · simp [hinv, hNotXor, hUns, hPopUns]
  · simp [hinv, hUns, hPopUns]

private theorem foldl_xor_rows_step {w : Nat} (rows : Fin 16 → BitVec w) :
    ∀ (bs : List (Fin 16)) (u1 u2 : BitVec 16) (a1 a2 : BitVec w),
      bs.foldl (fun acc b => if (u1 ^^^ u2).getLsbD b.val then acc ^^^ rows b else acc) (a1 ^^^ a2) =
        bs.foldl (fun acc b => if u1.getLsbD b.val then acc ^^^ rows b else acc) a1 ^^^
        bs.foldl (fun acc b => if u2.getLsbD b.val then acc ^^^ rows b else acc) a2
  | [], _, _, _, _ => rfl
  | b :: bs, u1, u2, a1, a2 => by
      simp only [List.foldl_cons]
      have hStep :
          (if (u1 ^^^ u2).getLsbD b.val then (a1 ^^^ a2) ^^^ rows b else a1 ^^^ a2) =
            (if u1.getLsbD b.val then a1 ^^^ rows b else a1) ^^^
            (if u2.getLsbD b.val then a2 ^^^ rows b else a2) := by
        rw [BitVec.getLsbD_xor]
        cases u1.getLsbD b.val <;> cases u2.getLsbD b.val <;>
        · apply BitVec.eq_of_getLsbD_eq
          intro i _
          simp only [Bool.true_bne, Bool.false_bne, Bool.not_true, Bool.not_false,
                     Bool.false_eq_true, ↓reduceIte, BitVec.getLsbD_xor]
          try (cases a1.getLsbD i <;> cases a2.getLsbD i <;> cases (rows b).getLsbD i <;> rfl)
      rw [hStep]
      exact foldl_xor_rows_step rows bs u1 u2 _ _

theorem evalParentCode_xor (rows : Fin 16 → BitVec 64) (u1 u2 : BitVec 16) :
    evalParentCode rows (u1 ^^^ u2) = evalParentCode rows u1 ^^^ evalParentCode rows u2 := by
  unfold evalParentCode
  have h0 : (0#64 : BitVec 64) = 0#64 ^^^ 0#64 := rfl
  conv => lhs; rw [h0]
  exact foldl_xor_rows_step rows (List.finRange 16) u1 u2 0#64 0#64

/-- Map `u : BitVec 16` linearly via row basis images `basisU : Fin 16 → BitVec 16`. -/
def mapBasisU16 (basisU : Fin 16 → BitVec 16) (u : BitVec 16) : BitVec 16 :=
  (List.finRange 16).foldl
    (fun acc b => if u.getLsbD b.val then acc ^^^ basisU b else acc)
    0#16

theorem mapBasisU16_xor (basisU : Fin 16 → BitVec 16) (u1 u2 : BitVec 16) :
    mapBasisU16 basisU (u1 ^^^ u2) = mapBasisU16 basisU u1 ^^^ mapBasisU16 basisU u2 := by
  unfold mapBasisU16
  have h0 : (0#16 : BitVec 16) = 0#16 ^^^ 0#16 := rfl
  conv => lhs; rw [h0]
  exact foldl_xor_rows_step basisU (List.finRange 16) u1 u2 0#16 0#16

private theorem linear_on_evalParentCode (T : BitVec 64 → BitVec 64)
    (hZero : T 0#64 = 0#64) (hXor : ∀ a b, T (a ^^^ b) = T a ^^^ T b)
    (basisU : Fin 16 → BitVec 16)
    (hBasis : ∀ b : Fin 16, T (kD4Rows b) = evalParentCode kD4Rows (basisU b))
    (u : BitVec 16) :
    T (evalParentCode kD4Rows u) = evalParentCode kD4Rows (mapBasisU16 basisU u) := by
  unfold evalParentCode mapBasisU16
  suffices ∀ (bs : List (Fin 16)) (acc64 : BitVec 64) (acc16 : BitVec 16),
      T acc64 = evalParentCode kD4Rows acc16 →
      T (bs.foldl (fun a b => if u.getLsbD b.val then a ^^^ kD4Rows b else a) acc64) =
        evalParentCode kD4Rows (bs.foldl (fun a b => if u.getLsbD b.val then a ^^^ basisU b else a) acc16) by
    exact this (List.finRange 16) 0#64 0#16 (by rw [hZero]; rfl)
  intro bs
  induction bs with
  | nil =>
      intro _ _ hAcc
      exact hAcc
  | cons b _ ih =>
      intro acc64 acc16 hAcc
      simp only [List.foldl_cons]
      apply ih
      cases hb : u.getLsbD b.val
      · simp [hAcc]
      · simp only [↓reduceIte]
        rw [hXor, hAcc, hBasis b, ← evalParentCode_xor]

theorem rotMask8_evalParentCode (u : BitVec 16) :
    rotMask8 (evalParentCode kD4Rows u) = evalParentCode kD4Rows (mapBasisU16 kD4RotBasisU16 u) := by
  apply linear_on_evalParentCode rotMask8
  · decide
  · exact rotMask8_xor
  · decide

theorem mirrorMask8_evalParentCode (u : BitVec 16) :
    mirrorMask8 (evalParentCode kD4Rows u) = evalParentCode kD4Rows (mapBasisU16 kD4MirBasisU16 u) := by
  apply linear_on_evalParentCode mirrorMask8
  · decide
  · exact mirrorMask8_xor
  · decide

private def iterMapRotU16 : Nat → BitVec 16 → BitVec 16
  | 0, u => u
  | t + 1, u => mapBasisU16 kD4RotBasisU16 (iterMapRotU16 t u)

private theorem iterMapRotU16_xor :
    ∀ (t : Nat) (u1 u2 : BitVec 16),
      iterMapRotU16 t (u1 ^^^ u2) = iterMapRotU16 t u1 ^^^ iterMapRotU16 t u2
  | 0, _, _ => rfl
  | t + 1, u1, u2 => by
      simp only [iterMapRotU16]
      rw [iterMapRotU16_xor t u1 u2, mapBasisU16_xor]

private theorem rotMask8Iter_evalParentCode :
    ∀ (t : Nat) (u : BitVec 16),
      rotMask8Iter t (evalParentCode kD4Rows u) = evalParentCode kD4Rows (iterMapRotU16 t u)
  | 0, _ => rfl
  | t + 1, u => by
      simp only [rotMask8Iter, iterMapRotU16]
      rw [rotMask8Iter_evalParentCode t u, rotMask8_evalParentCode]

/-- Coordinate action of unsigned `D4` (`g in 0..7`) on `BitVec 16` coordinates of `E`. -/
def d4UnsignedMapU16 (g : Fin 8) (u : BitVec 16) : BitVec 16 :=
  let u0 := if g.val / 4 == 1 then mapBasisU16 kD4MirBasisU16 u else u
  iterMapRotU16 (g.val % 4) u0

theorem d4UnsignedMapU16_xor (g : Fin 8) (u1 u2 : BitVec 16) :
    d4UnsignedMapU16 g (u1 ^^^ u2) = d4UnsignedMapU16 g u1 ^^^ d4UnsignedMapU16 g u2 := by
  unfold d4UnsignedMapU16
  by_cases hm : (g.val / 4 == 1) = true
  · simp [hm, mapBasisU16_xor, iterMapRotU16_xor]
  · simp [hm, iterMapRotU16_xor]

theorem d4UnsignedAction_evalParentCode (u : BitVec 16) (g : Fin 8) :
    d4UnsignedAction (evalParentCode kD4Rows u) g =
      evalParentCode kD4Rows (d4UnsignedMapU16 g u) := by
  unfold d4UnsignedAction d4UnsignedMapU16
  by_cases hm : (g.val / 4 == 1) = true
  · simp [hm, mirrorMask8_evalParentCode, rotMask8Iter_evalParentCode]
  · simp [hm, rotMask8Iter_evalParentCode]

theorem d4SignedAction_evalParentCode (u : BitVec 16) (st : Fin 16) :
    d4SignedAction (evalParentCode kD4Rows u) st =
      evalParentCode kD4Rows
        (if st.val / 8 == 1 then d4UnsignedMapU16 ⟨st.val % 8, by omega⟩ u ^^^ 0x8000#16
         else d4UnsignedMapU16 ⟨st.val % 8, by omega⟩ u) := by
  unfold d4SignedAction
  rw [d4UnsignedAction_evalParentCode]
  by_cases hinv : (st.val / 8 == 1) = true
  · simp only [hinv, ↓reduceIte]
    rw [evalParentCode_xor]
    have hOnes : evalParentCode kD4Rows 0x8000#16 = ~~~(0#64) := by decide
    rw [hOnes]
    apply BitVec.eq_of_getLsbD_eq
    intro i hi
    rw [BitVec.getLsbD_not, BitVec.getLsbD_xor, BitVec.getLsbD_not, BitVec.getLsbD_zero]
    simp only [decide_eq_true hi, Bool.true_and, Bool.not_false]
    cases (evalParentCode kD4Rows (d4UnsignedMapU16 ⟨st.val % 8, by omega⟩ u)).getLsbD i <;> rfl
  · simp [hinv]

/-- Theorem 01: `D4 × {±1}` 16-state discrete square & 64-bit board group action symmetry,
    universal `n × n` dihedral group inverse, Hamming-distance isometry, and parent-code closure. -/
theorem d4_grid_action_group :
    (∀ i : Fin 64, rotCell8 (rotCell8 (rotCell8 (rotCell8 i))) = i) ∧
    (∀ i : Fin 64, mirCell8 (mirCell8 i) = i) ∧
    (∀ i : Fin 64, mirCell8 (rotCell8 (mirCell8 i)) = rotCell8 (rotCell8 (rotCell8 i))) ∧
    (∀ (n : Nat) (g : Fin 8) (p : Fin n × Fin n),
      d4Act (d4Inverse g) (d4Act g p) = p ∧ d4Act g (d4Act (d4Inverse g) p) = p) ∧
    (∀ (w1 w2 : BitVec 64) (st : Fin 16),
      bitVecPopcount (d4SignedAction w1 st ^^^ d4SignedAction w2 st) = bitVecPopcount (w1 ^^^ w2)) ∧
    (∀ (u : BitVec 16) (st : Fin 16),
      ∃ u' : BitVec 16, d4SignedAction (evalParentCode kD4Rows u) st = evalParentCode kD4Rows u') := by
  refine ⟨rotCell8_quad, mirCell8_invol, mirCell8_rotCell8_conj, d4Act_inverse_both,
          bitVecPopcount_d4SignedAction_xor, ?_⟩
  intro u st
  exact ⟨_, d4SignedAction_evalParentCode u st⟩

/-! ### 3. Deterministic `D4 × {±1}` Top-2 Tie-Breaking & Widened `int16 -> Int` Safety (Theorem 02) -/

private theorem d4Prefers_iff (a b : D4Candidate) :
    d4Prefers a b = true ↔
      (b.score < a.score ∨
       (a.score = b.score ∧ a.cid < b.cid) ∨
       (a.score = b.score ∧ a.cid = b.cid ∧ a.cst < b.cst)) := by
  unfold d4Prefers
  split
  · next hs => exact ⟨fun _ => Or.inl hs, fun _ => rfl⟩
  · next hs =>
      split
      · next hbeq =>
          have hseq : a.score = b.score := beq_iff_eq.1 hbeq
          split
          · next hc => exact ⟨fun _ => Or.inr (Or.inl ⟨hseq, hc⟩), fun _ => rfl⟩
          · next hc =>
              simp only [Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq]
              constructor
              · rintro ⟨hce, hst⟩; exact Or.inr (Or.inr ⟨hseq, hce, hst⟩)
              · rintro (h1 | ⟨_, h2⟩ | ⟨_, hce, hst⟩)
                · exact absurd h1 hs
                · exact absurd h2 hc
                · exact ⟨hce, hst⟩
      · next hbeq =>
          have hseq : a.score ≠ b.score := fun h => hbeq (beq_iff_eq.2 h)
          constructor
          · intro h; nomatch h
          · rintro (h1 | ⟨h2, _⟩ | ⟨h3, _, _⟩)
            · exact absurd h1 hs
            · exact absurd h2 hseq
            · exact absurd h3 hseq

theorem d4Prefers_irrefl (a : D4Candidate) : d4Prefers a a = false := by
  cases h : d4Prefers a a
  · rfl
  · rw [d4Prefers_iff] at h
    omega

theorem d4Prefers_asymm (a b : D4Candidate) (hab : d4Prefers a b = true) :
    d4Prefers b a = false := by
  rw [d4Prefers_iff] at hab
  cases h : d4Prefers b a
  · rfl
  · rw [d4Prefers_iff] at h
    omega

theorem d4Prefers_trans (a b c : D4Candidate)
    (hab : d4Prefers a b = true) (hbc : d4Prefers b c = true) :
    d4Prefers a c = true := by
  rw [d4Prefers_iff] at hab hbc ⊢
  omega

theorem d4Prefers_total_of_ne_key (a b : D4Candidate)
    (hne : (a.cid, a.cst) ≠ (b.cid, b.cst)) :
    d4Prefers a b = true ∨ d4Prefers b a = true := by
  rw [d4Prefers_iff, d4Prefers_iff]
  have hkey : a.cid ≠ b.cid ∨ a.cst ≠ b.cst := by
    by_cases hc : a.cid = b.cid
    · right
      intro hs
      exact hne (Prod.ext hc hs)
    · exact Or.inl hc
  omega

theorem d4Prefers_score_ge (a b : D4Candidate) (hab : d4Prefers a b = true) :
    b.score ≤ a.score := by
  rw [d4Prefers_iff] at hab
  omega

private theorem pairwise_append_singleton {l : List D4Candidate} {cand : D4Candidate}
    (hpw : l.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)))
    (hFresh : ∀ c ∈ l, (c.cid, c.cst) ≠ (cand.cid, cand.cst)) :
    (l ++ [cand]).Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)) := by
  induction l with
  | nil =>
      simp
  | cons x xs ih =>
      rcases List.pairwise_cons.1 hpw with ⟨hHead, hTail⟩
      rw [List.cons_append, List.pairwise_cons]
      refine ⟨?_, ih hTail (fun c hc => hFresh c (List.mem_cons.2 (Or.inr hc)))⟩
      intro y hy
      rw [List.mem_append] at hy
      rcases hy with hyOld | hyNew
      · exact hHead y hyOld
      · simp only [List.mem_singleton] at hyNew
        subst hyNew
        exact hFresh x List.mem_cons_self

private def top2StateInvariant (seen : List D4Candidate) (st : D4Top2State) : Prop :=
  match seen with
  | [] => st = d4Top2Init
  | _ =>
      ∃ win ∈ seen,
        st.winner = some win ∧
        (∀ c ∈ seen, c ≠ win → d4Prefers win c = true) ∧
        ((∀ c ∈ seen, c = win) → st.nextScore = none) ∧
        ((∃ c ∈ seen, c ≠ win) →
          ∃ ns : Int,
            st.nextScore = some ns ∧
            ns ≤ win.score ∧
            (∃ r ∈ seen, r ≠ win ∧ r.score = ns) ∧
            (∀ c ∈ seen, c ≠ win → c.score ≤ ns))

private theorem top2Step_preserves_invariant (seen : List D4Candidate) (st : D4Top2State)
    (cand : D4Candidate)
    (hInv : top2StateInvariant seen st)
    (hFresh : ∀ c ∈ seen, (c.cid, c.cst) ≠ (cand.cid, cand.cst)) :
    top2StateInvariant (seen ++ [cand]) (d4Top2Step st cand) := by
  cases seen with
  | nil =>
      subst hInv
      unfold top2StateInvariant
      dsimp [d4Top2Step, d4Top2Init]
      refine ⟨cand, by simp, rfl, ?_, ?_, ?_⟩
      · intro c hc hne
        simp at hc
        exact absurd hc hne
      · intro _; rfl
      · rintro ⟨c, hc, hne⟩
        simp at hc
        exact absurd hc hne
  | cons first rest =>
      unfold top2StateInvariant at hInv ⊢
      rcases hInv with ⟨win, hWinMem, hStWin, hWinDom, hNoRiv, hHasRiv⟩
      have hWinKeyNe : (win.cid, win.cst) ≠ (cand.cid, cand.cst) := hFresh win hWinMem
      have hWinNeCand : win ≠ cand := fun h => hWinKeyNe (by rw [h])
      have hWinMem' : win ∈ (first :: rest) ++ [cand] := List.mem_append.2 (Or.inl hWinMem)
      unfold d4Top2Step
      rw [hStWin]
      dsimp only
      cases hBeat : d4Prefers cand win
      · simp only [Bool.false_eq_true, ↓reduceIte]
        have hWinBeatsCand : d4Prefers win cand = true := by
          rcases d4Prefers_total_of_ne_key win cand hWinKeyNe with h1 | h2
          · exact h1
          · rw [h2] at hBeat
            contradiction
        have hCandLeWin : cand.score ≤ win.score := d4Prefers_score_ge win cand hWinBeatsCand
        refine ⟨win, hWinMem', rfl, ?_, ?_, ?_⟩
        · intro c hc hne
          have hc' : c ∈ first :: rest ∨ c = cand := by have hm := List.mem_append.1 (show c ∈ (first :: rest) ++ [cand] from hc); simpa only [List.mem_singleton] using hm
          rcases hc' with hOld | rfl
          · exact hWinDom c hOld hne
          · exact hWinBeatsCand
        · intro hAll
          exact absurd (hAll cand (by simp)).symm hWinNeCand
        · intro _
          by_cases hOldRiv : ∃ c ∈ (first :: rest), c ≠ win
          · rcases hHasRiv hOldRiv with ⟨ns0, hNs0Eq, hNs0Le, ⟨r0, hr0Mem, hr0Ne, hr0Sc⟩, hNs0Ub⟩
            rw [hNs0Eq]
            dsimp [optIntMax]
            refine ⟨max ns0 cand.score, rfl, ?_, ?_, ?_⟩
            · omega
            · by_cases hCmp : ns0 ≤ cand.score
              · have hMax : max ns0 cand.score = cand.score := by omega
                exact ⟨cand, by simp, hWinNeCand.symm, hMax.symm⟩
              · have hMax : max ns0 cand.score = ns0 := by omega
                exact ⟨r0, List.mem_append.2 (Or.inl hr0Mem), hr0Ne, by omega⟩
            · intro c hc hne
              have hc' : c ∈ first :: rest ∨ c = cand := by have hm := List.mem_append.1 (show c ∈ (first :: rest) ++ [cand] from hc); simpa only [List.mem_singleton] using hm
              rcases hc' with hOld | rfl
              · have := hNs0Ub c hOld hne
                omega
              · omega
          · have hAllOld : ∀ c ∈ (first :: rest), c = win := by
              intro c hc
              exact Classical.byContradiction (fun hne => hOldRiv ⟨c, hc, hne⟩)
            rw [hNoRiv hAllOld]
            dsimp [optIntMax]
            refine ⟨cand.score, rfl, hCandLeWin, ⟨cand, by simp, hWinNeCand.symm, rfl⟩, ?_⟩
            intro c hc hne
            have hc' : c ∈ first :: rest ∨ c = cand := by have hm := List.mem_append.1 (show c ∈ (first :: rest) ++ [cand] from hc); simpa only [List.mem_singleton] using hm
            rcases hc' with hOld | rfl
            · exact absurd (hAllOld c hOld) hne
            · exact Int.le_refl _
      · simp only [↓reduceIte]
        refine ⟨cand, by simp, rfl, ?_, ?_, ?_⟩
        · intro c hc hne
          have hc' : c ∈ first :: rest ∨ c = cand := by have hm := List.mem_append.1 (show c ∈ (first :: rest) ++ [cand] from hc); simpa only [List.mem_singleton] using hm
          rcases hc' with hOld | rfl
          · by_cases hcw : c = win
            · subst hcw; exact hBeat
            · exact d4Prefers_trans cand win c hBeat (hWinDom c hOld hcw)
          · exact absurd rfl hne
        · intro hAll
          exact absurd (hAll win hWinMem') hWinNeCand
        · intro _
          refine ⟨win.score, rfl, d4Prefers_score_ge cand win hBeat,
                  ⟨win, hWinMem', hWinNeCand, rfl⟩, ?_⟩
          intro c hc hne
          have hc' : c ∈ first :: rest ∨ c = cand := by have hm := List.mem_append.1 (show c ∈ (first :: rest) ++ [cand] from hc); simpa only [List.mem_singleton] using hm
          rcases hc' with hOld | rfl
          · by_cases hcw : c = win
            · subst hcw; exact Int.le_refl _
            · exact d4Prefers_score_ge win c (hWinDom c hOld hcw)
          · exact absurd rfl hne

private theorem top2Fold_invariant :
    ∀ (rem seen : List D4Candidate) (st : D4Top2State),
      seen.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)) →
      rem.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)) →
      (∀ a ∈ seen, ∀ b ∈ rem, (a.cid, a.cst) ≠ (b.cid, b.cst)) →
      top2StateInvariant seen st →
      top2StateInvariant (seen ++ rem) (rem.foldl d4Top2Step st)
  | [], seen, st, _, _, _, hInv => by
      simpa using hInv
  | cand :: rest, seen, st, hPwSeen, hPwRem, hDisj, hInv => by
      rcases List.pairwise_cons.1 hPwRem with ⟨hCandRest, hPwRest⟩
      have hFresh : ∀ c ∈ seen, (c.cid, c.cst) ≠ (cand.cid, cand.cst) :=
        fun c hc => hDisj c hc cand List.mem_cons_self
      have hInv' := top2Step_preserves_invariant seen st cand hInv hFresh
      have hPwSeen' := pairwise_append_singleton hPwSeen hFresh
      have hDisj' : ∀ a ∈ seen ++ [cand], ∀ b ∈ rest, (a.cid, a.cst) ≠ (b.cid, b.cst) := by
        intro a ha b hb
        rw [List.mem_append] at ha
        rcases ha with haSeen | haCand
        · exact hDisj a haSeen b (List.mem_cons.2 (Or.inr hb))
        · simp only [List.mem_singleton] at haCand
          subst haCand
          exact hCandRest b hb
      have ih := top2Fold_invariant rest (seen ++ [cand]) (d4Top2Step st cand)
        hPwSeen' hPwRest hDisj' hInv'
      simpa [List.append_assoc] using ih

private theorem d4Top2Run_invariant (cands : List D4Candidate)
    (hPw : cands.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst))) :
    top2StateInvariant cands (d4Top2Run cands) := by
  unfold d4Top2Run
  have h := top2Fold_invariant cands [] d4Top2Init
    List.Pairwise.nil hPw (fun _ ha => nomatch ha) rfl
  simpa using h

private theorem d4Top2Run_perm_eq (cands1 cands2 : List D4Candidate)
    (hPw1 : cands1.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)))
    (hPw2 : cands2.Pairwise (fun a b => (a.cid, a.cst) ≠ (b.cid, b.cst)))
    (hSame : ∀ c, c ∈ cands1 ↔ c ∈ cands2) :
    d4Top2Run cands1 = d4Top2Run cands2 := by
  have hInv1 := d4Top2Run_invariant cands1 hPw1
  have hInv2 := d4Top2Run_invariant cands2 hPw2
  cases cands1 with
  | nil =>
      cases cands2 with
      | nil => exact hInv1.trans hInv2.symm
      | cons d _ =>
          have : d ∈ ([] : List D4Candidate) := (hSame d).2 List.mem_cons_self
          nomatch this
  | cons a as =>
      cases cands2 with
      | nil =>
          have : a ∈ ([] : List D4Candidate) := (hSame a).1 List.mem_cons_self
          nomatch this
      | cons b bs =>
          unfold top2StateInvariant at hInv1 hInv2
          rcases hInv1 with ⟨win1, hW1Mem, hSt1Win, hW1Dom, hNo1, hHas1⟩
          rcases hInv2 with ⟨win2, hW2Mem, hSt2Win, hW2Dom, hNo2, hHas2⟩
          have hW2In1 : win2 ∈ (a :: as) := (hSame win2).2 hW2Mem
          have hW1In2 : win1 ∈ (b :: bs) := (hSame win1).1 hW1Mem
          have hWinEq : win1 = win2 :=
            Classical.byContradiction (fun hne => by
              have h12 := hW1Dom win2 hW2In1 (Ne.symm hne)
              have h21 := hW2Dom win1 hW1In2 hne
              have := d4Prefers_asymm win1 win2 h12
              rw [this] at h21
              contradiction)
          subst hWinEq
          have hNextEq : (d4Top2Run (a :: as)).nextScore = (d4Top2Run (b :: bs)).nextScore := by
            by_cases hRiv1 : ∃ c ∈ (a :: as), c ≠ win1
            · rcases hRiv1 with ⟨c, hc1, hcne⟩
              have hRiv2 : ∃ c ∈ (b :: bs), c ≠ win1 := ⟨c, (hSame c).1 hc1, hcne⟩
              rcases hHas1 ⟨c, hc1, hcne⟩ with ⟨ns1, hNs1, _, ⟨r1, hr1, hr1ne, hr1sc⟩, hUb1⟩
              rcases hHas2 hRiv2 with ⟨ns2, hNs2, _, ⟨r2, hr2, hr2ne, hr2sc⟩, hUb2⟩
              have hLe12 : ns1 ≤ ns2 := by
                rw [← hr1sc]; exact hUb2 r1 ((hSame r1).1 hr1) hr1ne
              have hLe21 : ns2 ≤ ns1 := by
                rw [← hr2sc]; exact hUb1 r2 ((hSame r2).2 hr2) hr2ne
              have hNsEq : ns1 = ns2 := by omega
              rw [hNs1, hNs2, hNsEq]
            · have hAll1 : ∀ c ∈ (a :: as), c = win1 := by
                intro c hc
                exact Classical.byContradiction (fun hne => hRiv1 ⟨c, hc, hne⟩)
              have hAll2 : ∀ c ∈ (b :: bs), c = win1 := by
                intro c hc
                exact hAll1 c ((hSame c).2 hc)
              rw [hNo1 hAll1, hNo2 hAll2]
          cases h1 : d4Top2Run (a :: as)
          cases h2 : d4Top2Run (b :: bs)
          rw [h1] at hSt1Win hNextEq
          rw [h2] at hSt2Win hNextEq
          dsimp at hSt1Win hSt2Win hNextEq
          rw [hSt1Win, hSt2Win, hNextEq]

/-- Theorem 02: Deterministic `D4 × {±1}` top-2 tie-breaking (`lowest cid`, then `lowest cst`),
    exact permutation invariance of `(winner, nextScore)` under `d4Top2Run`, and widened `int16 -> Int`
    negation safety (`INT16_MIN = -32768` safe without wrap, `val = 0 -> cinv = 0`). -/
theorem d4_tiebreak_deterministic :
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
    (widenedMagAndInv kInt16Min = (32768, 1) ∧ widenedMagAndInv 0 = (0, 0)) := by
  refine ⟨d4Prefers_irrefl, d4Prefers_asymm, d4Prefers_trans, d4Prefers_total_of_ne_key,
          d4Top2Run_perm_eq, ?_, ?_, ?_⟩
  · intro cands hNe hPw
    have hInv := d4Top2Run_invariant cands hPw
    cases cands with
    | nil => exact absurd rfl hNe
    | cons a as =>
        unfold top2StateInvariant at hInv
        rcases hInv with ⟨win, hMem, hWin, hDom, _, hHas⟩
        exact ⟨win, hMem, hWin, hDom, hHas⟩
  · intro val hLo hHi
    unfold widenedMagAndInv kInt16Min kInt16Max at *
    by_cases hneg : val < 0
    · simp [hneg]; omega
    · simp [hneg]; omega
  · decide

end CaracalBounds
