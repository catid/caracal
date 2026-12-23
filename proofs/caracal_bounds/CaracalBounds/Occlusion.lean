/-
  CaracalBounds/Occlusion.lean
  Pillar B (Theorems 03..04):
    03. `translate_intersection_occlusion`: Purely symbolic finite translate-intersection theorem
        (`|S ∩ (x ⊕ S)| >= 2|S| - |E|`, non-empty when `2|S| > |E|`, and distinct-orbit upgrade
        `|{(w1, w2) in S × S : w2 = w1 ⊕ x, id(w1) != id(w2)}| >= 2|S| - |E| - K_self`, yielding
        `>= 51,712 - 10,496 = 41,216` distinct-ID collisions in `CARACAL_1.0`).
    04. `d4_crop_4x4_zero_vs_3x8_two`: Exact linear-algebraic proof over `kD4Rows[0..15]` that:
        (a) `evalParentCode kD4Rows` is injective (`|E| = 65,536`),
        (b) for every `uDiff notin {0, 0x8000}`, at most `10,496 < 51,712` elements of `E` collide
            with their own `D4 × {±1}` 16-state orbit,
        (c) all `25 / 25` contiguous `4 × 4` coarse crops (`x0, y0 < 5`) have `d_min = 0` via witnesses
            in `E \ {0, ~0}` (forcing `>= 41,216` distinct-ID collisions in ANY `3,664`-orbit codebook),
        (d) all `6 / 6` horizontal `3 × 8` strips (`rectMask8 0 y0 8 3`) and all `6 / 6` vertical `8 × 3`
            strips (`rectMask8 x0 0 3 8`) achieve exact `d_min = 2`.
-/

import CaracalBounds.Defs
import CaracalBounds.Fixtures
import CaracalBounds.D4Orbit

namespace CaracalBounds

/-! ### 1. Finite Summation, Cardinality & `BitVec` Algebra Helpers -/

theorem bv_xor_self {w : Nat} (a : BitVec w) : a ^^^ a = 0#w := by
  apply BitVec.eq_of_getLsbD_eq
  intro i _
  rw [BitVec.getLsbD_xor, BitVec.getLsbD_zero]
  cases a.getLsbD i <;> rfl

theorem bv_xor_zero {w : Nat} (a : BitVec w) : a ^^^ 0#w = a := by
  apply BitVec.eq_of_getLsbD_eq
  intro i _
  rw [BitVec.getLsbD_xor, BitVec.getLsbD_zero]
  cases a.getLsbD i <;> rfl

theorem bv_zero_xor {w : Nat} (a : BitVec w) : 0#w ^^^ a = a := by
  apply BitVec.eq_of_getLsbD_eq
  intro i _
  rw [BitVec.getLsbD_xor, BitVec.getLsbD_zero]
  cases a.getLsbD i <;> rfl

theorem bv_xor_comm {w : Nat} (a b : BitVec w) : a ^^^ b = b ^^^ a := by
  apply BitVec.eq_of_getLsbD_eq
  intro i _
  rw [BitVec.getLsbD_xor, BitVec.getLsbD_xor]
  cases a.getLsbD i <;> cases b.getLsbD i <;> rfl

theorem bv_xor_assoc {w : Nat} (a b c : BitVec w) : (a ^^^ b) ^^^ c = a ^^^ (b ^^^ c) := by
  apply BitVec.eq_of_getLsbD_eq
  intro i _
  rw [BitVec.getLsbD_xor, BitVec.getLsbD_xor, BitVec.getLsbD_xor, BitVec.getLsbD_xor]
  cases a.getLsbD i <;> cases b.getLsbD i <;> cases c.getLsbD i <;> rfl

theorem bv_xor_four {w : Nat} (a b c d : BitVec w) :
    (a ^^^ b) ^^^ (c ^^^ d) = (a ^^^ c) ^^^ (b ^^^ d) := by
  apply BitVec.eq_of_getLsbD_eq
  intro i _
  repeat rw [BitVec.getLsbD_xor]
  cases a.getLsbD i <;> cases b.getLsbD i <;> cases c.getLsbD i <;> cases d.getLsbD i <;> rfl

theorem foldl_add_nat_le_pointwise {α : Type} (f g : α → Nat) (hle : ∀ x, f x ≤ g x) :
    ∀ (l : List α),
      l.foldl (fun acc x => acc + f x) 0 ≤ l.foldl (fun acc x => acc + g x) 0
  | [] => Nat.le_refl 0
  | x :: xs => by
      simp only [List.foldl_cons, Nat.zero_add]
      rw [foldl_add_nat_init f xs (f x), foldl_add_nat_init g xs (g x)]
      have hx := hle x
      have ih := foldl_add_nat_le_pointwise f g hle xs
      omega

theorem foldl_add_nat_split {α : Type} (f g : α → Nat) :
    ∀ (l : List α),
      l.foldl (fun acc x => acc + (f x + g x)) 0 =
        l.foldl (fun acc x => acc + f x) 0 + l.foldl (fun acc x => acc + g x) 0
  | [] => rfl
  | x :: xs => by
      simp only [List.foldl_cons, Nat.zero_add]
      rw [foldl_add_nat_init (fun y => f y + g y) xs (f x + g x),
          foldl_add_nat_init f xs (f x),
          foldl_add_nat_init g xs (g x),
          foldl_add_nat_split f g xs]
      omega

theorem foldl_add_const_one {α : Type} :
    ∀ (l : List α), l.foldl (fun acc _ => acc + 1) 0 = l.length
  | [] => rfl
  | _ :: xs => by
      simp only [List.foldl_cons, Nat.zero_add, List.length_cons]
      rw [foldl_add_nat_init (fun _ => 1) xs 1, foldl_add_const_one xs]
      omega

theorem sumFinNat_le {n : Nat} (f g : Fin n → Nat) (hle : ∀ u, f u ≤ g u) :
    sumFinNat f ≤ sumFinNat g :=
  foldl_add_nat_le_pointwise f g hle (List.finRange n)

theorem sumFinNat_add {n : Nat} (f g : Fin n → Nat) :
    sumFinNat (fun u => f u + g u) = sumFinNat f + sumFinNat g :=
  foldl_add_nat_split f g (List.finRange n)

theorem sumFinNat_const_one (n : Nat) :
    sumFinNat (fun _ : Fin n => 1) = n := by
  unfold sumFinNat
  rw [foldl_add_const_one, List.length_finRange]

theorem exists_of_sumFinNat_indicator_pos {n : Nat} (p : Fin n → Bool)
    (hPos : 0 < sumFinNat (fun u => if p u then 1 else 0)) :
    ∃ u : Fin n, p u = true := by
  unfold sumFinNat at hPos
  suffices ∀ (l : List (Fin n)),
      0 < l.foldl (fun acc u => acc + (if p u then 1 else 0)) 0 →
      ∃ u ∈ l, p u = true by
    rcases this (List.finRange n) hPos with ⟨u, _, hpu⟩
    exact ⟨u, hpu⟩
  intro l
  induction l with
  | nil =>
      intro h; simp at h
  | cons x xs ih =>
      intro h
      simp only [List.foldl_cons, Nat.zero_add] at h
      rw [foldl_add_nat_init (fun u => if p u then 1 else 0) xs (if p x then 1 else 0)] at h
      cases hpx : p x
      · rw [hpx] at h
        simp only [Bool.false_eq_true, ↓reduceIte, Nat.zero_add] at h
        rcases ih h with ⟨u, hu, hpu⟩
        exact ⟨u, List.mem_cons.2 (Or.inr hu), hpu⟩
      · exact ⟨x, List.mem_cons_self, hpx⟩

theorem nodup_length_le_of_inj_fin {α : Type} [DecidableEq α] {k : Nat}
    (l : List α) (hNd : l.Nodup) (f : α → Fin k)
    (hInj : ∀ a ∈ l, ∀ b ∈ l, f a = f b → a = b) :
    l.length ≤ k := by
  have hMapNd : (l.map f).Nodup := by
    induction l with
    | nil => exact List.Pairwise.nil
    | cons x xs ih =>
        rw [List.nodup_cons] at hNd
        simp only [List.map_cons, List.nodup_cons]
        refine ⟨?_, ih hNd.2 (fun a ha b hb =>
          hInj a (List.mem_cons.2 (Or.inr ha)) b (List.mem_cons.2 (Or.inr hb)))⟩
        intro hmem
        rw [List.mem_map] at hmem
        rcases hmem with ⟨y, hy, hfy⟩
        have hyx := hInj y (List.mem_cons.2 (Or.inr hy)) x List.mem_cons_self hfy
        exact hNd.1 (hyx ▸ hy)
  have hLe := foldl_add_nat_le_of_nodup_subset (fun _ : Fin k => 1)
    hMapNd (List.nodup_finRange k) (fun y _ => List.mem_finRange y)
  rw [foldl_add_const_one, foldl_add_const_one, List.length_map, List.length_finRange] at hLe
  exact hLe

/-! ### 2. Symbolic Translate-Intersection Occlusion Distance Theorem (Theorem 03) -/

/-- Theorem 03: Purely symbolic finite translate-intersection theorem (`|S ∩ (x ⊕ S)| >= 2|S| - |E|`),
    distinct-orbit upgrade (`>= 2|S| - |E| - K_self`), and exact `CARACAL_1.0` `D4 × {±1}` parameters
    (`3,664 * 16 = 58,624`, `2 * 58,624 - 65,536 = 51,712`, `51,712 - 10,496 = 41,216`). -/
theorem translate_intersection_occlusion :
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
    kD4TranslateOverlapFloor - kD4MaxSelfOrbitUpper = 41216 := by
  refine ⟨?_, by decide, by decide, by decide, by decide⟩
  intro cardE inS xXor orbitId hInvol
  have hShift :
      sumFinNat (fun u => if inS (xXor u) then 1 else 0) =
        sumFinNat (fun u => if inS u then 1 else 0) :=
    sumFinNat_comp_bijection (fun u => if inS u then 1 else 0) xXor xXor hInvol hInvol
  have hInclExcl :
      2 * sumFinNat (fun u => if inS u then 1 else 0) ≤
        cardE + sumFinNat (fun u => if inS u && inS (xXor u) then 1 else 0) := by
    have hPt : ∀ u : Fin cardE,
        (if inS u then 1 else 0) + (if inS (xXor u) then 1 else 0) ≤
          1 + (if inS u && inS (xXor u) then 1 else 0) := by
      intro u
      cases inS u <;> cases inS (xXor u) <;> decide
    have hSum := sumFinNat_le _ _ hPt
    rw [sumFinNat_add, sumFinNat_add, hShift, sumFinNat_const_one] at hSum
    omega
  have hSplitOrb :
      sumFinNat (fun u => if inS u && inS (xXor u) then 1 else 0) ≤
        sumFinNat (fun u => if orbitId (xXor u) == orbitId u then 1 else 0) +
        sumFinNat (fun u => if inS u && inS (xXor u) && !(orbitId (xXor u) == orbitId u) then 1 else 0) := by
    rw [← sumFinNat_add]
    apply sumFinNat_le
    intro u
    cases inS u <;> cases inS (xXor u) <;> cases (orbitId (xXor u) == orbitId u) <;> decide
  refine ⟨hInclExcl, ?_, by omega, ?_⟩
  · intro hGt
    have hPos : 0 < sumFinNat (fun u => if inS u && inS (xXor u) then 1 else 0) := by omega
    rcases exists_of_sumFinNat_indicator_pos (fun u => inS u && inS (xXor u)) hPos with ⟨u, hu⟩
    simp only [Bool.and_eq_true] at hu
    exact ⟨u, hu⟩
  · intro hGt
    have hPos :
        0 < sumFinNat (fun u =>
          if inS u && inS (xXor u) && !(orbitId (xXor u) == orbitId u) then 1 else 0) := by omega
    rcases exists_of_sumFinNat_indicator_pos
      (fun u => inS u && inS (xXor u) && !(orbitId (xXor u) == orbitId u)) hPos with ⟨u, hu⟩
    simp only [Bool.and_eq_true, Bool.not_eq_true', beq_eq_false_iff_ne] at hu
    exact ⟨u, hu.1.1, hu.1.2, hu.2⟩

/-! ### 3. `GF(2)^16` Basis Identity, Self-Orbit Rank Bounds & `4×4` vs `3×8` Distance (Theorem 04) -/

private def unitVec16 (b : Fin 16) : BitVec 16 :=
  1#16 <<< b.val

private theorem unitVec16_getLsbD (b idx : Fin 16) :
    (unitVec16 b).getLsbD idx.val = decide (idx = b) := by
  revert idx b; decide

theorem mapBasisU16_zero (basisU : Fin 16 → BitVec 16) :
    mapBasisU16 basisU 0#16 = 0#16 := by
  unfold mapBasisU16
  suffices ∀ (bs : List (Fin 16)),
      bs.foldl (fun acc b => if (0#16 : BitVec 16).getLsbD b.val then acc ^^^ basisU b else acc) 0#16 = 0#16 by
    exact this (List.finRange 16)
  intro bs
  induction bs with
  | nil => rfl
  | cons b _ ih =>
      simp only [List.foldl_cons]
      rw [BitVec.getLsbD_zero]
      exact ih

private theorem foldl_unitVec16_getLsbD (u : BitVec 16) (idx : Fin 16) :
    ∀ (bs : List (Fin 16)), bs.Nodup →
      ∀ (init : BitVec 16),
        (bs.foldl (fun acc b => if u.getLsbD b.val then acc ^^^ unitVec16 b else acc) init).getLsbD idx.val =
          (init.getLsbD idx.val ^^ (if idx ∈ bs then u.getLsbD idx.val else false))
  | [], _, init => by
      simp
  | b :: rest, hNd, init => by
      rw [List.nodup_cons] at hNd
      simp only [List.foldl_cons]
      have ih := foldl_unitVec16_getLsbD u idx rest hNd.2
        (if u.getLsbD b.val then init ^^^ unitVec16 b else init)
      rw [ih]
      have hInit' :
          (if u.getLsbD b.val then init ^^^ unitVec16 b else init).getLsbD idx.val =
            (init.getLsbD idx.val ^^ (if idx = b then u.getLsbD idx.val else false)) := by
        cases hub : u.getLsbD b.val
        · simp only [Bool.false_eq_true, ↓reduceIte]
          by_cases hEq : idx = b
          · subst hEq; rw [hub]; simp
          · simp [hEq]
        · simp only [↓reduceIte, BitVec.getLsbD_xor, unitVec16_getLsbD]
          by_cases hEq : idx = b
          · subst hEq; rw [hub]; simp
          · simp [hEq]
      rw [hInit']
      by_cases hEq : idx = b
      · subst hEq
        simp [hNd.1]
      · simp only [List.mem_cons, hEq, false_or, ↓reduceIte]
        cases init.getLsbD idx.val <;> cases (if idx ∈ rest then u.getLsbD idx.val else false) <;> rfl

theorem mapBasisU16_unitVec16 (u : BitVec 16) :
    mapBasisU16 unitVec16 u = u := by
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  let idx : Fin 16 := ⟨i, hi⟩
  unfold mapBasisU16
  have h := foldl_unitVec16_getLsbD u idx (List.finRange 16) (List.nodup_finRange 16) 0#16
  have hMem : idx ∈ List.finRange 16 := List.mem_finRange idx
  simpa [idx, hMem] using h

theorem linear16_eq_id_of_units (L : BitVec 16 → BitVec 16)
    (hZero : L 0#16 = 0#16)
    (hXor : ∀ a b : BitVec 16, L (a ^^^ b) = L a ^^^ L b)
    (hUnits : ∀ b : Fin 16, L (unitVec16 b) = unitVec16 b)
    (u : BitVec 16) :
    L u = u := by
  have hLin : ∀ (bs : List (Fin 16)) (acc : BitVec 16),
      L (bs.foldl (fun a b => if u.getLsbD b.val then a ^^^ unitVec16 b else a) acc) =
        bs.foldl (fun a b => if u.getLsbD b.val then a ^^^ unitVec16 b else a) (L acc) := by
    intro bs
    induction bs with
    | nil => intro _; rfl
    | cons b _ ih =>
        intro acc
        simp only [List.foldl_cons]
        rw [ih]
        cases u.getLsbD b.val
        · simp
        · simp [hXor, hUnits b]
  have h := hLin (List.finRange 16) 0#16
  rw [hZero] at h
  change L (mapBasisU16 unitVec16 u) = mapBasisU16 unitVec16 u at h
  rw [mapBasisU16_unitVec16] at h
  exact h

private def extractFullPivs (w : BitVec 64) : BitVec 16 :=
  bitVecOfFn 16 (fun j => w.getLsbD (kD4FullRrefPiv j))

private theorem extractFullPivs_xor (a b : BitVec 64) :
    extractFullPivs (a ^^^ b) = extractFullPivs a ^^^ extractFullPivs b := by
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  unfold extractFullPivs
  rw [BitVec.getLsbD_xor, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn]
  simp [hi]

theorem evalParentCode_kD4Rows_leftInv (u : BitVec 16) :
    mapBasisU16 kD4FullRrefU (extractFullPivs (evalParentCode kD4Rows u)) = u := by
  apply linear16_eq_id_of_units (fun v => mapBasisU16 kD4FullRrefU (extractFullPivs (evalParentCode kD4Rows v)))
  · decide
  · intro a b
    rw [evalParentCode_xor, extractFullPivs_xor, mapBasisU16_xor]
  · decide

theorem evalParentCode_kD4Rows_injective {u1 u2 : BitVec 16}
    (hEq : evalParentCode kD4Rows u1 = evalParentCode kD4Rows u2) :
    u1 = u2 := by
  have := congrArg (fun w => mapBasisU16 kD4FullRrefU (extractFullPivs w)) hEq
  simpa [evalParentCode_kD4Rows_leftInv] using this

/-- Coordinate self-difference operator `(I + L_g)(u) = u ^^^ d4UnsignedMapU16 g u` on `BitVec 16`. -/
def selfDiffMapU16 (g : Fin 8) (u : BitVec 16) : BitVec 16 :=
  u ^^^ d4UnsignedMapU16 g u

theorem selfDiffMapU16_xor (g : Fin 8) (u1 u2 : BitVec 16) :
    selfDiffMapU16 g (u1 ^^^ u2) = selfDiffMapU16 g u1 ^^^ selfDiffMapU16 g u2 := by
  unfold selfDiffMapU16
  rw [d4UnsignedMapU16_xor]
  exact bv_xor_four u1 u2 (d4UnsignedMapU16 g u1) (d4UnsignedMapU16 g u2)

theorem selfDiffMapU16_zero (u : BitVec 16) :
    selfDiffMapU16 ⟨0, by decide⟩ u = 0#16 := by
  have hId : u ^^^ selfDiffMapU16 ⟨0, by decide⟩ u = u := by
    apply linear16_eq_id_of_units (fun v => v ^^^ selfDiffMapU16 ⟨0, by decide⟩ v)
    · decide
    · intro a b
      rw [selfDiffMapU16_xor]
      exact bv_xor_four a b (selfDiffMapU16 ⟨0, by decide⟩ a) (selfDiffMapU16 ⟨0, by decide⟩ b)
    · decide
  calc
    selfDiffMapU16 ⟨0, by decide⟩ u
        = (u ^^^ u) ^^^ selfDiffMapU16 ⟨0, by decide⟩ u := by rw [bv_xor_self, bv_zero_xor]
    _ = u ^^^ (u ^^^ selfDiffMapU16 ⟨0, by decide⟩ u) := bv_xor_assoc _ _ _
    _ = u ^^^ u := by rw [hId]
    _ = 0#16 := bv_xor_self u

theorem selfDiffMapU16_decomp (g : Fin 8) (u : BitVec 16) :
    mapBasisU16 (kD4SelfLeftInv g) (selfDiffMapU16 g u) ^^^
      mapBasisU16 (kD4SelfFreeLift g) (u &&& kD4SelfFreeMask g) = u := by
  apply linear16_eq_id_of_units
    (fun v =>
      mapBasisU16 (kD4SelfLeftInv g) (selfDiffMapU16 g v) ^^^
      mapBasisU16 (kD4SelfFreeLift g) (v &&& kD4SelfFreeMask g))
  · revert g; decide
  · intro a b
    have hAndXor : (a ^^^ b) &&& kD4SelfFreeMask g = (a &&& kD4SelfFreeMask g) ^^^ (b &&& kD4SelfFreeMask g) := by
      apply BitVec.eq_of_getLsbD_eq
      intro i _
      rw [BitVec.getLsbD_and, BitVec.getLsbD_xor, BitVec.getLsbD_xor, BitVec.getLsbD_and, BitVec.getLsbD_and]
      cases a.getLsbD i <;> cases b.getLsbD i <;> cases (kD4SelfFreeMask g).getLsbD i <;> rfl
    rw [selfDiffMapU16_xor, mapBasisU16_xor, hAndXor, mapBasisU16_xor]
    apply BitVec.eq_of_getLsbD_eq
    intro i _
    rw [BitVec.getLsbD_xor, BitVec.getLsbD_xor, BitVec.getLsbD_xor,
        BitVec.getLsbD_xor, BitVec.getLsbD_xor, BitVec.getLsbD_xor]
    cases (mapBasisU16 (kD4SelfLeftInv g) (selfDiffMapU16 g a)).getLsbD i <;>
      cases (mapBasisU16 (kD4SelfLeftInv g) (selfDiffMapU16 g b)).getLsbD i <;>
      cases (mapBasisU16 (kD4SelfFreeLift g) (a &&& kD4SelfFreeMask g)).getLsbD i <;>
      cases (mapBasisU16 (kD4SelfFreeLift g) (b &&& kD4SelfFreeMask g)).getLsbD i <;> rfl
  · revert g; decide

private def packColsFin (k : Nat) (cols : Fin k → Nat) (u : BitVec 16) : Fin (2 ^ k) :=
  (bitVecOfFn k (fun j => u.getLsbD (cols j))).toFin

private theorem mask_eq_of_packColsFin {k : Nat} (cols : Fin k → Nat) (mask : BitVec 16)
    (hCover : ∀ i : Fin 16, mask.getLsbD i.val = true →
      (List.finRange k).any (fun j => cols j == i.val) = true)
    (u1 u2 : BitVec 16)
    (hPack : packColsFin k cols u1 = packColsFin k cols u2) :
    u1 &&& mask = u2 &&& mask := by
  have hBv : bitVecOfFn k (fun j => u1.getLsbD (cols j)) =
      bitVecOfFn k (fun j => u2.getLsbD (cols j)) := by
    exact congrArg BitVec.ofFin hPack
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  rw [BitVec.getLsbD_and, BitVec.getLsbD_and]
  cases hm : mask.getLsbD i
  · simp
  · have hAny := hCover ⟨i, hi⟩ hm
    rw [List.any_eq_true] at hAny
    rcases hAny with ⟨j, _, hjeq⟩
    have hjCol : cols j = i := beq_iff_eq.1 hjeq
    have hBit := congrArg (fun v => v.getLsbD j.val) hBv
    rw [getLsbD_bitVecOfFn, getLsbD_bitVecOfFn] at hBit
    simp only [j.isLt, ↓reduceDIte, hjCol] at hBit
    rw [hBit]

private def freeCols_e830 : Fin 6 → Nat
  | ⟨0, _⟩ => 4 | ⟨1, _⟩ => 5 | ⟨2, _⟩ => 11 | ⟨3, _⟩ => 13 | ⟨4, _⟩ => 14 | _ => 15

private def freeCols_ec3d : Fin 10 → Nat
  | ⟨0, _⟩ => 0 | ⟨1, _⟩ => 2 | ⟨2, _⟩ => 3 | ⟨3, _⟩ => 4 | ⟨4, _⟩ => 5
  | ⟨5, _⟩ => 10 | ⟨6, _⟩ => 11 | ⟨7, _⟩ => 13 | ⟨8, _⟩ => 14 | _ => 15

private def freeCols_ec3e : Fin 10 → Nat
  | ⟨0, _⟩ => 1 | ⟨1, _⟩ => 2 | ⟨2, _⟩ => 3 | ⟨3, _⟩ => 4 | ⟨4, _⟩ => 5
  | ⟨5, _⟩ => 10 | ⟨6, _⟩ => 11 | ⟨7, _⟩ => 13 | ⟨8, _⟩ => 14 | _ => 15

private def freeCols_fd34 : Fin 10 → Nat
  | ⟨0, _⟩ => 2 | ⟨1, _⟩ => 4 | ⟨2, _⟩ => 5 | ⟨3, _⟩ => 8 | ⟨4, _⟩ => 10
  | ⟨5, _⟩ => 11 | ⟨6, _⟩ => 12 | ⟨7, _⟩ => 13 | ⟨8, _⟩ => 14 | _ => 15

/-- Maximum solution count per `D4 × {±1}` state `st : Fin 16` for any `uDiff notin {0, 0x8000}`:
    `0` for `st % 8 = 0`, `64` for `st % 8 in {1, 3}`, `1024` for `st % 8 in {2, 4, 5, 6, 7}`
    (summing across all `16` states to `10,496 = kD4MaxSelfOrbitUpper`). -/
def d4StateSelfCap (st : Fin 16) : Nat :=
  match st.val % 8 with
  | 0 => 0
  | 1 | 3 => 64
  | _ => 1024

theorem sum_d4StateSelfCap :
    sumFinNat d4StateSelfCap = kD4MaxSelfOrbitUpper := by
  decide

theorem d4_state_self_solutions_le (st : Fin 16) (uDiff : BitVec 16)
    (hNe0 : uDiff ≠ 0#16) (hNeInv : uDiff ≠ 0x8000#16)
    (sols : List (BitVec 16)) (hNd : sols.Nodup)
    (hSols : ∀ u ∈ sols,
      d4SignedAction (evalParentCode kD4Rows u) st = evalParentCode kD4Rows (u ^^^ uDiff)) :
    sols.length ≤ d4StateSelfCap st := by
  let g : Fin 8 := ⟨st.val % 8, by omega⟩
  let target : BitVec 16 := if st.val / 8 == 1 then uDiff ^^^ 0x8000#16 else uDiff
  have hSolsLin : ∀ u ∈ sols, selfDiffMapU16 g u = target := by
    intro u hu
    have h1 := hSols u hu
    rw [d4SignedAction_evalParentCode] at h1
    have h2 := evalParentCode_kD4Rows_injective h1
    unfold selfDiffMapU16 g target
    by_cases hinv : (st.val / 8 == 1) = true
    · simp only [hinv, ↓reduceIte] at h2 ⊢
      -- `h2 : d4UnsignedMapU16 g u ^^^ 0x8000 = u ^^^ uDiff`
      calc
        u ^^^ d4UnsignedMapU16 ⟨st.val % 8, by omega⟩ u
            = u ^^^ ((d4UnsignedMapU16 ⟨st.val % 8, by omega⟩ u ^^^ 0x8000#16) ^^^ 0x8000#16) := by
                rw [bv_xor_assoc, bv_xor_self, bv_xor_zero]
        _ = u ^^^ ((u ^^^ uDiff) ^^^ 0x8000#16) := by rw [h2]
        _ = ((u ^^^ u) ^^^ uDiff) ^^^ 0x8000#16 := by rw [← bv_xor_assoc, ← bv_xor_assoc]
        _ = uDiff ^^^ 0x8000#16 := by rw [bv_xor_self, bv_zero_xor]
    · simp only [hinv, Bool.false_eq_true, ↓reduceIte] at h2 ⊢
      calc
        u ^^^ d4UnsignedMapU16 ⟨st.val % 8, by omega⟩ u
            = u ^^^ (u ^^^ uDiff) := by rw [h2]
        _ = (u ^^^ u) ^^^ uDiff := (bv_xor_assoc _ _ _).symm
        _ = uDiff := by rw [bv_xor_self, bv_zero_xor]
  rcases gEq : g with ⟨gv, hgv⟩
  have hgvEq : st.val % 8 = gv := congrArg Fin.val gEq
  unfold d4StateSelfCap
  rw [hgvEq]
  match gv with
  | 0 =>
      cases sols with
      | nil => simp
      | cons u0 _ =>
          exfalso
          have h0 := hSolsLin u0 List.mem_cons_self
          rw [gEq, selfDiffMapU16_zero u0] at h0
          unfold target at h0
          by_cases hinv : (st.val / 8 == 1) = true
          · simp only [hinv, ↓reduceIte] at h0
            apply hNeInv
            calc
              uDiff = (uDiff ^^^ 0x8000#16) ^^^ 0x8000#16 := by
                rw [bv_xor_assoc, bv_xor_self, bv_xor_zero]
              _ = 0#16 ^^^ 0x8000#16 := by rw [← h0]
              _ = 0x8000#16 := bv_zero_xor _
          · simp only [hinv, Bool.false_eq_true, ↓reduceIte] at h0
            exact hNe0 h0.symm
  | 1 =>
      apply nodup_length_le_of_inj_fin sols hNd (packColsFin 6 freeCols_e830)
      intro a ha b hb hPack
      have hMask := mask_eq_of_packColsFin freeCols_e830 0xe830#16 (by decide) a b hPack
      have hDa := selfDiffMapU16_decomp ⟨1, hgv⟩ a
      have hDb := selfDiffMapU16_decomp ⟨1, hgv⟩ b
      have hSa := hSolsLin a ha; rw [gEq] at hSa
      have hSb := hSolsLin b hb; rw [gEq] at hSb
      have hFm : kD4SelfFreeMask ⟨1, hgv⟩ = 0xe830#16 := rfl
      rw [hSa, hFm] at hDa; rw [hSb, hFm, ← hMask] at hDb
      exact hDa.symm.trans hDb
  | 2 =>
      apply nodup_length_le_of_inj_fin sols hNd (packColsFin 10 freeCols_ec3d)
      intro a ha b hb hPack
      have hMask := mask_eq_of_packColsFin freeCols_ec3d 0xec3d#16 (by decide) a b hPack
      have hDa := selfDiffMapU16_decomp ⟨2, hgv⟩ a
      have hDb := selfDiffMapU16_decomp ⟨2, hgv⟩ b
      have hSa := hSolsLin a ha; rw [gEq] at hSa
      have hSb := hSolsLin b hb; rw [gEq] at hSb
      have hFm : kD4SelfFreeMask ⟨2, hgv⟩ = 0xec3d#16 := rfl
      rw [hSa, hFm] at hDa; rw [hSb, hFm, ← hMask] at hDb
      exact hDa.symm.trans hDb
  | 3 =>
      apply nodup_length_le_of_inj_fin sols hNd (packColsFin 6 freeCols_e830)
      intro a ha b hb hPack
      have hMask := mask_eq_of_packColsFin freeCols_e830 0xe830#16 (by decide) a b hPack
      have hDa := selfDiffMapU16_decomp ⟨3, hgv⟩ a
      have hDb := selfDiffMapU16_decomp ⟨3, hgv⟩ b
      have hSa := hSolsLin a ha; rw [gEq] at hSa
      have hSb := hSolsLin b hb; rw [gEq] at hSb
      have hFm : kD4SelfFreeMask ⟨3, hgv⟩ = 0xe830#16 := rfl
      rw [hSa, hFm] at hDa; rw [hSb, hFm, ← hMask] at hDb
      exact hDa.symm.trans hDb
  | 4 =>
      apply nodup_length_le_of_inj_fin sols hNd (packColsFin 10 freeCols_ec3e)
      intro a ha b hb hPack
      have hMask := mask_eq_of_packColsFin freeCols_ec3e 0xec3e#16 (by decide) a b hPack
      have hDa := selfDiffMapU16_decomp ⟨4, hgv⟩ a
      have hDb := selfDiffMapU16_decomp ⟨4, hgv⟩ b
      have hSa := hSolsLin a ha; rw [gEq] at hSa
      have hSb := hSolsLin b hb; rw [gEq] at hSb
      have hFm : kD4SelfFreeMask ⟨4, hgv⟩ = 0xec3e#16 := rfl
      rw [hSa, hFm] at hDa; rw [hSb, hFm, ← hMask] at hDb
      exact hDa.symm.trans hDb
  | 5 =>
      apply nodup_length_le_of_inj_fin sols hNd (packColsFin 10 freeCols_fd34)
      intro a ha b hb hPack
      have hMask := mask_eq_of_packColsFin freeCols_fd34 0xfd34#16 (by decide) a b hPack
      have hDa := selfDiffMapU16_decomp ⟨5, hgv⟩ a
      have hDb := selfDiffMapU16_decomp ⟨5, hgv⟩ b
      have hSa := hSolsLin a ha; rw [gEq] at hSa
      have hSb := hSolsLin b hb; rw [gEq] at hSb
      have hFm : kD4SelfFreeMask ⟨5, hgv⟩ = 0xfd34#16 := rfl
      rw [hSa, hFm] at hDa; rw [hSb, hFm, ← hMask] at hDb
      exact hDa.symm.trans hDb
  | 6 =>
      apply nodup_length_le_of_inj_fin sols hNd (packColsFin 10 freeCols_ec3e)
      intro a ha b hb hPack
      have hMask := mask_eq_of_packColsFin freeCols_ec3e 0xec3e#16 (by decide) a b hPack
      have hDa := selfDiffMapU16_decomp ⟨6, hgv⟩ a
      have hDb := selfDiffMapU16_decomp ⟨6, hgv⟩ b
      have hSa := hSolsLin a ha; rw [gEq] at hSa
      have hSb := hSolsLin b hb; rw [gEq] at hSb
      have hFm : kD4SelfFreeMask ⟨6, hgv⟩ = 0xec3e#16 := rfl
      rw [hSa, hFm] at hDa; rw [hSb, hFm, ← hMask] at hDb
      exact hDa.symm.trans hDb
  | 7 =>
      apply nodup_length_le_of_inj_fin sols hNd (packColsFin 10 freeCols_fd34)
      intro a ha b hb hPack
      have hMask := mask_eq_of_packColsFin freeCols_fd34 0xfd34#16 (by decide) a b hPack
      have hDa := selfDiffMapU16_decomp ⟨7, hgv⟩ a
      have hDb := selfDiffMapU16_decomp ⟨7, hgv⟩ b
      have hSa := hSolsLin a ha; rw [gEq] at hSa
      have hSb := hSolsLin b hb; rw [gEq] at hSb
      have hFm : kD4SelfFreeMask ⟨7, hgv⟩ = 0xfd34#16 := rfl
      rw [hSa, hFm] at hDa; rw [hSb, hFm, ← hMask] at hDb
      exact hDa.symm.trans hDb
  | _ + 8 => omega

theorem d4_all_states_self_solutions_le (uDiff : BitVec 16)
    (hNe0 : uDiff ≠ 0#16) (hNeInv : uDiff ≠ 0x8000#16)
    (sols : List (BitVec 16)) (hNd : sols.Nodup)
    (hSols : ∀ u ∈ sols,
      ∃ st : Fin 16, d4SignedAction (evalParentCode kD4Rows u) st = evalParentCode kD4Rows (u ^^^ uDiff)) :
    sols.length ≤ kD4MaxSelfOrbitUpper := by
  let matchSt (st : Fin 16) (u : BitVec 16) : Bool :=
    d4SignedAction (evalParentCode kD4Rows u) st == evalParentCode kD4Rows (u ^^^ uDiff)
  have hFilterNd : ∀ (st : Fin 16) (l : List (BitVec 16)), l.Nodup → (l.filter (matchSt st)).Nodup := by
    intro st l
    induction l with
    | nil => intro _; exact List.Pairwise.nil
    | cons _ xs ih =>
        intro h
        rw [List.nodup_cons] at h
        simp only [List.filter_cons]
        split
        · rw [List.nodup_cons]
          refine ⟨?_, ih h.2⟩
          intro hm
          rw [List.mem_filter] at hm
          exact h.1 hm.1
        · exact ih h.2
  have hCap : ∀ st : Fin 16, (sols.filter (matchSt st)).length ≤ d4StateSelfCap st := by
    intro st
    apply d4_state_self_solutions_le st uDiff hNe0 hNeInv _ (hFilterNd st sols hNd)
    intro u hu
    rw [List.mem_filter] at hu
    exact beq_iff_eq.1 hu.2
  have hPt : ∀ u ∈ sols,
      1 ≤ sumFinNat (fun st : Fin 16 => if matchSt st u then 1 else 0) := by
    intro u hu
    rcases hSols u hu with ⟨st0, hst0⟩
    unfold sumFinNat
    have hMem : st0 ∈ List.finRange 16 := List.mem_finRange st0
    have hNd1 : ([st0] : List (Fin 16)).Nodup := by
      rw [List.nodup_cons]; exact ⟨by simp, List.Pairwise.nil⟩
    have hSub := foldl_add_nat_le_of_nodup_subset
      (fun st : Fin 16 => if matchSt st u then 1 else 0)
      hNd1 (List.nodup_finRange 16)
      (fun x hx => by simp at hx; subst hx; exact hMem)
    have hOne : [st0].foldl (fun acc st => acc + (if matchSt st u then 1 else 0)) 0 = 1 := by
      have hTrue : matchSt st0 u = true := beq_iff_eq.2 hst0
      simp [hTrue]
    dsimp only at hSub hOne ⊢
    omega
  have hSwap :
      ∀ (l : List (BitVec 16)),
        (∀ u ∈ l, 1 ≤ sumFinNat (fun st : Fin 16 => if matchSt st u then 1 else 0)) →
        l.length ≤ sumFinNat (fun st : Fin 16 => (l.filter (matchSt st)).length) := by
    intro l
    induction l with
    | nil =>
        intro _
        simp
    | cons x xs ih =>
        intro hAll
        have hx := hAll x List.mem_cons_self
        have ih' := ih (fun u hu => hAll u (List.mem_cons.2 (Or.inr hu)))
        have hStep :
            sumFinNat (fun st : Fin 16 => ((x :: xs).filter (matchSt st)).length) =
              sumFinNat (fun st : Fin 16 => if matchSt st x then 1 else 0) +
              sumFinNat (fun st : Fin 16 => (xs.filter (matchSt st)).length) := by
          rw [← sumFinNat_add]
          congr 1
          funext st
          simp only [List.filter_cons]
          cases matchSt st x <;> simp [Nat.add_comm]
        simp only [List.length_cons]
        omega
  calc
    sols.length ≤ sumFinNat (fun st : Fin 16 => (sols.filter (matchSt st)).length) := hSwap sols hPt
    _ ≤ sumFinNat d4StateSelfCap := sumFinNat_le _ _ hCap
    _ = kD4MaxSelfOrbitUpper := sum_d4StateSelfCap

/-! ### 4. All `25 / 25` `4 × 4` Crops (`d_min = 0`) vs All `6 / 6` `3 × 8` & `8 × 3` Strips (`d_min = 2`) -/

private theorem ker_4x4_all_25 :
    ∀ (x0 y0 : Fin 5),
      let u := kD4Ker4x4Witness ⟨y0.val * 5 + x0.val, by omega⟩
      u ≠ 0#16 ∧
      u ≠ 0x8000#16 ∧
      (evalParentCode kD4Rows u) &&& rectMask8 x0.val y0.val 4 4 = 0#64 := by
  decide

private def extractStripPivs (s : Fin 6) (w : BitVec 64) : BitVec 16 :=
  bitVecOfFn 16 (fun j => w.getLsbD (kD4Strip3x8RrefPiv s j))

private theorem extractStripPivs_xor (s : Fin 6) (a b : BitVec 64) :
    extractStripPivs s (a ^^^ b) = extractStripPivs s a ^^^ extractStripPivs s b := by
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  unfold extractStripPivs
  rw [BitVec.getLsbD_xor, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn, getLsbD_bitVecOfFn]
  simp [hi]

private theorem strip3x8_leftInv (s : Fin 6) (u : BitVec 16) :
    mapBasisU16 (kD4Strip3x8RrefU s)
      (extractStripPivs s ((evalParentCode kD4Rows u) &&& rectMask8 0 s.val 8 3)) = u := by
  apply linear16_eq_id_of_units
    (fun v => mapBasisU16 (kD4Strip3x8RrefU s)
      (extractStripPivs s ((evalParentCode kD4Rows v) &&& rectMask8 0 s.val 8 3)))
  · revert s; decide
  · intro a b
    have hAndXor :
        (evalParentCode kD4Rows a ^^^ evalParentCode kD4Rows b) &&& rectMask8 0 s.val 8 3 =
          ((evalParentCode kD4Rows a) &&& rectMask8 0 s.val 8 3) ^^^
          ((evalParentCode kD4Rows b) &&& rectMask8 0 s.val 8 3) := by
      apply BitVec.eq_of_getLsbD_eq
      intro i _
      rw [BitVec.getLsbD_and, BitVec.getLsbD_xor, BitVec.getLsbD_xor,
          BitVec.getLsbD_and, BitVec.getLsbD_and]
      cases (evalParentCode kD4Rows a).getLsbD i <;>
        cases (evalParentCode kD4Rows b).getLsbD i <;>
        cases (rectMask8 0 s.val 8 3).getLsbD i <;> rfl
    rw [evalParentCode_xor, hAndXor, extractStripPivs_xor, mapBasisU16_xor]
  · revert s; decide

set_option maxRecDepth 4096 in
private theorem strip3x8_rref_rows_weight_ge_2 :
    ∀ (s : Fin 6) (j : Fin 16),
      2 ≤ bitVecPopcount ((evalParentCode kD4Rows (kD4Strip3x8RrefU s j)) &&& rectMask8 0 s.val 8 3) := by
  decide

private theorem strip3x8_pivs_adj_strict_mono :
    ∀ (s : Fin 6) (j : Fin 15),
      kD4Strip3x8RrefPiv s ⟨j.val, by omega⟩ < kD4Strip3x8RrefPiv s ⟨j.val + 1, by omega⟩ ∧
      kD4Strip3x8RrefPiv s ⟨15, by decide⟩ < 64 := by
  decide

private theorem strip3x8_pivs_lt_of_lt (s : Fin 6) :
    ∀ {a b : Nat} (hb : b < 16) (hab : a < b),
      kD4Strip3x8RrefPiv s ⟨a, by omega⟩ < kD4Strip3x8RrefPiv s ⟨b, hb⟩ := by
  intro a b
  induction b with
  | zero => intro _ hab; omega
  | succ b' ih =>
      intro hb hab
      have hStep := (strip3x8_pivs_adj_strict_mono s ⟨b', by omega⟩).1
      dsimp only at hStep
      by_cases ha : a = b'
      · subst ha; exact hStep
      · have hlt : a < b' := by omega
        exact Nat.lt_trans (ih (by omega) hlt) hStep

private theorem strip3x8_pivs_valid (s : Fin 6) (j : Fin 16) :
    kD4Strip3x8RrefPiv s j < 64 := by
  have h15 := (strip3x8_pivs_adj_strict_mono s ⟨0, by decide⟩).2
  by_cases hj15 : j.val = 15
  · have hjeq : j = ⟨15, by decide⟩ := Fin.ext hj15
    rw [hjeq]; exact h15
  · have hlt : j.val < 15 := by omega
    exact Nat.lt_trans (strip3x8_pivs_lt_of_lt s (by decide) hlt) h15

private theorem strip3x8_pivs_distinct (s : Fin 6) {j1 j2 : Fin 16} (hne : j1 ≠ j2) :
    kD4Strip3x8RrefPiv s j1 ≠ kD4Strip3x8RrefPiv s j2 := by
  have hvNe : j1.val ≠ j2.val := fun h => hne (Fin.ext h)
  by_cases hlt : j1.val < j2.val
  · have h1 : kD4Strip3x8RrefPiv s j1 < kD4Strip3x8RrefPiv s j2 :=
      strip3x8_pivs_lt_of_lt s j2.isLt hlt
    omega
  · have hgt : j2.val < j1.val := by omega
    have h2 : kD4Strip3x8RrefPiv s j2 < kD4Strip3x8RrefPiv s j1 :=
      strip3x8_pivs_lt_of_lt s j1.isLt hgt
    omega

private theorem mapBasisU16_unitVec (basisU : Fin 16 → BitVec 16) (j : Fin 16) :
    mapBasisU16 basisU (unitVec16 j) = basisU j := by
  unfold mapBasisU16
  suffices ∀ (bs : List (Fin 16)), bs.Nodup →
      ∀ (acc : BitVec 16),
        bs.foldl (fun a b => if (unitVec16 j).getLsbD b.val then a ^^^ basisU b else a) acc =
          if j ∈ bs then acc ^^^ basisU j else acc by
    have h := this (List.finRange 16) (List.nodup_finRange 16) 0#16
    have hMem : j ∈ List.finRange 16 := List.mem_finRange j
    rw [h]
    simp only [hMem, ↓reduceIte]
    exact bv_zero_xor (basisU j)
  intro bs
  induction bs with
  | nil => intro _ _; simp
  | cons b rest ih =>
      intro hNd acc
      rw [List.nodup_cons] at hNd
      simp only [List.foldl_cons]
      rw [unitVec16_getLsbD j b]
      by_cases hbj : b = j
      · rw [decide_eq_true hbj]
        subst hbj
        simp only [↓reduceIte]
        rw [ih hNd.2 (acc ^^^ basisU b)]
        have h1 : b ∈ b :: rest := List.mem_cons_self
        simp only [hNd.1, h1, ↓reduceIte]
      · rw [decide_eq_false hbj]
        simp only [Bool.false_eq_true, ↓reduceIte]
        rw [ih hNd.2 acc]
        have hjb : j ≠ b := fun h => hbj h.symm
        have hNotMem : (j ∈ b :: rest) ↔ (j ∈ rest) := by simp [List.mem_cons, hjb]
        by_cases hMem : j ∈ rest <;> simp [hNotMem, hMem]

private theorem popcount_ge_two_of_two_set_bits (w : BitVec 64) (p1 p2 : Fin 64)
    (hne : p1 ≠ p2) (h1 : w.getLsbD p1.val = true) (h2 : w.getLsbD p2.val = true) :
    2 ≤ bitVecPopcount w := by
  rw [bitVecPopcount_eq_sumFinNat]
  unfold sumFinNat
  have hNd : ([p1, p2] : List (Fin 64)).Nodup := by
    rw [List.nodup_cons]
    refine ⟨by simp [hne], ?_⟩
    rw [List.nodup_cons]
    exact ⟨by simp, List.Pairwise.nil⟩
  have hLe := foldl_add_nat_le_of_nodup_subset
    (fun i : Fin 64 => if w.getLsbD i.val then 1 else 0)
    hNd (List.nodup_finRange 64) (fun x _ => List.mem_finRange x)
  have hTwo : ([p1, p2] : List (Fin 64)).foldl
      (fun acc i => acc + (if w.getLsbD i.val then 1 else 0)) 0 = 2 := by
    simp [h1, h2]
  dsimp only at hLe hTwo ⊢
  omega

private theorem exists_set_bit_of_ne_zero16 (c : BitVec 16) (hne : c ≠ 0#16) :
    ∃ j : Fin 16, c.getLsbD j.val = true := by
  exact Classical.byContradiction (fun hNone => by
    apply hne
    apply BitVec.eq_of_getLsbD_eq
    intro i hi
    rw [BitVec.getLsbD_zero]
    cases hci : c.getLsbD i
    · rfl
    · exact absurd ⟨⟨i, hi⟩, hci⟩ hNone)

theorem strip3x8_horiz_weight_ge_2 (s : Fin 6) (u : BitVec 16) (hNe : u ≠ 0#16) :
    2 ≤ bitVecPopcount ((evalParentCode kD4Rows u) &&& rectMask8 0 s.val 8 3) := by
  let W := (evalParentCode kD4Rows u) &&& rectMask8 0 s.val 8 3
  let c := extractStripPivs s W
  have hRec : mapBasisU16 (kD4Strip3x8RrefU s) c = u := strip3x8_leftInv s u
  have hcNe : c ≠ 0#16 := by
    intro hc0
    rw [hc0, mapBasisU16_zero] at hRec
    exact hNe hRec.symm
  rcases exists_set_bit_of_ne_zero16 c hcNe with ⟨j0, hj0⟩
  by_cases hSingle : c = unitVec16 j0
  · rw [hSingle, mapBasisU16_unitVec] at hRec
    subst hRec
    exact strip3x8_rref_rows_weight_ge_2 s j0
  · have hOther : ∃ j1 : Fin 16, j1 ≠ j0 ∧ c.getLsbD j1.val = true := by
      exact Classical.byContradiction (fun hNo => by
        apply hSingle
        apply BitVec.eq_of_getLsbD_eq
        intro i hi
        let idx : Fin 16 := ⟨i, hi⟩
        have hu0 : (unitVec16 j0).getLsbD idx.val = decide (idx = j0) := unitVec16_getLsbD j0 idx
        change c.getLsbD idx.val = (unitVec16 j0).getLsbD idx.val
        rw [hu0]
        by_cases hEq : idx = j0
        · subst hEq; simp [hj0]
        · simp only [hEq, decide_false]
          cases hci : c.getLsbD idx.val
          · rfl
          · exact absurd ⟨idx, hEq, hci⟩ hNo)
    rcases hOther with ⟨j1, hj1Ne, hj1⟩
    have hP0 : W.getLsbD (kD4Strip3x8RrefPiv s j0) = true := by
      unfold c extractStripPivs at hj0
      rw [getLsbD_bitVecOfFn] at hj0
      simpa [j0.isLt] using hj0
    have hP1 : W.getLsbD (kD4Strip3x8RrefPiv s j1) = true := by
      unfold c extractStripPivs at hj1
      rw [getLsbD_bitVecOfFn] at hj1
      simpa [j1.isLt] using hj1
    let p0 : Fin 64 := ⟨kD4Strip3x8RrefPiv s j0, strip3x8_pivs_valid s j0⟩
    let p1 : Fin 64 := ⟨kD4Strip3x8RrefPiv s j1, strip3x8_pivs_valid s j1⟩
    have hpNe : p0 ≠ p1 := fun h => strip3x8_pivs_distinct s (Ne.symm hj1Ne) (congrArg Fin.val h)
    exact popcount_ge_two_of_two_set_bits W p0 p1 hpNe hP0 hP1

set_option maxRecDepth 4096 in
private theorem strip3x8_horiz_witness_exact :
    ∀ s : Fin 6,
      kD4Strip3x8Weight2Witness s ≠ 0#16 ∧
      bitVecPopcount
        ((evalParentCode kD4Rows (kD4Strip3x8Weight2Witness s)) &&& rectMask8 0 s.val 8 3) = 2 := by
  decide

set_option maxRecDepth 4096 in
private theorem rotMask8_vert_strip_eq_horiz :
    ∀ s : Fin 6, rotMask8 (rectMask8 s.val 0 3 8) = rectMask8 0 s.val 8 3 := by
  decide

private theorem rotMask8_quad_id (w : BitVec 64) :
    rotMask8 (rotMask8 (rotMask8 (rotMask8 w))) = w := by
  apply BitVec.eq_of_getLsbD_eq
  intro i hi
  let dst0 : Fin 64 := ⟨i, hi⟩
  let dst1 := rotCell8 (rotCell8 (rotCell8 dst0))
  let dst2 := rotCell8 (rotCell8 (rotCell8 dst1))
  let dst3 := rotCell8 (rotCell8 (rotCell8 dst2))
  let dst4 := rotCell8 (rotCell8 (rotCell8 dst3))
  have h1 : (rotMask8 (rotMask8 (rotMask8 (rotMask8 w)))).getLsbD dst0.val =
      (rotMask8 (rotMask8 (rotMask8 w))).getLsbD dst1.val := by
    unfold rotMask8; rw [getLsbD_bitVecOfFn]; simp [dst0.isLt, dst1]
  have h2 : (rotMask8 (rotMask8 (rotMask8 w))).getLsbD dst1.val =
      (rotMask8 (rotMask8 w)).getLsbD dst2.val := by
    unfold rotMask8; rw [getLsbD_bitVecOfFn]; simp [dst1.isLt, dst2]
  have h3 : (rotMask8 (rotMask8 w)).getLsbD dst2.val =
      (rotMask8 w).getLsbD dst3.val := by
    unfold rotMask8; rw [getLsbD_bitVecOfFn]; simp [dst2.isLt, dst3]
  have h4 : (rotMask8 w).getLsbD dst3.val = w.getLsbD dst4.val := by
    unfold rotMask8; rw [getLsbD_bitVecOfFn]; simp [dst3.isLt, dst4]
  have hDst4 : dst4 = dst0 := by
    dsimp only [dst4, dst3, dst2, dst1]
    rw [rotCell8_quad, rotCell8_quad, rotCell8_quad]
  rw [h1, h2, h3, h4, hDst4]

private theorem rotBasisU16_quad_id (u : BitVec 16) :
    mapBasisU16 kD4RotBasisU16
      (mapBasisU16 kD4RotBasisU16
        (mapBasisU16 kD4RotBasisU16
          (mapBasisU16 kD4RotBasisU16 u))) = u := by
  apply evalParentCode_kD4Rows_injective
  rw [← rotMask8_evalParentCode, ← rotMask8_evalParentCode,
      ← rotMask8_evalParentCode, ← rotMask8_evalParentCode,
      rotMask8_quad_id]

theorem strip8x3_vert_weight_ge_2 (s : Fin 6) (u : BitVec 16) (hNe : u ≠ 0#16) :
    2 ≤ bitVecPopcount ((evalParentCode kD4Rows u) &&& rectMask8 s.val 0 3 8) := by
  let uRot := mapBasisU16 kD4RotBasisU16 u
  have huRotNe : uRot ≠ 0#16 := by
    intro h0
    have h4 := rotBasisU16_quad_id u
    change mapBasisU16 kD4RotBasisU16 (mapBasisU16 kD4RotBasisU16 (mapBasisU16 kD4RotBasisU16 uRot)) = u at h4
    rw [h0, mapBasisU16_zero, mapBasisU16_zero, mapBasisU16_zero] at h4
    exact hNe h4.symm
  have hPop :
      bitVecPopcount ((evalParentCode kD4Rows u) &&& rectMask8 s.val 0 3 8) =
        bitVecPopcount ((evalParentCode kD4Rows uRot) &&& rectMask8 0 s.val 8 3) := by
    rw [← bitVecPopcount_rotMask8 ((evalParentCode kD4Rows u) &&& rectMask8 s.val 0 3 8),
        rotMask8_and, rotMask8_evalParentCode, rotMask8_vert_strip_eq_horiz]
  rw [hPop]
  exact strip3x8_horiz_weight_ge_2 s uRot huRotNe

private theorem strip8x3_vert_witness_exact (s : Fin 6) :
    ∃ u : BitVec 16,
      u ≠ 0#16 ∧
      bitVecPopcount ((evalParentCode kD4Rows u) &&& rectMask8 s.val 0 3 8) = 2 := by
  let wHoriz := kD4Strip3x8Weight2Witness s
  let u := mapBasisU16 kD4RotBasisU16
    (mapBasisU16 kD4RotBasisU16 (mapBasisU16 kD4RotBasisU16 wHoriz))
  have hW := strip3x8_horiz_witness_exact s
  have huRot : mapBasisU16 kD4RotBasisU16 u = wHoriz := rotBasisU16_quad_id wHoriz
  have huNe : u ≠ 0#16 := by
    intro h0
    rw [h0, mapBasisU16_zero] at huRot
    exact hW.1 huRot.symm
  have hPop :
      bitVecPopcount ((evalParentCode kD4Rows u) &&& rectMask8 s.val 0 3 8) =
        bitVecPopcount ((evalParentCode kD4Rows wHoriz) &&& rectMask8 0 s.val 8 3) := by
    rw [← bitVecPopcount_rotMask8 ((evalParentCode kD4Rows u) &&& rectMask8 s.val 0 3 8),
        rotMask8_and, rotMask8_evalParentCode, huRot, rotMask8_vert_strip_eq_horiz]
  exact ⟨u, huNe, hPop.trans hW.2⟩

/-- Theorem 04: Exact parent-code injectivity (`|E| = 65,536`), `D4 × {±1}` self-orbit collision
    upper bound `<= 10,496 < 51,712`, universal `d_min = 0` on all `25 / 25` `4 × 4` coarse crops
    via `E \ {0, ~0}` kernel witnesses, and sharp `d_min = 2` on all `6 / 6` horizontal `3 × 8`
    strips and all `6 / 6` vertical `8 × 3` strips. -/
theorem d4_crop_4x4_zero_vs_3x8_two :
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
           ((evalParentCode kD4Rows u2) &&& rectMask8 x0 0 3 8)) = 2)) := by
  have hAndXor64 : ∀ (a b m : BitVec 64), (a &&& m) ^^^ (b &&& m) = (a ^^^ b) &&& m := by
    intro a b m
    apply BitVec.eq_of_getLsbD_eq
    intro i _
    rw [BitVec.getLsbD_xor, BitVec.getLsbD_and, BitVec.getLsbD_and,
        BitVec.getLsbD_and, BitVec.getLsbD_xor]
    cases a.getLsbD i <;> cases b.getLsbD i <;> cases m.getLsbD i <;> rfl
  have hXorNe0 : ∀ {u1 u2 : BitVec 16}, u1 ≠ u2 → u1 ^^^ u2 ≠ 0#16 := by
    intro u1 u2 hNe h0
    apply hNe
    calc
      u1 = u1 ^^^ (u2 ^^^ u2) := by rw [bv_xor_self, bv_xor_zero]
      _ = (u1 ^^^ u2) ^^^ u2 := (bv_xor_assoc _ _ _).symm
      _ = 0#16 ^^^ u2 := by rw [h0]
      _ = u2 := bv_zero_xor _
  have hAndZero64 : ∀ (v m : BitVec 64), v ^^^ (0#64 &&& m) = v := by
    intro v m
    have hz : 0#64 &&& m = 0#64 := by
      apply BitVec.eq_of_getLsbD_eq
      intro i _; rw [BitVec.getLsbD_and, BitVec.getLsbD_zero]; rfl
    rw [hz, bv_xor_zero]
  refine ⟨fun _ _ => evalParentCode_kD4Rows_injective,
          fun uDiff sols h0 hInv hNd hS => d4_all_states_self_solutions_le uDiff h0 hInv sols hNd hS,
          ?_, ?_, ?_⟩
  · intro x0 y0 hx0 hy0
    have hK := ker_4x4_all_25 ⟨x0, hx0⟩ ⟨y0, hy0⟩
    dsimp only at hK
    let u := kD4Ker4x4Witness ⟨y0 * 5 + x0, by omega⟩
    have hE0 : evalParentCode kD4Rows 0#16 = 0#64 := by decide
    have hEInv : evalParentCode kD4Rows 0x8000#16 = 0xffffffffffffffff#64 := by decide
    refine ⟨u, hK.1, hK.2.1, ?_, ?_, hK.2.2⟩
    · intro heq; exact hK.1 (evalParentCode_kD4Rows_injective (heq.trans hE0.symm))
    · intro heq; exact hK.2.1 (evalParentCode_kD4Rows_injective (heq.trans hEInv.symm))
  · intro y0 hy0
    let s : Fin 6 := ⟨y0, hy0⟩
    refine ⟨?_, ?_⟩
    · intro u1 u2 hNe
      rw [hAndXor64, ← evalParentCode_xor]
      exact strip3x8_horiz_weight_ge_2 s (u1 ^^^ u2) (hXorNe0 hNe)
    · have hW := strip3x8_horiz_witness_exact s
      refine ⟨kD4Strip3x8Weight2Witness s, 0#16, hW.1, ?_⟩
      have hZ : evalParentCode kD4Rows 0#16 = 0#64 := by decide
      rw [hZ, hAndZero64]
      exact hW.2
  · intro x0 hx0
    let s : Fin 6 := ⟨x0, hx0⟩
    refine ⟨?_, ?_⟩
    · intro u1 u2 hNe
      rw [hAndXor64, ← evalParentCode_xor]
      exact strip8x3_vert_weight_ge_2 s (u1 ^^^ u2) (hXorNe0 hNe)
    · rcases strip8x3_vert_witness_exact s with ⟨u, huNe, huW⟩
      refine ⟨u, 0#16, huNe, ?_⟩
      have hZ : evalParentCode kD4Rows 0#16 = 0#64 := by decide
      rw [hZ, hAndZero64]
      exact huW

end CaracalBounds
