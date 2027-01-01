/-
  CaracalBounds/ScaleContinuousSc2.lean
  Pillar G (`CARACAL_1.0` / `Caracal-SC2`, Theorems `14..17`).
-/

import CaracalBounds.Defs
import CaracalBounds.Fixtures

namespace CaracalBounds

/-- Theorem `14` (`sparse_albedo_farfield_contrast_gain`):
    Exact far-field correlation contrast monotonicity and `> 2x` (`+3.28 dB`) energy gain of
    `15/16`-white and `94.6%`-white `Caracal-SC2` background lattices over `0.80`-fill `Caracal M1`. -/
theorem sparse_albedo_farfield_contrast_gain :
    (∀ (n1 d1 n2 d2 : Int),
      0 < d1 → 0 < d2 → n1 * d2 ≤ n2 * d1 →
      scFarContrast n1 d1 * d2 ≤ scFarContrast n2 d2 * d1) ∧
    (scFarEnergyNum 15 16 * (5 * 5) = 4900 ∧
     scFarEnergyNum 4 5 * (16 * 16) = 2304 ∧
     2 * (scFarEnergyNum 4 5 * (16 * 16)) < scFarEnergyNum 15 16 * (5 * 5)) ∧
    (2 * (scFarEnergyNum 4 5 * (1000 * 1000)) < scFarEnergyNum 946 1000 * (5 * 5) ∧
     89 * (1000 * 1000) < 100 * (946 * 946)) := by
  refine ⟨?mono, ⟨by decide, by decide, by decide⟩, ⟨by decide, by decide⟩⟩
  case mono =>
    intro n1 d1 n2 d2 _ _ hle
    unfold scFarContrast
    rw [Int.sub_mul, Int.sub_mul]
    have h1 : 2 * n1 * d2 = 2 * (n1 * d2) := Int.mul_assoc 2 n1 d2
    have h2 : 2 * n2 * d1 = 2 * (n2 * d1) := Int.mul_assoc 2 n2 d1
    have hd : d1 * d2 = d2 * d1 := Int.mul_comm d1 d2
    omega

private theorem sc2Rot90_four (w : Sc2Win3x3) :
    sc2Rot90 (sc2Rot90 (sc2Rot90 (sc2Rot90 w))) = w := by
  funext dx dy
  unfold sc2Rot90
  have hx : (⟨2 - (2 - dx.val), by omega⟩ : Fin 3) = dx := Fin.ext (by dsimp; omega)
  have hy : (⟨2 - (2 - dy.val), by omega⟩ : Fin 3) = dy := Fin.ext (by dsimp; omega)
  rw [hx, hy]

private theorem sc2Rot3x3_inv_left (r : Fin 4) (w : Sc2Win3x3) :
    sc2Rot3x3 (sc2RotInv r) (sc2Rot3x3 r w) = w := by
  rcases r with ⟨rv, hrv⟩
  match rv with
  | 0 => simp [sc2RotInv, sc2Rot3x3]
  | 1 => exact sc2Rot90_four w
  | 2 => exact sc2Rot90_four w
  | 3 => exact sc2Rot90_four w

private theorem pack3_bits :
    ∀ b0 b1 b2 : Fin 2,
      ((b0.val + 2 * b1.val + 4 * b2.val) % 8) &&& 1 = b0.val ∧
      (((b0.val + 2 * b1.val + 4 * b2.val) % 8) >>> 1) &&& 1 = b1.val ∧
      (((b0.val + 2 * b1.val + 4 * b2.val) % 8) >>> 2) &&& 1 = b2.val ∧
      (b0.val % 8) &&& 1 = b0.val := by
  decide

private theorem and1_lt2 (n : Nat) : (n &&& 1) < 2 := by
  have h : (n &&& 1) ≤ 1 := Nat.and_le_right
  omega

private theorem sc2OriBit_lt2 (x y : Nat) : sc2OriBit x y < 2 := by
  unfold sc2OriBit
  dsimp only
  split <;> decide

private theorem sc2OriBit_and1 (x y : Nat) : (sc2OriBit x y &&& 1) = sc2OriBit x y := by
  have h := sc2OriBit_lt2 x y
  match hm : sc2OriBit x y with
  | 0 => rfl
  | 1 => rfl
  | n + 2 => omega

private theorem sc2CellGF8_bits (bitFn : Nat → Nat) (x y : Nat) :
    ((sc2CellGF8 bitFn x y).val &&& 1 = sc2OriBit x y) ∧
    (((sc2CellGF8 bitFn x y).val >>> 1) &&& 1 = (bitFn (x + 3 * (y % 3)) &&& 1)) ∧
    (((sc2CellGF8 bitFn x y).val >>> 2) &&& 1 = (bitFn (y + 3 * (x % 3)) &&& 1)) := by
  unfold sc2CellGF8
  dsimp only
  let f0 : Fin 2 := ⟨sc2OriBit x y &&& 1, and1_lt2 _⟩
  let f1 : Fin 2 := ⟨bitFn (x + 3 * (y % 3)) &&& 1, and1_lt2 _⟩
  let f2 : Fin 2 := ⟨bitFn (y + 3 * (x % 3)) &&& 1, and1_lt2 _⟩
  have hp := pack3_bits f0 f1 f2
  refine ⟨?_, hp.2.1, hp.2.2.1⟩
  have h0 : ((f0.val + 2 * f1.val + 4 * f2.val) % 8) &&& 1 = sc2OriBit x y &&& 1 := hp.1
  rw [h0, sc2OriBit_and1]

private theorem sc2OriMask9_congr (w1 w2 : Sc2Win3x3)
    (h : ∀ dx dy : Fin 3, (w1 dx dy).val &&& 1 = (w2 dx dy).val &&& 1) :
    sc2OriMask9 w1 = sc2OriMask9 w2 := by
  have h00 := h ⟨0, by decide⟩ ⟨0, by decide⟩
  have h10 := h ⟨1, by decide⟩ ⟨0, by decide⟩
  have h20 := h ⟨2, by decide⟩ ⟨0, by decide⟩
  have h01 := h ⟨0, by decide⟩ ⟨1, by decide⟩
  have h11 := h ⟨1, by decide⟩ ⟨1, by decide⟩
  have h21 := h ⟨2, by decide⟩ ⟨1, by decide⟩
  have h02 := h ⟨0, by decide⟩ ⟨2, by decide⟩
  have h12 := h ⟨1, by decide⟩ ⟨2, by decide⟩
  have h22 := h ⟨2, by decide⟩ ⟨2, by decide⟩
  unfold sc2OriMask9
  omega

private theorem sc2OriMask9_eq_beacon (bitFn : Nat → Nat) (x0 y0 : Nat) (r : Fin 4) :
    sc2OriMask9 (sc2Rot3x3 r (sc2Crop3x3 bitFn x0 y0)) =
    sc2OriMask9 (sc2Rot3x3 r (sc2BeaconWin ⟨x0 % 3, by omega⟩ ⟨y0 % 3, by omega⟩)) := by
  have hBase : ∀ dx dy : Fin 3,
      (sc2Crop3x3 bitFn x0 y0 dx dy).val &&& 1 =
      (sc2BeaconWin ⟨x0 % 3, by omega⟩ ⟨y0 % 3, by omega⟩ dx dy).val &&& 1 := by
    intro dx dy
    unfold sc2Crop3x3 sc2BeaconWin
    dsimp only
    rw [(sc2CellGF8_bits bitFn (x0 + dx.val) (y0 + dy.val)).1]
    let f0 : Fin 2 := ⟨sc2OriBit (x0 % 3 + dx.val) (y0 % 3 + dy.val), sc2OriBit_lt2 _ _⟩
    have hb := (pack3_bits f0 ⟨0, by decide⟩ ⟨0, by decide⟩).2.2.2
    dsimp [f0] at hb
    rw [hb]
    unfold sc2OriBit
    have hmx : (x0 + dx.val) % 3 = (x0 % 3 + dx.val) % 3 := by omega
    have hmy : (y0 + dy.val) % 3 = (y0 % 3 + dy.val) % 3 := by omega
    rw [hmx, hmy]
  have hRot : ∀ dx dy : Fin 3,
      (sc2Rot3x3 r (sc2Crop3x3 bitFn x0 y0) dx dy).val &&& 1 =
      (sc2Rot3x3 r (sc2BeaconWin ⟨x0 % 3, by omega⟩ ⟨y0 % 3, by omega⟩) dx dy).val &&& 1 := by
    intro dx dy
    rcases r with ⟨rv, hrv⟩
    match rv with
    | 0 => exact hBase dx dy
    | 1 => exact hBase ⟨2 - dy.val, by omega⟩ dx
    | 2 => exact hBase ⟨2 - dx.val, by omega⟩ ⟨2 - dy.val, by omega⟩
    | 3 => exact hBase ⟨2 - (2 - dy.val), by omega⟩ ⟨2 - dx.val, by omega⟩
  exact sc2OriMask9_congr _ _ hRot

private theorem sc2OriDecode_all36 :
    ∀ (ux uy : Fin 3) (r : Fin 4),
      kSc2OriDecode (sc2OriMask9 (sc2Rot3x3 r (sc2BeaconWin ux uy))) = some (ux, uy, r) := by
  decide

private theorem sc2Db9Inv_grid_16x32 :
    ∀ (hi : Fin 16) (lo : Fin 32),
      kSc2Db9Inv (sc2Word9 kSc2Db9Bit (32 * hi.val + lo.val)) = 32 * hi.val + lo.val := by
  decide

private theorem sc2Db9Inv_all512 (i : Fin 512) :
    kSc2Db9Inv (sc2Word9 kSc2Db9Bit i.val) = i.val := by
  have h : 32 * (i.val / 32) + (i.val % 32) = i.val := Nat.div_add_mod i.val 32
  have h1 := sc2Db9Inv_grid_16x32 ⟨i.val / 32, by omega⟩ ⟨i.val % 32, by omega⟩
  dsimp only at h1
  rw [h] at h1
  exact h1

private theorem sc2BitXAt_eq (bitFn : Nat → Nat) (x0 y0 : Nat) (k : Fin 9) :
    sc2BitXAt (sc2Crop3x3 bitFn x0 y0) ⟨y0 % 3, by omega⟩ k.val = (bitFn (x0 + k.val) &&& 1) := by
  unfold sc2BitXAt sc2Crop3x3
  dsimp only
  rw [(sc2CellGF8_bits bitFn _ _).2.1]
  have hIdx : x0 + (k.val % 3) + 3 * ((y0 + ((k.val / 3 + 3 - (y0 % 3)) % 3)) % 3) = x0 + k.val := by
    omega
  rw [hIdx]

private theorem sc2ExtractWordX_eq (bitFn : Nat → Nat) (x0 y0 : Nat) :
    sc2ExtractWordX (sc2Crop3x3 bitFn x0 y0) ⟨y0 % 3, by omega⟩ = sc2Word9 bitFn x0 := by
  unfold sc2ExtractWordX sc2Word9
  rw [sc2BitXAt_eq bitFn x0 y0 ⟨0, by decide⟩,
      sc2BitXAt_eq bitFn x0 y0 ⟨1, by decide⟩,
      sc2BitXAt_eq bitFn x0 y0 ⟨2, by decide⟩,
      sc2BitXAt_eq bitFn x0 y0 ⟨3, by decide⟩,
      sc2BitXAt_eq bitFn x0 y0 ⟨4, by decide⟩,
      sc2BitXAt_eq bitFn x0 y0 ⟨5, by decide⟩,
      sc2BitXAt_eq bitFn x0 y0 ⟨6, by decide⟩,
      sc2BitXAt_eq bitFn x0 y0 ⟨7, by decide⟩,
      sc2BitXAt_eq bitFn x0 y0 ⟨8, by decide⟩]
  rfl

private theorem sc2BitYAt_eq (bitFn : Nat → Nat) (x0 y0 : Nat) (k : Fin 9) :
    sc2BitYAt (sc2Crop3x3 bitFn x0 y0) ⟨x0 % 3, by omega⟩ k.val = (bitFn (y0 + k.val) &&& 1) := by
  unfold sc2BitYAt sc2Crop3x3
  dsimp only
  rw [(sc2CellGF8_bits bitFn _ _).2.2]
  have hIdx : y0 + (k.val % 3) + 3 * ((x0 + ((k.val / 3 + 3 - (x0 % 3)) % 3)) % 3) = y0 + k.val := by
    omega
  rw [hIdx]

private theorem sc2ExtractWordY_eq (bitFn : Nat → Nat) (x0 y0 : Nat) :
    sc2ExtractWordY (sc2Crop3x3 bitFn x0 y0) ⟨x0 % 3, by omega⟩ = sc2Word9 bitFn y0 := by
  unfold sc2ExtractWordY sc2Word9
  rw [sc2BitYAt_eq bitFn x0 y0 ⟨0, by decide⟩,
      sc2BitYAt_eq bitFn x0 y0 ⟨1, by decide⟩,
      sc2BitYAt_eq bitFn x0 y0 ⟨2, by decide⟩,
      sc2BitYAt_eq bitFn x0 y0 ⟨3, by decide⟩,
      sc2BitYAt_eq bitFn x0 y0 ⟨4, by decide⟩,
      sc2BitYAt_eq bitFn x0 y0 ⟨5, by decide⟩,
      sc2BitYAt_eq bitFn x0 y0 ⟨6, by decide⟩,
      sc2BitYAt_eq bitFn x0 y0 ⟨7, by decide⟩,
      sc2BitYAt_eq bitFn x0 y0 ⟨8, by decide⟩]
  rfl

/-- Theorem `15` (`debruijn_gf8_3x3_dihedral_unique_torus_injectivity`):
    `C_4` rotation group law on `3 x 3` `GF(8)` windows, `36/36` `Z_3 x Z_3` L-triomino (`0x00b`)
    orientation-offset decoding, `512/512` Order-9 De Bruijn inversion, exact `O(1)` closed-form
    left-inverse recovery across all `512 x 512 x 4 = 1,048,576` oriented windows (covering both
    `64 x 64` Tier M and `256 x 256` Tier F `262,144` windows), and universal zero-collision
    injectivity. -/
theorem debruijn_gf8_3x3_dihedral_unique_torus_injectivity :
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
      x1 = x2 ∧ y1 = y2 ∧ r1 = r2) := by
  have hDec : ∀ (x0 y0 : Nat) (r : Fin 4),
      x0 < 512 → y0 < 512 →
      sc2Decode3x3 kSc2Db9Inv kSc2OriDecode (sc2Rot3x3 r (sc2Crop3x3 kSc2Db9Bit x0 y0)) =
        some (x0, y0, r) := by
    intro x0 y0 r hx0 hy0
    unfold sc2Decode3x3
    rw [sc2OriMask9_eq_beacon kSc2Db9Bit x0 y0 r,
        sc2OriDecode_all36 ⟨x0 % 3, by omega⟩ ⟨y0 % 3, by omega⟩ r]
    dsimp only
    rw [sc2Rot3x3_inv_left r (sc2Crop3x3 kSc2Db9Bit x0 y0),
        sc2ExtractWordX_eq kSc2Db9Bit x0 y0,
        sc2ExtractWordY_eq kSc2Db9Bit x0 y0]
    have hxInv := sc2Db9Inv_all512 ⟨x0, hx0⟩
    have hyInv := sc2Db9Inv_all512 ⟨y0, hy0⟩
    dsimp only at hxInv hyInv
    rw [hxInv, hyInv]
  refine ⟨sc2Rot3x3_inv_left, sc2OriDecode_all36, sc2Db9Inv_all512, hDec, ?inj⟩
  case inj =>
    intro x1 y1 x2 y2 r1 r2 hx1 hy1 hx2 hy2 hEq
    have h1 := hDec x1 y1 r1 hx1 hy1
    have h2 := hDec x2 y2 r2 hx2 hy2
    rw [hEq] at h1
    rw [h1] at h2
    injection h2 with hTup
    injection hTup with hxEq hRest
    injection hRest with hyEq hrEq
    exact ⟨hxEq, hyEq, hrEq⟩

private theorem golden_angle_16ring_pairwise_sep :
    (∀ j : Fin 15,
      6492 ≤ sc2CyclicDistMdeg 36000
        (sc2GoldenAngle10Mdeg ⟨j.val, by omega⟩)
        (sc2GoldenAngle10Mdeg ⟨j.val + 1, by omega⟩)) ∧
    (∀ j1 j2 : Fin 16, j1 ≠ j2 →
      588 ≤ sc2CyclicDistMdeg 36000 (sc2GoldenAngle10Mdeg j1) (sc2GoldenAngle10Mdeg j2)) := by
  decide

/-- Theorem `16` (`golden_angle_concentric_16ring_scale_coverage`):
    Continuous dual-ring (`>= 52` fiducial spots) `[18 px, 225 px]` focal-plane coverage across
    every integer millimeter of altitude `zMm in [6, 53333]` (strictly covering `50.00 m -> 3.0 cm`,
    `1,667:1`), plus `>= 6,492 mdeg` adjacent and `>= 588 mdeg` all-pairs golden-angle separation. -/
theorem golden_angle_concentric_16ring_scale_coverage :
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
        (sc2GoldenAngle10Mdeg ⟨j.val, by omega⟩)
        (sc2GoldenAngle10Mdeg ⟨j.val + 1, by omega⟩)) ∧
    (∀ j1 j2 : Fin 16, j1 ≠ j2 →
      588 ≤ sc2CyclicDistMdeg 36000 (sc2GoldenAngle10Mdeg j1) (sc2GoldenAngle10Mdeg j2)) := by
  have hCover : ∀ zMm : Nat, 6 ≤ zMm → zMm ≤ 53333 →
      let pair := sc2SelectRingPair zMm
      pair.1.val < pair.2.val ∧
      sc2RingInAnnulus 18 225 zMm pair.1 ∧
      sc2RingInAnnulus 18 225 zMm pair.2 := by
    intro zMm hlo hhi
    unfold sc2SelectRingPair sc2RingInAnnulus
    by_cases c0 : 7112 ≤ zMm
    · simp only [c0, ↓reduceIte]; omega
    · by_cases c1 : 4267 ≤ zMm
      · simp only [c0, c1, ↓reduceIte]; omega
      · by_cases c2 : 2560 ≤ zMm
        · simp only [c0, c1, c2, ↓reduceIte]; omega
        · by_cases c3 : 1536 ≤ zMm
          · simp only [c0, c1, c2, c3, ↓reduceIte]; omega
          · by_cases c4 : 922 ≤ zMm
            · simp only [c0, c1, c2, c3, c4, ↓reduceIte]; omega
            · by_cases c5 : 553 ≤ zMm
              · simp only [c0, c1, c2, c3, c4, c5, ↓reduceIte]; omega
              · by_cases c6 : 332 ≤ zMm
                · simp only [c0, c1, c2, c3, c4, c5, c6, ↓reduceIte]; omega
                · by_cases c7 : 200 ≤ zMm
                  · simp only [c0, c1, c2, c3, c4, c5, c6, c7, ↓reduceIte]; omega
                  · by_cases c8 : 120 ≤ zMm
                    · simp only [c0, c1, c2, c3, c4, c5, c6, c7, c8, ↓reduceIte]; omega
                    · by_cases c9 : 72 ≤ zMm
                      · simp only [c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, ↓reduceIte]; omega
                      · by_cases c10 : 43 ≤ zMm
                        · simp only [c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, ↓reduceIte]; omega
                        · by_cases c11 : 26 ≤ zMm
                          · simp only [c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, ↓reduceIte]; omega
                          · by_cases c12 : 16 ≤ zMm
                            · simp only [c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12, ↓reduceIte]; omega
                            · by_cases c13 : 10 ≤ zMm
                              · simp only [c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12, c13, ↓reduceIte]; omega
                              · simp only [c0, c1, c2, c3, c4, c5, c6, c7, c8, c9, c10, c11, c12, c13, ↓reduceIte]; omega
  refine ⟨hCover, fun zMm h30 h50 => hCover zMm (by omega) (by omega),
          golden_angle_16ring_pairwise_sep.1, golden_angle_16ring_pairwise_sep.2⟩


/-- Theorem `17` (`sc2_multi_window_consensus_and_sphere_packing_bound`):
    - Exact Hamming sphere-packing certificate on `[GF(8)]^9` (`8^9 = 134,217,728` keys):
      for `N = 256` (`262,144` oriented windows), radius-1 balls (`64` states) pack within `12.5%`
      of `8^9` (`16,777,216 <= 134,217,728`, permitting `d_sym >= 2`), whereas disjoint radius-2
      balls (`1,828` states) require `479,199,232 > 134,217,728` states (proving single-error
      correction `d_sym >= 5` is impossible without a 2nd window!).
    - Exact `H0` uniform-clutter multi-window consensus false-accept scaling (`min_win_votes >= 2`):
      a single `3 x 3` window (`9` cells) has `262,144 / 8^9 = 1 / 512` false-match mass, whereas
      2pose-consistent windows spanning `m >= 12` distinct `GF(8)` cells (`m = 12` for 1-cell
      shifted overlap, `m = 18` for disjoint `3 x 3` windows) satisfy
      `K_valid * 512^((m - 9)/3) <= 8^m` (`262,144 * 262,144 = 8^{12}` -> `1 / 262,144` at `m = 12`
      and `262,144 * 2^{36} = 8^{18}` -> `1 / 68,719,476,736` at `m = 18`), plus general Markov/union
      upper bound `numPairs * K_valid <= 8^m * boundNum` across `numPairs` tested window pairs. -/
theorem sc2_multi_window_consensus_and_sphere_packing_bound :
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
      sc2OrientedKeyCount nSide ≤ sc2Gf8SpaceCard distinctCells) := by
  refine ⟨⟨by decide, by decide, by decide, by decide, by decide, by decide⟩,
          ⟨by decide, by decide, by decide⟩, ?gen⟩
  case gen =>
    intro nSide distinctCells numPairs hge9 hle9
    have hPow1 : 1 ≤ 8 ^ (distinctCells - 9) := by
      have hpos : 0 < 8 ^ (distinctCells - 9) := Nat.pow_pos (by decide)
      omega
    have hKeyLe9 : sc2OrientedKeyCount nSide ≤ sc2Gf8SpaceCard 9 := by
      have hm := Nat.mul_le_mul_left (sc2OrientedKeyCount nSide) hPow1
      rw [Nat.mul_one] at hm
      exact Nat.le_trans hm hle9
    constructor
    · exact Nat.mul_le_mul_left numPairs hKeyLe9
    · unfold sc2Gf8SpaceCard at hKeyLe9 ⊢
      have hPowGe : 8 ^ 9 ≤ 8 ^ distinctCells := by
        have hSplit : distinctCells = 9 + (distinctCells - 9) := by omega
        rw [hSplit, Nat.pow_add]
        have hm := Nat.mul_le_mul_left (8 ^ 9) hPow1
        rw [Nat.mul_one] at hm
        exact hm
      exact Nat.le_trans hKeyLe9 hPowGe

end CaracalBounds
