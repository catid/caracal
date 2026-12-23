/-
  CaracalBounds/Calibration.lean
  Pillar F (Theorem 13):
    13. `zhang_iac_homography_orthogonality`: Exact denominator-cleared algebraic foundation for
        `CARACAL_1.0`'s built-in Zhang (2000) planar-homography camera calibration:
        (a) exact adjugate-intrinsics inversion `adj(K) * (K * r) = (fx * fy * d) * r` for arbitrary
            upper-triangular pinhole intrinsics `(fx, skew, cx, fy, cy, d)`,
        (b) Zhang's two linear Image-of-the-Absolute-Conic (`B = adj(K)^T * adj(K)`) homography
            constraints (`h1^T B h2 = 0` and `h1^T B h1 = h2^T B h2`) for scaled homography columns
            `h1 = s * K * r1`, `h2 = s * K * r2` whenever `r1 · r2 = 0` and `||r1||^2 = ||r2||^2`,
        (c) symmetry and strict positive-definiteness of `B` (`h^T B h >= 0`, and `h^T B h > 0` for all
            `h != 0` whenever `fx != 0, fy != 0, d != 0`).
-/

import CaracalBounds.Defs
import CaracalBounds.Fixtures

namespace CaracalBounds

theorem applyKAdjInt_scale (K : PinholeKInt) (s : Int) (h : Vec3Int) :
    applyKAdjInt K (vec3Scale s h) = vec3Scale s (applyKAdjInt K h) := by
  unfold applyKAdjInt vec3Scale
  dsimp only
  congr 1
  · calc
      K.fy * K.d * (s * h.x) - K.skew * K.d * (s * h.y) + (K.skew * K.cy - K.cx * K.fy) * (s * h.z)
          = s * (K.fy * K.d * h.x) - s * (K.skew * K.d * h.y) + s * ((K.skew * K.cy - K.cx * K.fy) * h.z) := by
              have e1 : K.fy * K.d * (s * h.x) = s * (K.fy * K.d * h.x) := by ac_rfl
              have e2 : K.skew * K.d * (s * h.y) = s * (K.skew * K.d * h.y) := by ac_rfl
              have e3 : (K.skew * K.cy - K.cx * K.fy) * (s * h.z) = s * ((K.skew * K.cy - K.cx * K.fy) * h.z) := by ac_rfl
              rw [e1, e2, e3]
      _ = s * (K.fy * K.d * h.x - K.skew * K.d * h.y + (K.skew * K.cy - K.cx * K.fy) * h.z) := by
              rw [Int.mul_add, Int.mul_sub]
  · calc
      K.fx * K.d * (s * h.y) - K.fx * K.cy * (s * h.z)
          = s * (K.fx * K.d * h.y) - s * (K.fx * K.cy * h.z) := by
              have e1 : K.fx * K.d * (s * h.y) = s * (K.fx * K.d * h.y) := by ac_rfl
              have e2 : K.fx * K.cy * (s * h.z) = s * (K.fx * K.cy * h.z) := by ac_rfl
              rw [e1, e2]
      _ = s * (K.fx * K.d * h.y - K.fx * K.cy * h.z) := (Int.mul_sub _ _ _).symm
  · ac_rfl

theorem applyKAdjInt_applyKInt (K : PinholeKInt) (r : Vec3Int) :
    applyKAdjInt K (applyKInt K r) = vec3Scale (K.fx * K.fy * K.d) r := by
  unfold applyKAdjInt applyKInt vec3Scale
  dsimp only
  congr 1
  · have t1 : K.fy * K.d * (K.fx * r.x + K.skew * r.y + K.cx * r.z) =
        (K.fx * K.fy * K.d * r.x) + (K.fy * K.d * K.skew * r.y) + (K.fy * K.d * K.cx * r.z) := by
      rw [Int.mul_add, Int.mul_add]
      have a1 : K.fy * K.d * (K.fx * r.x) = K.fx * K.fy * K.d * r.x := by ac_rfl
      have a2 : K.fy * K.d * (K.skew * r.y) = K.fy * K.d * K.skew * r.y := by ac_rfl
      have a3 : K.fy * K.d * (K.cx * r.z) = K.fy * K.d * K.cx * r.z := by ac_rfl
      rw [a1, a2, a3]
    have t2 : K.skew * K.d * (K.fy * r.y + K.cy * r.z) =
        (K.fy * K.d * K.skew * r.y) + (K.skew * K.d * K.cy * r.z) := by
      rw [Int.mul_add]
      have b1 : K.skew * K.d * (K.fy * r.y) = K.fy * K.d * K.skew * r.y := by ac_rfl
      have b2 : K.skew * K.d * (K.cy * r.z) = K.skew * K.d * K.cy * r.z := by ac_rfl
      rw [b1, b2]
    have t3 : (K.skew * K.cy - K.cx * K.fy) * (K.d * r.z) =
        (K.skew * K.d * K.cy * r.z) - (K.fy * K.d * K.cx * r.z) := by
      rw [Int.sub_mul]
      have c1 : K.skew * K.cy * (K.d * r.z) = K.skew * K.d * K.cy * r.z := by ac_rfl
      have c2 : K.cx * K.fy * (K.d * r.z) = K.fy * K.d * K.cx * r.z := by ac_rfl
      rw [c1, c2]
    rw [t1, t2, t3]
    omega
  · rw [Int.mul_add]
    have d1 : K.fx * K.d * (K.fy * r.y) = K.fx * K.fy * K.d * r.y := by ac_rfl
    have d2 : K.fx * K.d * (K.cy * r.z) = K.fx * K.cy * (K.d * r.z) := by ac_rfl
    rw [d1, d2]
    omega
  · ac_rfl

theorem vec3Dot_scale_both (c : Int) (u v : Vec3Int) :
    vec3Dot (vec3Scale c u) (vec3Scale c v) = (c * c) * vec3Dot u v := by
  unfold vec3Dot vec3Scale
  dsimp only
  rw [Int.mul_add, Int.mul_add]
  have e1 : (c * u.x) * (c * v.x) = (c * c) * (u.x * v.x) := by ac_rfl
  have e2 : (c * u.y) * (c * v.y) = (c * c) * (u.y * v.y) := by ac_rfl
  have e3 : (c * u.z) * (c * v.z) = (c * c) * (u.z * v.z) := by ac_rfl
  rw [e1, e2, e3]

private theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  by_cases h : 0 ≤ a
  · exact Int.mul_nonneg h h
  · have hn : 0 ≤ -a := by omega
    have hEq : (-a) * (-a) = a * a := by rw [Int.neg_mul_neg]
    rw [← hEq]
    exact Int.mul_nonneg hn hn

private theorem int_sq_pos_of_ne_zero {a : Int} (hne : a ≠ 0) : 0 < a * a := by
  by_cases h : 0 < a
  · exact Int.mul_pos h h
  · have hn : 0 < -a := by omega
    have hEq : (-a) * (-a) = a * a := by rw [Int.neg_mul_neg]
    rw [← hEq]
    exact Int.mul_pos hn hn

private theorem int_mul_ne_zero {a b : Int} (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro h
  rcases Int.mul_eq_zero.1 h with h0 | h0
  · exact ha h0
  · exact hb h0

/-- Theorem 13: Zhang (2000) planar-homography Image-of-the-Absolute-Conic (`IAC`) orthogonality
    & equal-norm linear constraints (`h1^T B h2 = 0` and `h1^T B h1 = h2^T B h2`), exact adjugate
    inversion `adj(K) (K r) = (fx * fy * d) r`, symmetry, and strict positive-definiteness of `B`. -/
theorem zhang_iac_homography_orthogonality :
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
        0 < zhangIacBilin K h h)) := by
  refine ⟨applyKAdjInt_applyKInt, ?_, ?_, ?_⟩
  · intro K h1 h2
    unfold zhangIacBilin vec3Dot
    have c1 : (applyKAdjInt K h1).x * (applyKAdjInt K h2).x =
        (applyKAdjInt K h2).x * (applyKAdjInt K h1).x := Int.mul_comm _ _
    have c2 : (applyKAdjInt K h1).y * (applyKAdjInt K h2).y =
        (applyKAdjInt K h2).y * (applyKAdjInt K h1).y := Int.mul_comm _ _
    have c3 : (applyKAdjInt K h1).z * (applyKAdjInt K h2).z =
        (applyKAdjInt K h2).z * (applyKAdjInt K h1).z := Int.mul_comm _ _
    rw [c1, c2, c3]
  · intro K s r1 r2 hOrth hNorm
    dsimp only
    unfold zhangIacBilin
    rw [applyKAdjInt_scale, applyKAdjInt_scale,
        applyKAdjInt_applyKInt, applyKAdjInt_applyKInt]
    have hScaleComp : ∀ r : Vec3Int,
        vec3Scale s (vec3Scale (K.fx * K.fy * K.d) r) =
          vec3Scale (s * (K.fx * K.fy * K.d)) r := by
      intro r
      unfold vec3Scale
      simp [Int.mul_assoc]
    rw [hScaleComp r1, hScaleComp r2,
        vec3Dot_scale_both, vec3Dot_scale_both, vec3Dot_scale_both,
        hOrth, hNorm, Int.mul_zero]
    exact ⟨rfl, rfl⟩
  · intro K h
    unfold zhangIacBilin vec3Dot
    let w := applyKAdjInt K h
    change 0 ≤ w.x * w.x + w.y * w.y + w.z * w.z ∧ (K.fx ≠ 0 → K.fy ≠ 0 → K.d ≠ 0 → h ≠ { x := 0, y := 0, z := 0 } → 0 < w.x * w.x + w.y * w.y + w.z * w.z)
    have sx := int_sq_nonneg w.x
    have sy := int_sq_nonneg w.y
    have sz := int_sq_nonneg w.z
    refine ⟨by omega, ?_⟩
    intro hfx hfy hd hNe
    -- If `w = (0, 0, 0)`, back-substitute `z -> y -> x` to deduce `h = (0, 0, 0)`:
    by_cases hwz : w.z ≠ 0
    · have := int_sq_pos_of_ne_zero hwz; omega
    · have hwz0 : K.fx * K.fy * h.z = 0 := Classical.byContradiction (fun h => hwz h)
      have hfxFy : K.fx * K.fy ≠ 0 := int_mul_ne_zero hfx hfy
      have hhz0 : h.z = 0 := by
        rcases Int.mul_eq_zero.1 hwz0 with h0 | h0
        · exact absurd h0 hfxFy
        · exact h0
      by_cases hwy : w.y ≠ 0
      · have := int_sq_pos_of_ne_zero hwy; omega
      · have hwy0 : K.fx * K.d * h.y - K.fx * K.cy * h.z = 0 :=
          Classical.byContradiction (fun h => hwy h)
        rw [hhz0, Int.mul_zero, Int.sub_zero] at hwy0
        have hfxD : K.fx * K.d ≠ 0 := int_mul_ne_zero hfx hd
        have hhy0 : h.y = 0 := by
          rcases Int.mul_eq_zero.1 hwy0 with h0 | h0
          · exact absurd h0 hfxD
          · exact h0
        have hwxNe : w.x ≠ 0 := by
          intro hwx0
          change K.fy * K.d * h.x - K.skew * K.d * h.y + (K.skew * K.cy - K.cx * K.fy) * h.z = 0 at hwx0
          rw [hhy0, hhz0, Int.mul_zero, Int.mul_zero, Int.sub_zero, Int.add_zero] at hwx0
          have hfyD : K.fy * K.d ≠ 0 := int_mul_ne_zero hfy hd
          have hhx0 : h.x = 0 := by
            rcases Int.mul_eq_zero.1 hwx0 with h0 | h0
            · exact absurd h0 hfyD
            · exact h0
          apply hNe
          cases h; dsimp at hhx0 hhy0 hhz0; subst hhx0 hhy0 hhz0; rfl
        have := int_sq_pos_of_ne_zero hwxNe
        omega

end CaracalBounds
