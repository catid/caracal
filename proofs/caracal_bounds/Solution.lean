/-
  Solution.lean
  Binds all 13 machine-checked `CaracalBounds` public theorem constants (`01..13`) directly to the
  definition-only `Challenge` propositions, enforcing kernel definitional equality (`isDefEq`)
  on every theorem statement.
-/

import Challenge
import CaracalBounds

namespace Solution

theorem sol_01_d4_grid_action_group : Challenge.stmt_01_d4_grid_action_group := by
  exact @CaracalBounds.d4_grid_action_group

theorem sol_02_d4_tiebreak_deterministic : Challenge.stmt_02_d4_tiebreak_deterministic := by
  exact @CaracalBounds.d4_tiebreak_deterministic

theorem sol_03_translate_intersection_occlusion : Challenge.stmt_03_translate_intersection_occlusion := by
  exact @CaracalBounds.translate_intersection_occlusion

theorem sol_04_d4_crop_4x4_zero_vs_3x8_two : Challenge.stmt_04_d4_crop_4x4_zero_vs_3x8_two := by
  exact @CaracalBounds.d4_crop_4x4_zero_vs_3x8_two

theorem sol_05_asym_d4_lohi_exact_no_overflow : Challenge.stmt_05_asym_d4_lohi_exact_no_overflow := by
  exact @CaracalBounds.asym_d4_lohi_exact_no_overflow

theorem sol_06_joint_pip_walsh_cell_l1_bound : Challenge.stmt_06_joint_pip_walsh_cell_l1_bound := by
  exact @CaracalBounds.joint_pip_walsh_cell_l1_bound

theorem sol_07_joint_pip_fwht_int16_safe : Challenge.stmt_07_joint_pip_fwht_int16_safe := by
  exact @CaracalBounds.joint_pip_fwht_int16_safe

theorem sol_08_vtc_mir_inv_prior_debit_exact : Challenge.stmt_08_vtc_mir_inv_prior_debit_exact := by
  exact @CaracalBounds.vtc_mir_inv_prior_debit_exact

theorem sol_09_vtc_h0_union_bound_pfa : Challenge.stmt_09_vtc_h0_union_bound_pfa := by
  exact @CaracalBounds.vtc_h0_union_bound_pfa

theorem sol_10_ms_prefix_2d_no_row_wrap : Challenge.stmt_10_ms_prefix_2d_no_row_wrap := by
  exact @CaracalBounds.ms_prefix_2d_no_row_wrap

theorem sol_11_ms_walsh_pip_identity_and_pmax : Challenge.stmt_11_ms_walsh_pip_identity_and_pmax := by
  exact @CaracalBounds.ms_walsh_pip_identity_and_pmax

theorem sol_12_ms_rem_ub_suffix_pruning_exact : Challenge.stmt_12_ms_rem_ub_suffix_pruning_exact := by
  exact @CaracalBounds.ms_rem_ub_suffix_pruning_exact

theorem sol_13_zhang_iac_homography_orthogonality : Challenge.stmt_13_zhang_iac_homography_orthogonality := by
  exact @CaracalBounds.zhang_iac_homography_orthogonality


theorem sol_14_sparse_albedo_farfield_contrast_gain : Challenge.stmt_14_sparse_albedo_farfield_contrast_gain := by
  exact @CaracalBounds.sparse_albedo_farfield_contrast_gain

theorem sol_15_debruijn_gf8_3x3_dihedral_unique_torus_injectivity : Challenge.stmt_15_debruijn_gf8_3x3_dihedral_unique_torus_injectivity := by
  exact @CaracalBounds.debruijn_gf8_3x3_dihedral_unique_torus_injectivity

theorem sol_16_golden_angle_concentric_16ring_scale_coverage : Challenge.stmt_16_golden_angle_concentric_16ring_scale_coverage := by
  exact @CaracalBounds.golden_angle_concentric_16ring_scale_coverage


theorem sol_17_sc2_multi_window_consensus_and_sphere_packing_bound : Challenge.stmt_17_sc2_multi_window_consensus_and_sphere_packing_bound := by
  exact @CaracalBounds.sc2_multi_window_consensus_and_sphere_packing_bound

end Solution
