#!/usr/bin/env python3
"""Render the Caracal vs. open-source fiducial competitor comparison figure.

Reads either a shootout CSV (--csv) or the embedded verified single-core
Zen 5 shootout table measured against live Caracal, AprilTag 3.4.5,
STag HD15, and OpenCV 4.13.0 (ArUco, AprilTag, ChArUco).

Run with:
  python3 -B -W error::UserWarning scripts/plot_competitor_comparison.py
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, NullLocator
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUT = ROOT / "docs/images/10_caracal_competitor_comparison.png"

# Editorial light palette harmonized with Caracal & purrfec.com figures
INK = "#102D43"
SUB = "#425A6D"
MUTED = "#64748B"
GRID = "#DCE6EC"
FAIL_BG = "#FEF2F2"
FAIL_FG = "#B91C1C"

# Caracal accent family (teal / ocean — colorblind-safe)
C_CAR_PRIMARY = "#00776D"   # Deep teal (ARRAY16 / primary highlight)
C_CAR_SC2 = "#0284C7"       # Cerulean blue (SC2)
C_CAR_GRID = "#0D9488"      # Jade teal (GRID)
C_CAR_FAR = "#0369A1"       # Deep cobalt (FAR)
C_CAR_XR = "#059669"        # Emerald (XR Anchor)

# Competitor baseline tones (distinct warm / neutral contrast)
C_AT_D1 = "#D97706"         # AprilTag 3 dec=1 (amber)
C_AT_D2 = "#EA580C"         # AprilTag 3 dec=2 (burnt orange)
C_ARUCO = "#DC2626"         # OpenCV ArUco (crimson)
C_CV_AT = "#9A3412"         # OpenCV AprilTag (rust brown)
C_CHARUCO = "#7C3AED"       # OpenCV ChArUco (violet)
C_STAG = "#64748B"          # STag HD15 (cool slate)
C_AT_SINGLE = "#94A3B8"     # Single AprilTag 3 pad (light slate)

# Verified live single-core Zen 5 (9985WX, pinned CPU 24, GCC 13.3 -O3) table
VERIFIED_DATA: dict[tuple[str, str, str], dict[str, float]] = {
    ("A_Latency", "640x480_tilted_3D", "caracal_array16_max1"): {"recall_pct": 100.00, "p50_ms": 3.519, "med_pos_mm": 0.014, "p90_pos_mm": 0.038, "med_rot_deg": 0.005, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "caracal_sc2_max1"): {"recall_pct": 100.00, "p50_ms": 2.670, "med_pos_mm": 0.076, "p90_pos_mm": 0.148, "med_rot_deg": 0.017, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "caracal_far_max1"): {"recall_pct": 100.00, "p50_ms": 2.165, "med_pos_mm": 0.290, "p90_pos_mm": 0.332, "med_rot_deg": 0.015, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "caracal_grid_max1"): {"recall_pct": 100.00, "p50_ms": 2.814, "med_pos_mm": 0.265, "p90_pos_mm": 0.298, "med_rot_deg": 0.006, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "caracal_array16"): {"recall_pct": 100.00, "p50_ms": 8.511, "med_pos_mm": 0.014, "p90_pos_mm": 0.038, "med_rot_deg": 0.005, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "caracal_sc2"): {"recall_pct": 100.00, "p50_ms": 6.005, "med_pos_mm": 0.076, "p90_pos_mm": 0.148, "med_rot_deg": 0.017, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "caracal_far"): {"recall_pct": 100.00, "p50_ms": 11.704, "med_pos_mm": 0.290, "p90_pos_mm": 0.332, "med_rot_deg": 0.015, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "caracal_grid"): {"recall_pct": 100.00, "p50_ms": 14.155, "med_pos_mm": 0.265, "p90_pos_mm": 0.298, "med_rot_deg": 0.006, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "apriltag3_c_d2"): {"recall_pct": 100.00, "p50_ms": 3.914, "med_pos_mm": 1.097, "p90_pos_mm": 1.195, "med_rot_deg": 0.042, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "apriltag3_c_d1"): {"recall_pct": 100.00, "p50_ms": 17.370, "med_pos_mm": 1.099, "p90_pos_mm": 1.199, "med_rot_deg": 0.038, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "stag_cpp_hd15"): {"recall_pct": 98.44, "p50_ms": 4.078, "med_pos_mm": 1.371, "p90_pos_mm": 1.601, "med_rot_deg": 0.081, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "opencv_aruco"): {"recall_pct": 87.50, "p50_ms": 1.483, "med_pos_mm": 0.652, "p90_pos_mm": 0.882, "med_rot_deg": 0.088, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "opencv_apriltag"): {"recall_pct": 100.00, "p50_ms": 45.586, "med_pos_mm": 0.908, "p90_pos_mm": 0.991, "med_rot_deg": 0.059, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "opencv_charuco"): {"recall_pct": 100.00, "p50_ms": 2.396, "med_pos_mm": 1.110, "p90_pos_mm": 1.213, "med_rot_deg": 0.082, "fp_frames": 0, "crashes": 0},
    ("A_Latency", "640x480_tilted_3D", "caracal_xr_anchor"): {"recall_pct": 100.00, "p50_ms": 4.813, "med_pos_mm": 0.040, "p90_pos_mm": 0.095, "med_rot_deg": 0.015, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "caracal_far"): {"recall_pct": 100.00, "p50_ms": 9.566, "med_pos_mm": 0.319, "p90_pos_mm": 0.413, "med_rot_deg": 0.005, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "caracal_grid"): {"recall_pct": 100.00, "p50_ms": 12.164, "med_pos_mm": 0.227, "p90_pos_mm": 0.373, "med_rot_deg": 0.005, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "caracal_array16"): {"recall_pct": 1.56, "p50_ms": 32.677, "med_pos_mm": 0.578, "p90_pos_mm": 0.578, "med_rot_deg": 0.056, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "caracal_sc2"): {"recall_pct": 53.12, "p50_ms": 5.894, "med_pos_mm": 0.117, "p90_pos_mm": 0.307, "med_rot_deg": 0.013, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "apriltag3_c_d1"): {"recall_pct": 95.31, "p50_ms": 18.466, "med_pos_mm": 1.055, "p90_pos_mm": 1.106, "med_rot_deg": 0.068, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "apriltag3_c_d2"): {"recall_pct": 98.44, "p50_ms": 5.200, "med_pos_mm": 1.057, "p90_pos_mm": 1.114, "med_rot_deg": 0.069, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "stag_cpp_hd15"): {"recall_pct": 0.00, "p50_ms": 1.394, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "opencv_aruco"): {"recall_pct": 84.38, "p50_ms": 1.382, "med_pos_mm": 3.220, "p90_pos_mm": 16.450, "med_rot_deg": 0.404, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "opencv_apriltag"): {"recall_pct": 81.25, "p50_ms": 43.621, "med_pos_mm": 0.901, "p90_pos_mm": 1.023, "med_rot_deg": 0.056, "fp_frames": 0, "crashes": 0},
    ("B_GrazingTilt", "tilt_80deg", "opencv_charuco"): {"recall_pct": 32.81, "p50_ms": 1.946, "med_pos_mm": 3.496, "p90_pos_mm": 14.257, "med_rot_deg": 0.445, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "caracal_array16"): {"recall_pct": 100.00, "p50_ms": 8.177, "med_pos_mm": 0.222, "p90_pos_mm": 0.261, "med_rot_deg": 0.007, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "caracal_grid"): {"recall_pct": 100.00, "p50_ms": 17.027, "med_pos_mm": 1.220, "p90_pos_mm": 4.199, "med_rot_deg": 0.589, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "caracal_far"): {"recall_pct": 67.19, "p50_ms": 14.819, "med_pos_mm": 5.438, "p90_pos_mm": 21.125, "med_rot_deg": 0.753, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "caracal_xr_anchor"): {"recall_pct": 0.00, "p50_ms": 32.696, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "apriltag3_c_d1"): {"recall_pct": 0.00, "p50_ms": 16.613, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "stag_cpp_hd15"): {"recall_pct": 0.00, "p50_ms": 1.437, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "opencv_aruco"): {"recall_pct": 0.00, "p50_ms": 1.589, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "opencv_apriltag"): {"recall_pct": 0.00, "p50_ms": 43.777, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "hidden_corners_4", "opencv_charuco"): {"recall_pct": 100.00, "p50_ms": 2.369, "med_pos_mm": 1.122, "p90_pos_mm": 1.337, "med_rot_deg": 0.162, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "caracal_array16"): {"recall_pct": 100.00, "p50_ms": 7.073, "med_pos_mm": 0.700, "p90_pos_mm": 1.265, "med_rot_deg": 0.084, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "caracal_grid"): {"recall_pct": 100.00, "p50_ms": 10.524, "med_pos_mm": 0.865, "p90_pos_mm": 3.717, "med_rot_deg": 0.297, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "caracal_far"): {"recall_pct": 0.00, "p50_ms": 76.974, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "caracal_xr_anchor"): {"recall_pct": 100.00, "p50_ms": 4.385, "med_pos_mm": 0.076, "p90_pos_mm": 0.184, "med_rot_deg": 0.033, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "apriltag3_c_d1"): {"recall_pct": 0.00, "p50_ms": 16.998, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "stag_cpp_hd15"): {"recall_pct": 0.00, "p50_ms": 1.320, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "opencv_aruco"): {"recall_pct": 0.00, "p50_ms": 1.418, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "opencv_apriltag"): {"recall_pct": 0.00, "p50_ms": 41.824, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_50pct", "opencv_charuco"): {"recall_pct": 54.69, "p50_ms": 1.921, "med_pos_mm": 1.164, "p90_pos_mm": 1.382, "med_rot_deg": 0.134, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "caracal_array16"): {"recall_pct": 100.00, "p50_ms": 6.132, "med_pos_mm": 1.893, "p90_pos_mm": 3.908, "med_rot_deg": 0.240, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "caracal_grid"): {"recall_pct": 75.00, "p50_ms": 8.824, "med_pos_mm": 3.913, "p90_pos_mm": 12.752, "med_rot_deg": 0.977, "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "caracal_far"): {"recall_pct": 0.00, "p50_ms": 66.391, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "caracal_xr_anchor"): {"recall_pct": 0.00, "p50_ms": 21.270, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "apriltag3_c_d1"): {"recall_pct": 0.00, "p50_ms": 17.661, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "stag_cpp_hd15"): {"recall_pct": 0.00, "p50_ms": 1.250, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "opencv_aruco"): {"recall_pct": 0.00, "p50_ms": 1.340, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "opencv_apriltag"): {"recall_pct": 0.00, "p50_ms": 42.768, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("C_Occlusion", "halfplane_area_70pct", "opencv_charuco"): {"recall_pct": 0.00, "p50_ms": 1.608, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "caracal_grid"): {"recall_pct": 100.00, "p50_ms": 9.967, "med_pos_mm": 59.664, "p90_pos_mm": 96.747, "med_rot_deg": 1.890, "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "caracal_grid_blur"): {"recall_pct": 100.00, "p50_ms": 12.295, "med_pos_mm": 5.625, "p90_pos_mm": 7.912, "med_rot_deg": 0.838, "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "caracal_array16_blur"): {"recall_pct": 70.31, "p50_ms": 58.270, "med_pos_mm": 2.267, "p90_pos_mm": 12.974, "med_rot_deg": 1.885, "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "caracal_far"): {"recall_pct": 100.00, "p50_ms": 9.412, "med_pos_mm": 15.672, "p90_pos_mm": 32.663, "med_rot_deg": 1.342, "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "apriltag3_c_d1"): {"recall_pct": 0.00, "p50_ms": 40.717, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "apriltag3_c_d2"): {"recall_pct": 29.69, "p50_ms": 9.780, "med_pos_mm": 4.828, "p90_pos_mm": 7.189, "med_rot_deg": 1.631, "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "stag_cpp_hd15"): {"recall_pct": 0.00, "p50_ms": 4.111, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "opencv_aruco"): {"recall_pct": 95.31, "p50_ms": 6.692, "med_pos_mm": 71.235, "p90_pos_mm": 83.740, "med_rot_deg": 15.802, "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "opencv_apriltag"): {"recall_pct": 0.00, "p50_ms": 98.284, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("D_MotionBlur", "smear_40px", "opencv_charuco"): {"recall_pct": 0.00, "p50_ms": 6.959, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z50.00m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 7.633, "med_pos_mm": 79.361, "p90_pos_mm": 182.351, "med_rot_deg": 1.053, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z50.00m", "single_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 20.605, "med_pos_mm": 45.423, "p90_pos_mm": 54.118, "med_rot_deg": 0.263, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z50.00m", "nested3_apriltag3_pad"): {"recall_pct": 98.44, "p50_ms": 21.753, "med_pos_mm": 45.245, "p90_pos_mm": 51.209, "med_rot_deg": 0.221, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z50.00m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 23.196, "med_pos_mm": 55.770, "p90_pos_mm": 87.394, "med_rot_deg": 0.656, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z15.00m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 6.201, "med_pos_mm": 0.925, "p90_pos_mm": 2.199, "med_rot_deg": 0.050, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z15.00m", "single_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 18.110, "med_pos_mm": 13.111, "p90_pos_mm": 13.287, "med_rot_deg": 0.032, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z15.00m", "nested3_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 18.353, "med_pos_mm": 23.549, "p90_pos_mm": 54.059, "med_rot_deg": 1.447, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z15.00m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 20.489, "med_pos_mm": 102.399, "p90_pos_mm": 164.379, "med_rot_deg": 8.998, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z5.00m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 5.962, "med_pos_mm": 0.350, "p90_pos_mm": 0.525, "med_rot_deg": 0.009, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z5.00m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 16.455, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z5.00m", "nested3_apriltag3_pad"): {"recall_pct": 75.00, "p50_ms": 16.732, "med_pos_mm": 199.950, "p90_pos_mm": 220.243, "med_rot_deg": 14.610, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z5.00m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 18.329, "med_pos_mm": 151.478, "p90_pos_mm": 186.163, "med_rot_deg": 20.065, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z1.50m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 17.944, "med_pos_mm": 0.070, "p90_pos_mm": 0.242, "med_rot_deg": 0.032, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z1.50m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 20.395, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z1.50m", "nested3_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 17.535, "med_pos_mm": 1.501, "p90_pos_mm": 2.493, "med_rot_deg": 0.639, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z1.50m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 19.590, "med_pos_mm": 1.543, "p90_pos_mm": 2.676, "med_rot_deg": 0.641, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.50m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 11.245, "med_pos_mm": 0.009, "p90_pos_mm": 0.018, "med_rot_deg": 0.006, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.50m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 21.715, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.50m", "nested3_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 17.993, "med_pos_mm": 0.441, "p90_pos_mm": 0.462, "med_rot_deg": 0.088, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.50m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 19.422, "med_pos_mm": 0.443, "p90_pos_mm": 0.461, "med_rot_deg": 0.076, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.15m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 13.225, "med_pos_mm": 0.012, "p90_pos_mm": 0.034, "med_rot_deg": 0.028, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.15m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 21.063, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.15m", "nested3_apriltag3_pad"): {"recall_pct": 4.69, "p50_ms": 16.670, "med_pos_mm": 3.255, "p90_pos_mm": 3.428, "med_rot_deg": 4.588, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.15m", "recursive3_custom48_pad"): {"recall_pct": 4.69, "p50_ms": 17.890, "med_pos_mm": 3.268, "p90_pos_mm": 3.441, "med_rot_deg": 4.616, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.03m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 8.985, "med_pos_mm": 0.001, "p90_pos_mm": 0.001, "med_rot_deg": 0.008, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.03m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 20.671, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.03m", "nested3_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 20.941, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "on_axis_z0.03m", "recursive3_custom48_pad"): {"recall_pct": 0.00, "p50_ms": 22.564, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z50.00m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 7.908, "med_pos_mm": 96.696, "p90_pos_mm": 191.221, "med_rot_deg": 0.950, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z50.00m", "single_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 21.971, "med_pos_mm": 45.686, "p90_pos_mm": 52.752, "med_rot_deg": 0.227, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z50.00m", "nested3_apriltag3_pad"): {"recall_pct": 93.75, "p50_ms": 21.557, "med_pos_mm": 45.162, "p90_pos_mm": 55.504, "med_rot_deg": 0.225, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z50.00m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 23.034, "med_pos_mm": 50.116, "p90_pos_mm": 84.219, "med_rot_deg": 0.621, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z15.00m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 6.557, "med_pos_mm": 0.803, "p90_pos_mm": 2.378, "med_rot_deg": 0.043, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z15.00m", "single_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 18.434, "med_pos_mm": 13.182, "p90_pos_mm": 13.355, "med_rot_deg": 0.031, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z15.00m", "nested3_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 18.704, "med_pos_mm": 24.503, "p90_pos_mm": 52.481, "med_rot_deg": 1.333, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z15.00m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 19.911, "med_pos_mm": 107.085, "p90_pos_mm": 179.888, "med_rot_deg": 8.008, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z5.00m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 5.981, "med_pos_mm": 0.335, "p90_pos_mm": 0.490, "med_rot_deg": 0.010, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z5.00m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 16.080, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z5.00m", "nested3_apriltag3_pad"): {"recall_pct": 70.31, "p50_ms": 16.679, "med_pos_mm": 183.564, "p90_pos_mm": 246.300, "med_rot_deg": 13.782, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z5.00m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 18.277, "med_pos_mm": 114.118, "p90_pos_mm": 210.131, "med_rot_deg": 18.630, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z1.50m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 17.511, "med_pos_mm": 0.100, "p90_pos_mm": 0.277, "med_rot_deg": 0.034, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z1.50m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 19.636, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z1.50m", "nested3_apriltag3_pad"): {"recall_pct": 100.00, "p50_ms": 17.375, "med_pos_mm": 2.179, "p90_pos_mm": 4.509, "med_rot_deg": 0.482, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z1.50m", "recursive3_custom48_pad"): {"recall_pct": 100.00, "p50_ms": 19.369, "med_pos_mm": 1.869, "p90_pos_mm": 5.358, "med_rot_deg": 0.429, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.50m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 10.940, "med_pos_mm": 0.013, "p90_pos_mm": 0.031, "med_rot_deg": 0.011, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.50m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 20.950, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.50m", "nested3_apriltag3_pad"): {"recall_pct": 3.12, "p50_ms": 17.504, "med_pos_mm": 4.446, "p90_pos_mm": 5.915, "med_rot_deg": 1.053, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.50m", "recursive3_custom48_pad"): {"recall_pct": 3.12, "p50_ms": 18.929, "med_pos_mm": 4.461, "p90_pos_mm": 6.586, "med_rot_deg": 0.973, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.15m", "caracal_sc2_pad"): {"recall_pct": 100.00, "p50_ms": 13.588, "med_pos_mm": 0.016, "p90_pos_mm": 0.052, "med_rot_deg": 0.031, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.15m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 21.368, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.15m", "nested3_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 20.931, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.15m", "recursive3_custom48_pad"): {"recall_pct": 0.00, "p50_ms": 22.511, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.03m", "caracal_sc2_pad"): {"recall_pct": 98.44, "p50_ms": 7.727, "med_pos_mm": 0.001, "p90_pos_mm": 0.002, "med_rot_deg": 0.009, "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.03m", "single_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 22.190, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.03m", "nested3_apriltag3_pad"): {"recall_pct": 0.00, "p50_ms": 21.765, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("E_LandingDescent", "offset_180mm_z0.03m", "recursive3_custom48_pad"): {"recall_pct": 0.00, "p50_ms": 22.947, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "caracal_far"): {"recall_pct": 0.00, "p50_ms": 164.977, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "caracal_grid"): {"recall_pct": 0.00, "p50_ms": 438.458, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "caracal_array16"): {"recall_pct": 0.00, "p50_ms": 238.759, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "caracal_sc2"): {"recall_pct": 0.00, "p50_ms": 20.705, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "apriltag3_c_d1"): {"recall_pct": 0.00, "p50_ms": 19.268, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "apriltag3_c_d2"): {"recall_pct": 0.00, "p50_ms": 4.978, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "stag_cpp_hd15"): {"recall_pct": 0.00, "p50_ms": 4.153, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 10},
    ("F_ClutterFP", "288_hostile_frames", "opencv_aruco"): {"recall_pct": 0.00, "p50_ms": 9.048, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "opencv_apriltag"): {"recall_pct": 0.00, "p50_ms": 58.441, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
    ("F_ClutterFP", "288_hostile_frames", "opencv_charuco"): {"recall_pct": 0.00, "p50_ms": 8.939, "med_pos_mm": float('nan'), "p90_pos_mm": float('nan'), "med_rot_deg": float('nan'), "fp_frames": 0, "crashes": 0},
}


def load_rows(csv_path: Path | None) -> dict[tuple[str, str, str], dict[str, float]]:
    if csv_path is None:
        return VERIFIED_DATA
    table: dict[tuple[str, str, str], dict[str, float]] = {}
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            def flt(k: str) -> float:
                v = r.get(k, "")
                return float("nan") if v == "" else float(v)
            table[(r["suite"], r["condition"], r["detector_key"])] = {
                "recall_pct": flt("recall_pct"),
                "p50_ms": flt("p50_ms"),
                "med_pos_mm": flt("med_pos_mm"),
                "p90_pos_mm": flt("p90_pos_mm"),
                "med_rot_deg": flt("med_rot_deg"),
                "fp_frames": flt("fp_frames"),
                "crashes": flt("crashes"),
            }
    return table


def fmt_mm(val: float) -> str:
    if math.isnan(val):
        return "—"
    if val < 0.05:
        return f"{val * 1000:.0f} µm"
    if val < 10.0:
        return f"{val:.2f} mm"
    return f"{val:.1f} mm"


def style_axes(ax: plt.Axes) -> None:
    ax.set_facecolor("white")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#CBD5E1")
    ax.spines["bottom"].set_color("#CBD5E1")
    ax.tick_params(colors=INK, labelsize=9.0)


def draw_panel_a(ax: plt.Axes, data: dict) -> None:
    """Panel A: Clean 640x480 3D Tilted Views — Single-Core Latency vs 3D Pose Error."""
    style_axes(ax)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.grid(True, which="major", color=GRID, linewidth=0.8, zorder=0)
    ax.grid(True, which="minor", color="#EEF3F6", linewidth=0.45, zorder=0)

    # Subtle highlight band for sub-0.35 mm accuracy
    ax.axhspan(0.0055, 0.35, facecolor="#E6F7F2", alpha=0.34, zorder=0)

    cond = "640x480_tilted_3D"

    # Caracal classic profiles: solid = 1-target early exit (max_det=1), hollow = 8-target full scan
    caracal_specs = [
        ("caracal_array16", "ARRAY16", C_CAR_PRIMARY, "o", (-8, 0),  "right", (8, 0),   "left"),
        ("caracal_sc2",     "SC2",     C_CAR_SC2,     "D", (-8, 0),  "right", (8, 0),   "left"),
        ("caracal_grid",    "GRID",    C_CAR_GRID,    "s", (7, -15), "left",  (7, -8),  "left"),
        ("caracal_far",     "FAR",     C_CAR_FAR,     "^", (-10, 14),"center",(7, 7),   "left"),
    ]
    for base_k, short_name, col, mk, off1, ha1, off8, ha8 in caracal_specs:
        r1 = data[("A_Latency", cond, f"{base_k}_max1")]
        r8 = data[("A_Latency", cond, base_k)]
        x1, y1 = r1["p50_ms"], r1["med_pos_mm"]
        x8, y8 = r8["p50_ms"], r8["med_pos_mm"]
        ax.plot([x1, x8], [y1, y8], color=col, lw=1.35, ls=":", alpha=0.75, zorder=3)
        ax.scatter([x1], [y1], s=105, c=col, marker=mk, edgecolors="white", linewidths=1.3, zorder=6)
        ax.scatter([x8], [y8], s=62, facecolors="white", edgecolors=col, marker=mk, linewidths=1.8, zorder=5)
        ax.annotate(
            f"Caracal {short_name}\n{x1:.2f} ms · {fmt_mm(y1)}", (x1, y1),
            xytext=off1, textcoords="offset points",
            fontsize=8.0, fontweight="bold", color=col, ha=ha1, va="center",
            bbox=dict(boxstyle="round,pad=0.13", facecolor="white", edgecolor="none", alpha=0.85),
            zorder=8,
        )
        ax.annotate(
            f"8-tgt: {x8:.1f} ms", (x8, y8), xytext=off8, textcoords="offset points",
            fontsize=7.2, color=SUB, ha=ha8, va="center",
            bbox=dict(boxstyle="round,pad=0.09", facecolor="white", edgecolor="none", alpha=0.75),
            zorder=7,
        )

    # Caracal XR Anchor (cold single-frame)
    xr_key = ("A_Latency", cond, "caracal_xr_anchor")
    if xr_key in data:
        rxr = data[xr_key]
        xxr, yxr = rxr["p50_ms"], rxr["med_pos_mm"]
        ax.scatter([xxr], [yxr], s=135, c=C_CAR_XR, marker="*", edgecolors="white", linewidths=1.0, zorder=6)
        ax.annotate(
            f"Caracal XR Anchor (cold)\n{xxr:.2f} ms · {fmt_mm(yxr)}", (xxr, yxr),
            xytext=(8, -2), textcoords="offset points",
            fontsize=7.8, fontweight="bold", color=C_CAR_XR, ha="left", va="center",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85),
            zorder=8,
        )

    # Competitors
    comp_specs = [
        ("opencv_aruco",    "OpenCV ArUco (87.5%)", C_ARUCO,   "X", (8, 3),    "left"),
        ("opencv_charuco",  "OpenCV ChArUco (5×5)", C_CHARUCO, "P", (-4, 15),  "center"),
        ("apriltag3_c_d2",  "AprilTag 3 (dec=2)",   C_AT_D2,   "v", (8, -12),  "left"),
        ("stag_cpp_hd15",   "STag HD15 (98.4%)",    C_STAG,    "h", (8, 12),   "left"),
        ("apriltag3_c_d1",  "AprilTag 3 (dec=1)",   C_AT_D1,   "s", (0, 15),   "center"),
        ("opencv_apriltag", "OpenCV AprilTag",      C_CV_AT,   "p", (-6, -18), "right"),
    ]
    for dk, lbl, col, mk, off, ha in comp_specs:
        r = data[("A_Latency", cond, dk)]
        x, y = r["p50_ms"], r["med_pos_mm"]
        ax.scatter([x], [y], s=84, c=col, marker=mk, edgecolors="white", linewidths=1.1, zorder=5)
        ax.annotate(
            f"{lbl}\n{x:.1f} ms · {y:.2f} mm", (x, y), xytext=off, textcoords="offset points",
            fontsize=7.6, color=col, fontweight="semibold", ha=ha, va="center",
            bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82),
            zorder=7,
        )

    # Summary callout in open lower-right area
    arr = data[("A_Latency", cond, "caracal_array16_max1")]
    far = data[("A_Latency", cond, "caracal_far_max1")]
    at1 = data[("A_Latency", cond, "apriltag3_c_d1")]
    aru = data[("A_Latency", cond, "opencv_aruco")]
    stg = data[("A_Latency", cond, "stag_cpp_hd15")]
    sharp_lo = aru["med_pos_mm"] / arr["med_pos_mm"]
    sharp_hi = stg["med_pos_mm"] / arr["med_pos_mm"]
    far_spd = at1["p50_ms"] / far["p50_ms"]
    far_acc = at1["med_pos_mm"] / far["med_pos_mm"]

    callout = (
        f"ARRAY16: {arr['med_pos_mm']*1000:.0f} µm ({sharp_lo:.0f}×–{sharp_hi:.0f}× sharper)\n"
        f"FAR (1-tgt): {far_spd:.1f}× faster & {far_acc:.1f}× sharper\n"
        f"  vs. AprilTag 3 (dec=1)\n"
        f"● 1-target early exit   ○ 8-target scan"
    )
    ax.text(
        0.98, 0.25, callout, transform=ax.transAxes,
        fontsize=7.5, color=INK, ha="right", va="center", multialignment="left", linespacing=1.35,
        bbox=dict(boxstyle="round,pad=0.38,rounding_size=0.35", facecolor="#F0FAF8", edgecolor=C_CAR_PRIMARY, lw=0.9),
        zorder=9,
    )

    ax.text(
        0.025, 0.025, "↙ Faster & Sharper (Pareto Best)", transform=ax.transAxes,
        fontsize=8.2, fontweight="bold", color=C_CAR_PRIMARY, ha="left", va="bottom",
    )

    ax.set_xlim(0.88, 92.0)
    ax.set_ylim(0.0062, 3.1)
    ax.set_xticks([1, 1.5, 2, 3, 5, 10, 20, 50])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g} ms"))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_yticks([0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v*1000:.0f} µm" if v < 0.1 else f"{v:g} mm"))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlabel("Single-Core Median Latency (ms, log scale — lower is faster)", fontsize=9.4, fontweight="bold", color=INK, labelpad=5)
    ax.set_ylabel("Median 3D Position Error (log scale — lower is sharper)", fontsize=9.4, fontweight="bold", color=INK, labelpad=5)
    ax.set_title("A. Clean 640×480 Tilted Views: Latency vs. 3D Pose Accuracy", fontsize=11.3, fontweight="bold", color=INK, loc="left", pad=10)


def draw_panel_b(ax: plt.Axes, data: dict) -> None:
    """Panel B: Hard-Case Detection Recall (%) across 4 brutal stress regimes."""
    style_axes(ax)
    ax.grid(True, axis="y", color=GRID, linewidth=0.8, zorder=0)

    regimes = [
        ("80° Grazing\nTilt",        "B_GrazingTilt", "tilt_80deg",           "caracal_grid",       "FAR / GRID"),
        ("4/4 Corners\nHidden",      "C_Occlusion",   "hidden_corners_4",     "caracal_array16",    "ARRAY16 / GRID"),
        ("70% Half-Plane\nOccluded", "C_Occlusion",   "halfplane_area_70pct", "caracal_array16",    "ARRAY16"),
        ("40 px Linear\nMotion Blur","D_MotionBlur",  "smear_40px",           "caracal_grid_blur",  "GRID / FAR"),
    ]

    series = [
        ("Caracal (Task Profile)", C_CAR_PRIMARY, None),
        ("AprilTag 3 (C, dec=1)",  C_AT_D1,       "apriltag3_c_d1"),
        ("OpenCV ArUco (6×6)",     C_ARUCO,       "opencv_aruco"),
        ("OpenCV ChArUco (5×5)",   C_CHARUCO,     "opencv_charuco"),
        ("OpenCV AprilTag",        C_CV_AT,       "opencv_apriltag"),
        ("STag (C++, HD15)",       C_STAG,        "stag_cpp_hd15"),
    ]

    n_groups = len(regimes)
    n_bars = len(series)
    x_centers = np.arange(n_groups, dtype=float)
    bar_w = 0.128
    offsets = (np.arange(n_bars) - (n_bars - 1) / 2.0) * (bar_w + 0.011)

    for g_idx, (r_lbl, suite, cond, car_key, car_tag) in enumerate(regimes):
        for s_idx, (s_lbl, col, det_k) in enumerate(series):
            key = car_key if det_k is None else det_k
            val = data[(suite, cond, key)]["recall_pct"]
            xp = x_centers[g_idx] + offsets[s_idx]
            if val > 0.5:
                edge = INK if det_k is None else "white"
                lw = 1.0 if det_k is None else 0.6
                ax.bar(xp, val, width=bar_w, color=col, edgecolor=edge, linewidth=lw, zorder=3)
                txt = f"{val:.0f}%"
                y_off = 3.2 if (cond == "tilt_80deg" and det_k is None) else 1.8
                ax.text(xp, val + y_off, txt, ha="center", va="bottom",
                        fontsize=7.3 if det_k is not None else 7.9,
                        fontweight="bold" if det_k is None else "semibold",
                        color=col if det_k is None else INK, zorder=5)
                if det_k is None:
                    ax.text(xp, val * 0.50, car_tag, ha="center", va="center", rotation=90,
                            fontsize=7.5, fontweight="bold", color="white", zorder=6)
                if cond == "smear_40px" and det_k == "opencv_aruco":
                    err_mm = data[(suite, cond, det_k)]["med_pos_mm"]
                    ax.text(xp, val * 0.48, f"{err_mm:.0f} mm err", ha="center", va="center", rotation=90,
                            fontsize=7.0, fontweight="bold", color="white", zorder=6)
            else:
                ax.bar(xp, 1.5, width=bar_w, color=FAIL_BG, edgecolor=col, linewidth=0.9, hatch="///", zorder=3)
                ax.text(xp, 3.0, "0%", ha="center", va="bottom", fontsize=6.9, fontweight="bold", color=FAIL_FG, zorder=5)

    ax.set_xticks(x_centers)
    ax.set_xticklabels([r[0] for r in regimes], fontsize=9.1, fontweight="bold", color=INK)
    ax.set_xlim(-0.52, n_groups - 0.48)
    ax.set_ylim(0, 138)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v)}%"))
    ax.set_ylabel("Correct ID + Valid 3D Pose Recall (%)", fontsize=9.4, fontweight="bold", color=INK, labelpad=5)
    ax.set_title("B. Hard-Case Detection Recall Across Extreme Tilt, Occlusion & Blur", fontsize=11.3, fontweight="bold", color=INK, loc="left", pad=10)

    handles = [Patch(facecolor=col, edgecolor=INK if dk is None else "white", lw=0.8, label=lbl) for lbl, col, dk in series]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=3, frameon=True,
              facecolor="white", edgecolor=GRID, fontsize=7.6, handlelength=1.2, columnspacing=1.1, borderpad=0.45)

    at2_40 = data[("D_MotionBlur", "smear_40px", "apriltag3_c_d2")]["recall_pct"]
    aru_40 = data[("D_MotionBlur", "smear_40px", "opencv_aruco")]
    ax.text(
        0.5, 0.818,
        f"At 40 px blur: AprilTag 3 (dec=2) reaches {at2_40:.1f}%; ArUco locks IDs ({aru_40['recall_pct']:.1f}%) but pose degrades to {aru_40['med_pos_mm']:.1f} mm / {aru_40['med_rot_deg']:.1f}°.",
        transform=ax.transAxes, fontsize=7.2, color=SUB, ha="center", va="top", zorder=8,
    )


def draw_panel_c(ax: plt.Axes, data: dict) -> None:
    """Panel C: 50 m -> 3 cm Multi-Scale Drone Landing Descent (On-Axis & 180 mm Wind Offset)."""
    style_axes(ax)
    ax.set_xscale("log")
    ax.grid(True, which="major", color=GRID, linewidth=0.8, zorder=0)

    zs = [50.0, 15.0, 5.0, 1.50, 0.50, 0.15, 0.03]

    def get_recalls(regime: str, pkey: str) -> list[float]:
        return [data[("E_LandingDescent", f"{regime}_z{z:.2f}m", pkey)]["recall_pct"] for z in zs]

    sc2_on = get_recalls("on_axis", "caracal_sc2_pad")
    sc2_off = get_recalls("offset_180mm", "caracal_sc2_pad")
    rec_on = get_recalls("on_axis", "recursive3_custom48_pad")
    rec_off = get_recalls("offset_180mm", "recursive3_custom48_pad")
    nes_on = get_recalls("on_axis", "nested3_apriltag3_pad")
    sgl_on = get_recalls("on_axis", "single_apriltag3_pad")

    def total_pct(arr: list[float]) -> float:
        return sum(arr) / len(arr)

    ax.axvspan(0.55, 0.022, facecolor="#FFF7ED", alpha=0.55, zorder=0)

    ax.plot(zs, sc2_on,  color=C_CAR_PRIMARY, lw=3.0, marker="o", ms=7.2, mfc=C_CAR_PRIMARY, mec="white", mew=1.1, zorder=7,
            label=f"Caracal SC2 — On-Axis ({total_pct(sc2_on):.1f}%)")
    ax.plot(zs, sc2_off, color=C_CAR_SC2,     lw=2.2, ls="--", marker="D", ms=5.4, mfc=C_CAR_SC2, mec="white", mew=0.9, zorder=6,
            label=f"Caracal SC2 — 180 mm Wind Offset ({total_pct(sc2_off):.1f}%)")

    ax.plot(zs, rec_on,  color=C_AT_D2,       lw=2.1, marker="s", ms=5.5, mfc=C_AT_D2, mec="white", mew=0.9, zorder=5,
            label=f"3-Lvl Recursive AprilTag 3 — On-Axis ({total_pct(rec_on):.1f}%)")
    ax.plot(zs, rec_off, color=C_AT_D2,       lw=1.9, ls="--", marker="v", ms=5.4, mfc="white", mec=C_AT_D2, mew=1.4, zorder=4,
            label=f"3-Lvl Recursive AprilTag 3 — 180 mm Offset ({total_pct(rec_off):.1f}%)")

    ax.plot(zs, nes_on,  color=C_CHARUCO,     lw=1.9, marker="^", ms=5.5, mfc=C_CHARUCO, mec="white", mew=0.9, zorder=4,
            label=f"3-Lvl Nested AprilTag 3 — On-Axis ({total_pct(nes_on):.1f}%)")
    ax.plot(zs, sgl_on,  color=C_AT_SINGLE,   lw=1.8, ls=":", marker="x", ms=6.0, zorder=3,
            label=f"Single 4.0 m AprilTag 3 ({total_pct(sgl_on):.1f}%)")

    sc2_5m = data[("E_LandingDescent", "on_axis_z5.00m", "caracal_sc2_pad")]["med_pos_mm"]
    rec_5m = data[("E_LandingDescent", "on_axis_z5.00m", "recursive3_custom48_pad")]["med_pos_mm"]
    nes_5m = data[("E_LandingDescent", "on_axis_z5.00m", "nested3_apriltag3_pad")]["med_pos_mm"]
    ax.annotate(
        f"5 m scale handoff:\nNested AT spikes to {rec_5m:.0f}–{nes_5m:.0f} mm\nvs. SC2 {sc2_5m:.2f} mm ({rec_5m/sc2_5m:.0f}× sharper)",
        xy=(5.0, nes_on[2]), xytext=(14.0, 48.0),
        fontsize=7.5, color=INK, ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor=C_CHARUCO, lw=0.85),
        arrowprops=dict(arrowstyle="->", color=C_CHARUCO, lw=1.0, connectionstyle="arc3,rad=0.14"),
        zorder=8,
    )

    sc2_3cm = data[("E_LandingDescent", "on_axis_z0.03m", "caracal_sc2_pad")]["med_pos_mm"]
    ax.annotate(
        f"180 mm wind offset:\nNested AT drops to {rec_off[4]:.1f}% @ 0.5 m\n& 0% ≤ 15 cm; SC2 locks to 3 cm ({sc2_3cm*1000:.0f} µm)",
        xy=(0.48, rec_off[4] + 1.5), xytext=(0.075, 62.0),
        fontsize=7.4, color=INK, ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F0FAF8", edgecolor=C_CAR_PRIMARY, lw=0.9),
        arrowprops=dict(arrowstyle="->", color=C_AT_D2, lw=1.0, connectionstyle="arc3,rad=0.22"),
        zorder=8,
    )

    ax.set_xlim(68.0, 0.020)
    ax.set_xticks(zs)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v)} m" if v >= 5 else (f"{v:g} m" if v >= 0.5 else f"{int(round(v*100))} cm")))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_ylim(-5, 112)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v)}%"))
    ax.set_xlabel("Altitude AGL During Descent (4.0 m Pad, 640×480 Camera — 1,667× Scale Span)", fontsize=9.4, fontweight="bold", color=INK, labelpad=5)
    ax.set_ylabel("Lock Recall (%)", fontsize=9.4, fontweight="bold", color=INK, labelpad=5)
    ax.set_title("C. Multi-Scale Landing Descent (50 m → 3 cm): On-Axis & 180 mm Wind Offset", fontsize=11.3, fontweight="bold", color=INK, loc="left", pad=10)

    ax.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=GRID, fontsize=7.3, ncol=1, borderpad=0.42, labelspacing=0.30)


def draw_panel_d(ax: plt.Axes, data: dict) -> None:
    """Panel D: 3D Pose Position Error Under Stress (80° Grazing Tilt & 40 px Motion Blur, mm, log scale)."""
    style_axes(ax)
    ax.set_yscale("log")
    ax.grid(True, axis="y", which="major", color=GRID, linewidth=0.8, zorder=0)

    left_items = [
        ("Caracal\nGRID",      "B_GrazingTilt", "tilt_80deg", "caracal_grid",    C_CAR_GRID, True),
        ("Caracal\nFAR",       "B_GrazingTilt", "tilt_80deg", "caracal_far",     C_CAR_FAR,  True),
        ("OpenCV\nAprilTag",   "B_GrazingTilt", "tilt_80deg", "opencv_apriltag", C_CV_AT,    False),
        ("AprilTag\n(dec=2)",  "B_GrazingTilt", "tilt_80deg", "apriltag3_c_d2",  C_AT_D2,    False),
        ("OpenCV\nArUco",      "B_GrazingTilt", "tilt_80deg", "opencv_aruco",    C_ARUCO,    False),
        ("ChArUco\n(5×5)",     "B_GrazingTilt", "tilt_80deg", "opencv_charuco",  C_CHARUCO,  False),
        ("STag\nHD15",         "B_GrazingTilt", "tilt_80deg", "stag_cpp_hd15",   C_STAG,     False),
    ]
    right_items = [
        ("Caracal\nARRAY16*",  "D_MotionBlur", "smear_40px", "caracal_array16_blur", C_CAR_PRIMARY, True),
        ("Caracal\nGRID*",     "D_MotionBlur", "smear_40px", "caracal_grid_blur",    C_CAR_GRID,    True),
        ("AprilTag\n(dec=2)",  "D_MotionBlur", "smear_40px", "apriltag3_c_d2",       C_AT_D2,       False),
        ("OpenCV\nArUco",      "D_MotionBlur", "smear_40px", "opencv_aruco",         C_ARUCO,       False),
        ("AprilTag\n(dec=1)",  "D_MotionBlur", "smear_40px", "apriltag3_c_d1",       C_AT_D1,       False),
        ("ChArUco\n/ STag",    "D_MotionBlur", "smear_40px", "opencv_charuco",       C_CHARUCO,     False),
    ]

    step = 1.08
    xs_left = np.arange(len(left_items), dtype=float) * step
    div_x = xs_left[-1] + 0.85 * step
    xs_right = div_x + 0.85 * step + np.arange(len(right_items), dtype=float) * step

    ax.axvline(div_x, color="#94A3B8", lw=1.2, ls="--", zorder=2)
    ax.axvspan(xs_left[0] - 0.65 * step, div_x, facecolor="#F8FAFC", alpha=0.55, zorder=0)
    ax.axvspan(div_x, xs_right[-1] + 0.65 * step, facecolor="#FFFFFF", alpha=1.0, zorder=0)

    y_floor = 0.08
    all_xs, all_lbls, all_car = [], [], []

    for x_arr, items in [(xs_left, left_items), (xs_right, right_items)]:
        for xp, (lbl, suite, cond, dk, col, is_car) in zip(x_arr, items):
            all_xs.append(xp)
            all_lbls.append(lbl)
            all_car.append(is_car)
            row = data[(suite, cond, dk)]
            rec = row["recall_pct"]
            med = row["med_pos_mm"]
            p90 = row["p90_pos_mm"]

            if rec <= 0.0 or math.isnan(med):
                ax.bar(xp, 0.21 - y_floor, bottom=y_floor, width=0.66,
                       color=FAIL_BG, edgecolor=FAIL_FG, linewidth=1.0, hatch="///", zorder=3)
                ax.text(xp, 0.24, "0%\nFAIL", ha="center", va="bottom",
                        fontsize=7.0, fontweight="bold", color=FAIL_FG, zorder=5)
            else:
                edge = INK if is_car else "white"
                lw = 1.0 if is_car else 0.7
                ax.bar(xp, med - y_floor, bottom=y_floor, width=0.66,
                       color=col, edgecolor=edge, linewidth=lw, zorder=3)
                top_y = med
                if not math.isnan(p90) and p90 > med * 1.06:
                    ax.plot([xp, xp], [med, p90], color=INK, lw=1.25, zorder=5)
                    ax.plot([xp - 0.15, xp + 0.15], [p90, p90], color=INK, lw=1.25, zorder=5)
                    top_y = p90
                val_str = f"{med:.2f}" if med < 10 else f"{med:.1f}"
                rec_str = f"({rec:.0f}%)"
                ax.text(xp, top_y * 1.15, f"{val_str}\n{rec_str}",
                        ha="center", va="bottom", fontsize=6.9,
                        fontweight="bold" if is_car else "semibold",
                        color=col if is_car else INK, linespacing=1.12, zorder=6)

    ax.text((xs_left[0] + xs_left[-1]) / 2.0, 310, "80° Grazing Tilt (0.50 m target)",
            ha="center", va="center", fontsize=8.6, fontweight="bold", color=INK,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#E6F4F1", edgecolor=C_CAR_PRIMARY, lw=0.8), zorder=8)
    ax.text((xs_right[0] + xs_right[-1]) / 2.0, 310, "40 px Motion Blur (800×800)",
            ha="center", va="center", fontsize=8.6, fontweight="bold", color=INK,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#EEF2FF", edgecolor=C_CAR_SC2, lw=0.8), zorder=8)

    ax.set_xlim(xs_left[0] - 0.65 * step, xs_right[-1] + 0.65 * step)
    ax.set_ylim(y_floor, 560.0)
    ax.set_xticks(all_xs)
    ax.set_xticklabels(all_lbls, fontsize=7.3, color=INK)
    for tick, is_car in zip(ax.get_xticklabels(), all_car):
        if is_car:
            tick.set_fontweight("bold")
            tick.set_color(C_CAR_PRIMARY)
    ax.set_yticks([0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g} mm"))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_ylabel("3D Position Error: Bar = Median, Cap = p90 (mm, log)", fontsize=9.2, fontweight="bold", color=INK, labelpad=5)
    ax.set_title("D. 3D Pose Error Under Extreme Tilt & Motion Blur (Lower Is Better)", fontsize=11.3, fontweight="bold", color=INK, loc="left", pad=10)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", type=Path, default=None, help="Optional path to baseline_shootout CSV (defaults to embedded live table)")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT, help="Output PNG path")
    ap.add_argument("--dpi", type=int, default=210, help="Output DPI (default 210)")
    args = ap.parse_args()

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Inter", "Arial", "Helvetica"],
        "axes.unicode_minus": False,
    })

    data = load_rows(args.csv)
    fig = plt.figure(figsize=(17.6, 10.9), dpi=args.dpi, facecolor="white")

    fig.text(
        0.042, 0.968,
        "Caracal vs. Open-Source Fiducial Competitors",
        fontsize=19.5, fontweight="bold", color=INK, ha="left", va="center",
    )
    fig.text(
        0.968, 0.968,
        "Caracal  ·  BSD-3-Clause  ·  Patent-Free",
        fontsize=11.8, fontweight="bold", color=C_CAR_PRIMARY, ha="right", va="center",
    )
    fig.text(
        0.042, 0.938,
        "Same-machine single-core AMD Zen 5 (Threadripper PRO 9985WX, pinned CPU 24, GCC 13.3 -O3)   ·   Identical 3D poses, optics, occlusion & motion blur",
        fontsize=10.2, color=SUB, ha="left", va="center",
    )

    ax_a = fig.add_axes([0.060, 0.555, 0.415, 0.332])
    ax_b = fig.add_axes([0.540, 0.555, 0.428, 0.332])
    ax_c = fig.add_axes([0.060, 0.125, 0.415, 0.330])
    ax_d = fig.add_axes([0.540, 0.125, 0.428, 0.330])

    draw_panel_a(ax_a, data)
    draw_panel_b(ax_b, data)
    draw_panel_c(ax_c, data)
    draw_panel_d(ax_d, data)

    grid_b = data[("D_MotionBlur", "smear_40px", "caracal_grid_blur")]["med_pos_mm"]
    grid_nb = data[("D_MotionBlur", "smear_40px", "caracal_grid")]["med_pos_mm"]
    blur_x = grid_nb / grid_b
    fig.text(
        0.042, 0.040,
        "Baselines: AprilTag 3.4.5 (8948f95, BSD-2-Clause, nthreads=1) · STag HD15 (53a3667, MIT) · OpenCV 4.13.0 ArUco 6×6 / AprilTag 36h11 / ChArUco 5×5 (Apache-2.0, cv2.setNumThreads(1)).",
        fontsize=8.2, color=MUTED, ha="left", va="center",
    )
    fig.text(
        0.042, 0.019,
        f"*Panel D 40 px blur Caracal bars enable CARACAL_FLAG_MOTION_BLUR (GRID cuts error {blur_x:.1f}× at 100% recall).   "
        "Clutter safety (288 hostile frames): 0/288 false positives & 0 crashes across all Caracal profiles (4× mirrored+inverted) vs. 10/288 STag crashes.",
        fontsize=8.2, color=MUTED, ha="left", va="center",
    )

    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=args.dpi, facecolor="white")
    plt.close(fig)
    print(f"Wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
