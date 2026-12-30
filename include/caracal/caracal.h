#ifndef CARACAL_H
#define CARACAL_H
#include <stddef.h>
#include <stdint.h>
#define CARACAL_VERSION_MAJOR 1
#define CARACAL_VERSION_MINOR 0
#define CARACAL_VERSION_PATCH 0
#define CARACAL_ABI_VERSION 1u
#define CARACAL_MAX_POINTS 7573
#if defined(_WIN32) && defined(CARACAL_SHARED)
#ifdef CARACAL_BUILD
#define CARACAL_API __declspec(dllexport)
#else
#define CARACAL_API __declspec(dllimport)
#endif
#elif defined(__GNUC__)
#define CARACAL_API __attribute__((visibility("default")))
#else
#define CARACAL_API
#endif
#ifdef __cplusplus
extern "C" {
#endif
typedef enum {
  CARACAL_OK,
  CARACAL_INVALID_ARGUMENT,
  CARACAL_ABI_MISMATCH,
  CARACAL_BUFFER_TOO_SMALL,
  CARACAL_UNSUPPORTED_BACKEND,
  CARACAL_DEGENERATE,
  CARACAL_NO_CONVERGENCE
} caracal_status_t;
typedef enum {
  CARACAL_FAR,
  CARACAL_GRID,
  CARACAL_ARRAY16,
  CARACAL_SC2
} caracal_profile_t;
typedef enum {
  CARACAL_AUTO,
  CARACAL_SCALAR,
  CARACAL_AVX2,
  CARACAL_AVX512BW,
  CARACAL_NEON,
  CARACAL_WASM_SIMD128
} caracal_backend_t;
typedef enum {
  CARACAL_PINHOLE,
  CARACAL_BROWN_CONRADY,
  CARACAL_KANNALA_BRANDT
} caracal_model_t;
typedef enum {
  CARACAL_FLAG_NONE = 0,
  CARACAL_FLAG_ALLOW_MIRRORED = 1,
  CARACAL_FLAG_ALLOW_INVERTED = 2,
  CARACAL_FLAG_POSE = 4,
  CARACAL_FLAG_REFINE = 8,
  CARACAL_FLAG_UNDISTORT = 16,
  CARACAL_FLAG_FAST = 32,
  CARACAL_FLAG_MOTION_BLUR = 64
} caracal_detect_flags_t;
/* Integer pixel centers, coefficients in normalized camera coordinates.
   Brown uses k1..3 and p1,p2. KB uses k1..4 in radians. */
typedef struct {
  uint32_t abi_version, struct_size, model, reserved;
  double fx, fy, cx, cy, k1, k2, k3, k4, p1, p2;
} caracal_camera_t;
/* A zeroed options record selects a global shutter, no prior and
   0.25 pixel independent measurement noise. Camera velocities are in
   camera axes. Pose refers to the middle row. */
typedef struct {
  int32_t has_prior_pose, image_height;
  double prior_rotation[9], prior_translation[3];
  double readout_time_s, ang_vel_rad_s[3], lin_vel_m_s[3], sigma_px;
} caracal_pose_options_t;
typedef struct {
  uint32_t abi_version, struct_size, profile, backend, detect_flags, reserved;
  double side_m;
  uint64_t erasure_mask; /* FAR/GRID only, <=16 canonical bits x+8*y */
  caracal_camera_t camera;
  caracal_pose_options_t pose_options;
  /* Offset of the rectification window in pinhole pixels. */
  double offset_x_px, offset_y_px;
} caracal_config_t;
typedef struct {
  void *data;
  size_t bytes;
} caracal_workspace_t;
/* Canonical corners of the whole print, excluding extra quiet zone.
   0 ----> 1    +x right, +y down, +z forward
   |       |    row-major object-to-camera rotation, t in meters
   3 ----- 2    reflect object x before R when mirrored
   tier 1 = coarse or outer ring, 2 = SC2 mid-range micro-field, 3 = local lattice or fine micro-field. RMSE uses the four corners or measured
   points with row compensation. Evidence and margin are profile-specific, not
   probabilities. */
typedef struct {
  uint32_t abi_version, struct_size;
  int32_t id, pose_valid, mirrored, inverted, tier, mesh_count;
  double corners[8], rotation[9], translation[3], reproj_err_px, confidence,
      vtc_bits, margin, mesh_xy[450];
  double pose_ambiguity, pose_cov[36];
  int32_t covariance_valid, profile;
  double board_h[8]; /* decoded normalized board to pinhole warp */
} caracal_detection_t;

/* Marker origin is the center. Coordinates are meters and sensor pixels.
   The same board frame must be used for both views of a stereo pair. */
typedef struct {
  double obj_x, obj_y, img_x, img_y;
} caracal_point_t;
typedef struct {
  const caracal_point_t *points;
  int count;
} caracal_view_t;
typedef struct {
  double rotation[9], translation[3];
} caracal_transform_t;
typedef struct {
  caracal_transform_t pose;
  double reproj_err_px, pose_ambiguity, pose_cov[36];
  int covariance_valid, matched_markers, inliers, iterations;
} caracal_pose_t;
/* One identified and associated point group per observed marker.
   marker_to_rig maps marker-centered meters into rig coordinates. */
typedef struct {
  int id, profile;
  double side_m;
  caracal_transform_t marker_to_rig;
  caracal_view_t view;
} caracal_rig_marker_t;
typedef struct {
  caracal_transform_t pose;
  double rms_px;
  int inliers;
} caracal_view_result_t;
enum { CARACAL_WEAK_COVERAGE = 1, CARACAL_WEAK_TILT = 2, CARACAL_SINGULAR = 4 };
typedef struct {
  caracal_camera_t camera;
  double rms_px, sigma_fx, sigma_fy, sigma_cx, sigma_cy, sigma_dist[5];
  double min_tilt_deg, max_tilt_deg, tilt_span_deg, tilt_std_deg;
  int inliers, iterations, flags, filled_cells, cell_counts[16];
  uint16_t fov_coverage_mask;
  /* Wrapped RMS spread of Z-Y-X Euler angles about their circular means. */
  double yaw_std_deg, pitch_std_deg, roll_std_deg;
} caracal_calibration_t;
typedef struct {
  caracal_transform_t camera1_to_camera2;
  double rms_px, rms_left_px, rms_right_px, baseline_m, sigma_baseline_m,
      pose_cov[36];
  int inliers, iterations, covariance_valid;
} caracal_stereo_t;
typedef enum { CARACAL_EYE_IN_HAND, CARACAL_EYE_TO_HAND } caracal_hand_mode_t;
typedef struct {
  caracal_transform_t transform;
  double rot_err_rad, trans_err_m, pose_cov[36];
  int iterations, covariance_valid;
} caracal_hand_eye_t;
typedef struct {
  int id, best, next, rot;
  uint8_t mirrored, inverted;
} caracal_score_t;
typedef enum {
  CARACAL_LOGO_NONE,
  CARACAL_LOGO_RECT,
  CARACAL_LOGO_CIRCLE
} caracal_logo_t;
/* pixels includes the quiet zone. side_mm excludes it. Quiet and centered
   cutout dimensions are fractions of the print side. */
typedef struct {
  uint32_t abi_version, struct_size, profile, id, pixels, black, white, logo;
  double side_mm, quiet, logo_width, logo_height;
} caracal_render_options_t;
/* Workspace for geometry calls. Pass the number of views, markers or
   poses. One unit suffices for extraction and single-plane pose. */
CARACAL_API size_t caracal_calibration_workspace_size(int count);
CARACAL_API caracal_status_t caracal_extract_points(
    const caracal_config_t *, caracal_workspace_t, const uint8_t *gray,
    int width, int height, int stride, const caracal_detection_t *,
    caracal_point_t *points, int capacity, int *count);
CARACAL_API caracal_status_t caracal_estimate_pose(
    const caracal_camera_t *, caracal_workspace_t, caracal_view_t,
    const caracal_pose_options_t *, caracal_pose_t *);
CARACAL_API caracal_status_t caracal_localize_rig(
    const caracal_camera_t *, caracal_workspace_t, const caracal_rig_marker_t *,
    int count, const caracal_pose_options_t *, caracal_pose_t *);
/* Optional final argument points to count output records. */
CARACAL_API caracal_status_t caracal_calibrate(int model, int width, int height,
                                               const caracal_view_t *,
                                               int count, caracal_workspace_t,
                                               caracal_calibration_t *,
                                               caracal_view_result_t *);
CARACAL_API caracal_status_t caracal_calibrate_stereo(
    const caracal_camera_t *left, const caracal_camera_t *right,
    const caracal_view_t *a, const caracal_view_t *b, int count,
    caracal_workspace_t, caracal_stereo_t *, caracal_view_result_t *);
/* Absolute synchronized poses. Output camera to gripper (in hand)
   or camera to base (to hand). */
CARACAL_API caracal_status_t caracal_calibrate_hand_eye(
    int mode, const caracal_transform_t *gripper_to_base,
    const caracal_transform_t *board_to_camera, int count, caracal_workspace_t,
    caracal_hand_eye_t *);
CARACAL_API const char *caracal_version_string(void);
CARACAL_API uint32_t caracal_abi_version(void);
CARACAL_API const char *caracal_status_string(caracal_status_t status);
CARACAL_API void caracal_camera_init(caracal_camera_t *);
/* Map an input pixel to the pinhole image with the same intrinsics. */
CARACAL_API caracal_status_t caracal_undistort_point(const caracal_camera_t *,
                                                     double x, double y,
                                                     double *u, double *v);
CARACAL_API void caracal_config_init(caracal_config_t *);
CARACAL_API void caracal_detection_init(caracal_detection_t *);
CARACAL_API void caracal_render_options_init(caracal_render_options_t *);
/* Backend mask has bit (1u << backend) for each available scoring kernel.
   Resolving an unsupported request returns AUTO. */
CARACAL_API uint32_t caracal_available_backends(void);
CARACAL_API caracal_backend_t caracal_active_backend(int requested);
CARACAL_API const char *caracal_backend_name(int backend);
CARACAL_API int caracal_available(int backend);
/* One unaligned buffer per concurrent call. Initialize every output slot.
   Input and output ranges must be disjoint. Zero detections is success.
   First max_detections discoveries sorted by ID then first corner. */
/* Includes scratch for caracal_extract_points and caracal_estimate_pose. */
CARACAL_API size_t caracal_workspace_size(int width, int height);
CARACAL_API caracal_status_t caracal_detect(const caracal_config_t *,
                                            caracal_workspace_t,
                                            const uint8_t *gray, int width,
                                            int height, int stride,
                                            caracal_detection_t *out,
                                            int max_detections, int *out_count);
CARACAL_API caracal_status_t caracal_render_gray(
    const caracal_render_options_t *, uint8_t *gray, int stride, size_t bytes);
/* Required bytes include trailing NUL. Pass NULL for size query. */
CARACAL_API caracal_status_t
caracal_render_svg(const caracal_render_options_t *, char *buf, size_t bytes,
                   size_t *required);
CARACAL_API caracal_status_t caracal_logo_mask(const caracal_render_options_t *,
                                               uint64_t *mask);
/* Binary point sampler on [-.5,.5]^2. Width 0 selects the standard print.
   IDs 0..3663 for FAR/GRID and 0..4095 for ARRAY16/SC2. Invalid input returns -1. */
CARACAL_API double caracal_print_width(int profile);
CARACAL_API int caracal_ink(int profile, int id, double width, double u,
                            double v);
/* FAR/GRID D4 x polarity maximum likelihood. Positive samples favor white.
   Lowest ID then state wins ties. Returns 0 on success, -1 on error. */
CARACAL_API int caracal_score(const int8_t samples[64], int backend,
                              caracal_score_t *);

/* Monochrome XR Anchor. Borderless 16x16 internal-checker fiducial with
   2D Toroidal ZTCC-32 soft decoding and 40-bit SipHash-2-4 verification. */
typedef enum {
  CARACAL_XR_ANCHOR = 1 /* 15 bits, 16 cells across the measured side */
} caracal_xr_profile_t;
typedef enum {
  CARACAL_XR_PUBLIC = 1, /* leave key zero for the reproducible check */
  CARACAL_XR_SECRET      /* supply a private, nonzero 16-byte tenant key */
} caracal_xr_key_mode_t;
typedef struct {
  uint32_t abi_version, struct_size, print, tenant, key_mode, reserved;
  uint8_t key[16];
  double side_m; /* measured 16-cell side, excludes the white quiet zone */
} caracal_xr_print_t;
typedef struct {
  uint32_t abi_version, struct_size, backend, reserved;
  caracal_xr_print_t marker;
  caracal_camera_t camera;
  caracal_pose_options_t pose_options;
} caracal_xr_config_t;
typedef struct {
  uint32_t abi_version, struct_size, print, tenant;
  uint32_t payload_bits, extrapolated_mask, point_count, tests;
  uint8_t payload[16], visible[30], reserved[2];
  /* Canonical measured corners, TL TR BR BL. Bit i is set for a projected
     corner without a direct measurement. Points are raw observations. */
  double corners[8];
  caracal_pose_t pose;
  caracal_point_t points[64];
  uint32_t visible_cells, hard_errors; /* coded cells only */
} caracal_xr_detection_t;
CARACAL_API void caracal_xr_print_init(caracal_xr_print_t *);
CARACAL_API void caracal_xr_config_init(caracal_xr_config_t *);
CARACAL_API void caracal_xr_detection_init(caracal_xr_detection_t *);
CARACAL_API size_t caracal_xr_workspace_size(int width, int height);
/* Payloads are 16 bytes: little-endian 15-bit ID with all unused bits zero.
   Each print includes a one-cell white margin. Grid bytes are row-major,
   1 for ink and 0 for paper. Pass NULL and zero bytes to query the padded
   side (18 cells). */
CARACAL_API caracal_status_t caracal_xr_encode_grid(
    const caracal_xr_print_t *, const uint8_t payload[16], uint8_t *ink,
    size_t bytes, int *cells);
/* Use an integral pitch of at least 12 pixels per padded grid cell. */
CARACAL_API caracal_status_t caracal_xr_render_gray(
    const caracal_xr_print_t *, const uint8_t payload[16], int pixels,
    uint8_t *gray, int stride, size_t bytes);
/* Pass NULL and zero bytes for the required size including the final NUL. */
CARACAL_API caracal_status_t caracal_xr_render_svg(
    const caracal_xr_print_t *, const uint8_t payload[16], char *buf,
    size_t bytes, size_t *required);
/* One initialized output, disjoint buffers, one unaligned workspace per call.
   Set has_prior_pose to try tracking before cold acquisition. Only count=1
   writes the output. Visible bit j is the nonzero evidence for coded bit j,
   low bit first. Tests counts exact 40-bit checks (at most 64 per call). */
CARACAL_API caracal_status_t caracal_xr_detect(
    const caracal_xr_config_t *, caracal_workspace_t, const uint8_t *gray,
    int width, int height, int stride, caracal_xr_detection_t *, int *count);

/* Printable optical data tags (16 / 32 / 64 B) with RM(1,4) format ring,
   spatial 2x2-quad glare conditioning, 2D toroidal Bobcat 1.0 FEC, and
   40-bit SipHash-2-4 authentication. */
typedef enum {
  CARACAL_DATA_16B = 1, /* 16 B payload, 22x22 outer frame, 26x26 padded print */
  CARACAL_DATA_32B = 2, /* 32 B payload, 28x28 outer frame, 32x32 padded print */
  CARACAL_DATA_64B = 3  /* 64 B payload, 36x36 outer frame, 40x40 padded print */
} caracal_data_size_t;
typedef enum {
  CARACAL_DATA_PUBLIC = 1, /* leave key zero for the reproducible check */
  CARACAL_DATA_SECRET = 2  /* supply a private, nonzero 16-byte tenant key */
} caracal_data_key_mode_t;
typedef enum {
  CARACAL_DATA_ULTRA_FAST = 0,
  CARACAL_DATA_FAST = 1,
  CARACAL_DATA_BALANCED = 2,
  CARACAL_DATA_DEEP = 3
} caracal_data_effort_t;
typedef struct {
  uint32_t abi_version, struct_size, size, tenant, key_mode, reserved;
  uint8_t key[16];
  double side_m; /* measured outer-frame side, excludes the 2-cell quiet zone */
} caracal_data_print_t;
typedef struct {
  uint32_t abi_version, struct_size, backend, effort;
  uint32_t max_verify_calls, reserved;
  caracal_data_print_t marker;
  caracal_camera_t camera;
  caracal_pose_options_t pose_options;
} caracal_data_config_t;
typedef struct {
  uint32_t abi_version, struct_size, size, tenant;
  uint32_t payload_bytes, verify_calls, mask_id, reserved;
  uint8_t payload[64];
  /* Canonical outer-frame corners in sensor pixels, TL TR BR BL. */
  double corners[8];
  caracal_pose_t pose;
} caracal_data_detection_t;
CARACAL_API void caracal_data_print_init(caracal_data_print_t *);
CARACAL_API void caracal_data_config_init(caracal_data_config_t *);
CARACAL_API void caracal_data_detection_init(caracal_data_detection_t *);
CARACAL_API size_t caracal_data_workspace_size(int width, int height);
/* payload_bytes must match size (16, 32, or 64). Grid bytes are row-major,
   1 for ink and 0 for paper, including the 2-cell white quiet zone. Pass
   NULL ink and zero ink_bytes to query the padded side (26, 32, or 40). */
CARACAL_API caracal_status_t caracal_data_encode_grid(
    const caracal_data_print_t *, const uint8_t *payload, size_t payload_bytes,
    uint8_t *ink, size_t ink_bytes, int *cells);
/* Use an integral pitch of at least 8 pixels per padded grid cell. */
CARACAL_API caracal_status_t caracal_data_render_gray(
    const caracal_data_print_t *, const uint8_t *payload, size_t payload_bytes,
    int pixels, uint8_t *gray, int stride, size_t gray_bytes);
/* Pass NULL buf and zero bytes for the required size including trailing NUL. */
CARACAL_API caracal_status_t caracal_data_render_svg(
    const caracal_data_print_t *, const uint8_t *payload, size_t payload_bytes,
    char *buf, size_t bytes, size_t *required);
/* One initialized output, disjoint buffers, one unaligned workspace per call.
   Only count=1 writes the output; rejected or unmatched frames leave it untouched. */
CARACAL_API caracal_status_t caracal_data_detect(
    const caracal_data_config_t *, caracal_workspace_t, const uint8_t *gray,
    int width, int height, int stride, caracal_data_detection_t *, int *count);
#ifdef __cplusplus
}
#endif
#endif
