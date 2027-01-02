#ifndef CARACAL_H
#define CARACAL_H
#include <stddef.h>
#include <stdint.h>
#define CARACAL_VERSION_MAJOR 1
#define CARACAL_VERSION_MINOR 1
#define CARACAL_VERSION_PATCH 0
#define CARACAL_ABI_VERSION 1u
#define CARACAL_MAX_POINTS 7573
#define CARACAL_WORKSPACE_ALIGN 64u

/* Full-range luma. NV12 uses even dimensions and interleaved UV.
 * NV21 uses VU. I420 stores U in uv_data and V in v_data.
 * Packed formats require empty UV fields. Alpha is ignored on input. */
typedef enum {
  CARACAL_PIXFMT_GRAY8, CARACAL_PIXFMT_RGB24, CARACAL_PIXFMT_BGR24,
  CARACAL_PIXFMT_RGBA32, CARACAL_PIXFMT_BGRA32, CARACAL_PIXFMT_NV12,
  CARACAL_PIXFMT_NV21, CARACAL_PIXFMT_I420
} caracal_pixel_format_t;

typedef struct caracal_image_t {
  uint32_t format;
  int32_t width, height;
  uint32_t reserved;
  const uint8_t *data;
  size_t stride_bytes;
  const uint8_t *uv_data;
  size_t uv_stride_bytes;
  const uint8_t *v_data;
  size_t v_stride_bytes;
} caracal_image_t;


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
typedef struct caracal_camera_t {
  uint32_t abi_version, struct_size, model, reserved;
  double fx, fy, cx, cy, k1, k2, k3, k4, p1, p2;
} caracal_camera_t;
/* A zeroed options record selects a global shutter, no seed and
   0.25 pixel independent measurement noise. Camera velocities are in
   camera axes. Pose refers to the middle row. */
typedef struct caracal_pose_options_t {
  int32_t has_seed_pose, image_height;
  double seed_rotation[9], seed_translation[3];
  double readout_time_s, ang_vel_rad_s[3], lin_vel_m_s[3], sigma_px;
} caracal_pose_options_t;
typedef struct caracal_config_t {
  uint32_t abi_version, struct_size, profile, backend, detect_flags, reserved;
  double side_m;
  uint64_t erasure_mask; /* FAR/GRID only, <=16 canonical bits x+8*y */
  caracal_camera_t camera;
  caracal_pose_options_t pose_options;
  /* Offset of the rectification window in pinhole pixels. */
  double offset_x_px, offset_y_px;
} caracal_config_t;
typedef struct caracal_workspace_t {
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
typedef struct caracal_detection_t {
  uint32_t abi_version, struct_size;
  int32_t id, pose_valid, mirrored, inverted, tier, mesh_count;
  double corners[8], rotation[9], translation[3], reproj_err_px, confidence,
      vtc_bits, margin, mesh_xy[450];
  double pose_ambiguity, pose_cov[36];
  int32_t covariance_valid, profile;
  double board_h[8]; /* decoded normalized board to pinhole warp */
  uint32_t track_id, age_frames; /* Zero for single images. */
} caracal_detection_t;

/* Marker origin is the center. Coordinates are meters and sensor pixels.
   The same board frame must be used for both views of a stereo pair. */
typedef struct caracal_point_t {
  double obj_x, obj_y, img_x, img_y;
} caracal_point_t;
#ifdef __cplusplus
#define CARACAL_PAD = 0
#else
#define CARACAL_PAD
#endif
typedef struct caracal_view_t {
  const caracal_point_t *points;
  int count;
#if UINTPTR_MAX == UINT64_MAX
  uint32_t reserved CARACAL_PAD;
#endif
} caracal_view_t;
typedef struct caracal_transform_t {
  double rotation[9], translation[3];
} caracal_transform_t;
typedef struct caracal_pose_t {
  caracal_transform_t pose;
  double reproj_err_px, pose_ambiguity, pose_cov[36];
  int covariance_valid, matched_markers, inliers, iterations;
} caracal_pose_t;
/* One identified and associated point group per observed marker.
   marker_to_rig maps marker-centered meters into rig coordinates. */
typedef struct caracal_rig_marker_t {
  int id, profile;
  double side_m;
  caracal_transform_t marker_to_rig;
  caracal_view_t view;
} caracal_rig_marker_t;
typedef struct caracal_view_result_t {
  caracal_transform_t pose;
  double rms_px;
  int inliers;
  uint32_t reserved CARACAL_PAD;
} caracal_view_result_t;
enum { CARACAL_WEAK_COVERAGE = 1, CARACAL_WEAK_TILT = 2, CARACAL_SINGULAR = 4 };
typedef struct caracal_calibration_t {
  caracal_camera_t camera;
  double rms_px, sigma_fx, sigma_fy, sigma_cx, sigma_cy, sigma_dist[5];
  double min_tilt_deg, max_tilt_deg, tilt_span_deg, tilt_std_deg;
  int inliers, iterations, flags, filled_cells, cell_counts[16];
  uint16_t fov_coverage_mask, reserved[3];
  /* Wrapped RMS spread of Z-Y-X Euler angles about their circular means. */
  double yaw_std_deg, pitch_std_deg, roll_std_deg;
} caracal_calibration_t;
typedef struct caracal_stereo_t {
  caracal_transform_t camera1_to_camera2;
  double rms_px, rms_left_px, rms_right_px, baseline_m, sigma_baseline_m,
      pose_cov[36];
  int inliers, iterations, covariance_valid;
  uint32_t reserved CARACAL_PAD;
} caracal_stereo_t;
typedef enum { CARACAL_EYE_IN_HAND, CARACAL_EYE_TO_HAND } caracal_hand_mode_t;
typedef struct caracal_hand_eye_t {
  caracal_transform_t transform;
  double rot_err_rad, trans_err_m, pose_cov[36];
  int iterations, covariance_valid;
} caracal_hand_eye_t;
typedef struct caracal_score_t {
  int id, best, next, rot;
  uint8_t mirrored, inverted;
  uint16_t reserved CARACAL_PAD;
} caracal_score_t;
#undef CARACAL_PAD
typedef enum {
  CARACAL_LOGO_NONE,
  CARACAL_LOGO_RECT,
  CARACAL_LOGO_CIRCLE
} caracal_logo_t;
/* pixels includes the quiet zone. side_mm excludes it. Quiet and centered
   cutout dimensions are fractions of the print side. */
typedef struct caracal_render_options_t {
  uint32_t abi_version, struct_size, profile, id, pixels, black, white, logo;
  double side_mm, quiet, logo_width, logo_height;
} caracal_render_options_t;
/* Workspace for geometry calls. Pass the number of views, markers or
   poses. One unit suffices for extraction and single-plane pose. */
CARACAL_API size_t caracal_calibration_workspace_size(int count);
CARACAL_API caracal_status_t caracal_extract_points(
    const caracal_config_t *, caracal_workspace_t, const caracal_image_t *image, const caracal_detection_t *,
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
                                            const caracal_image_t *image,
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
typedef struct caracal_xr_print_t {
  uint32_t abi_version, struct_size, print, tenant, key_mode, reserved;
  uint8_t key[16];
  double side_m; /* measured 16-cell side, excludes the white quiet zone */
} caracal_xr_print_t;
typedef struct caracal_xr_config_t {
  uint32_t abi_version, struct_size, backend, reserved;
  caracal_xr_print_t marker;
  caracal_camera_t camera;
  caracal_pose_options_t pose_options;
} caracal_xr_config_t;
typedef struct caracal_xr_detection_t {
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
   Set has_seed_pose to try tracking before cold acquisition. Only count=1
   writes the output. Visible bit j is the nonzero evidence for coded bit j,
   low bit first. Tests counts exact 40-bit checks (at most 64 per call). */
CARACAL_API caracal_status_t caracal_xr_detect(
    const caracal_xr_config_t *, caracal_workspace_t, const caracal_image_t *image, caracal_xr_detection_t *, int *count);

/* Printable optical data tags (16 / 32 / 64 B) with RM(1,4) format ring,
   spatial 2x2-quad glare conditioning, 2D toroidal Bobcat 2.0.0 FEC, and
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
typedef struct caracal_data_print_t {
  uint32_t abi_version, struct_size, size, tenant, key_mode, reserved;
  uint8_t key[16];
  double side_m; /* measured outer-frame side, excludes the 2-cell quiet zone */
} caracal_data_print_t;
typedef struct caracal_data_config_t {
  uint32_t abi_version, struct_size, backend, effort;
  uint32_t max_verify_calls, reserved;
  caracal_data_print_t marker;
  caracal_camera_t camera;
  caracal_pose_options_t pose_options;
} caracal_data_config_t;
typedef struct caracal_data_detection_t {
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
    const caracal_data_config_t *, caracal_workspace_t, const caracal_image_t *image, caracal_data_detection_t *, int *count);
/* Video. Supply one exclusive 64-byte aligned arena per stream. Size zero
 * signals invalid bounds. The stream copies the configuration and borrows
 * images only during push. Zero capacity still advances tracking. Outputs
 * need no initialization. Age counts frames from one. Reset on camera cuts.
 * Limits apply to the full image. max_tracks defaults to 8 (1 through 64). */
enum { CARACAL_FRAME_DISCONTINUITY = 1u };
typedef struct caracal_frame_meta_t {
  uint64_t timestamp_us; /* Informational, zero if unavailable. */
  uint32_t flags, has_camera, has_pose_options, reserved;
  caracal_camera_t camera;
  caracal_pose_options_t pose_options;
} caracal_frame_meta_t;

typedef enum {
  CARACAL_VIDEO_NONE, CARACAL_VIDEO_CURRENT, CARACAL_VIDEO_FUSED,
  CARACAL_VIDEO_PREFIX, CARACAL_VIDEO_STITCH
} caracal_video_source_t;

/* Only verified payloads are returned. A prefix or stitch can complete a
 * preceding display. split_bin is -1 or the first new sensor bin, 0..31. */
typedef struct caracal_data_video_detection_t {
  uint32_t track_id, age_frames, verified, source, looks;
  int32_t split_bin;
  uint32_t payload_bytes, payload_changed;
  uint8_t payload[64];
  double corners[8];
  caracal_pose_t pose;
  uint32_t pose_valid, reserved;
} caracal_data_video_detection_t;

typedef struct caracal_xr_video_detection_t {
  uint32_t track_id, age_frames;
  caracal_xr_detection_t anchor; /* Raw measurement including covariance. */
  double stabilized_corners[8]; /* For display and interaction. */
  caracal_transform_t stabilized_pose;
} caracal_xr_video_detection_t;

typedef struct caracal_video_t caracal_video_t;
typedef struct caracal_video_config_t {
  caracal_config_t detector;
  int32_t max_width, max_height;
  uint32_t max_tracks, max_missed_frames;
} caracal_video_config_t;
CARACAL_API void caracal_video_config_init(caracal_video_config_t *);
CARACAL_API size_t caracal_video_workspace_size(const caracal_video_config_t *);
CARACAL_API caracal_status_t caracal_video_init(
    const caracal_video_config_t *, void *workspace, size_t bytes, caracal_video_t **out);
CARACAL_API caracal_status_t caracal_video_push(
    caracal_video_t *, const caracal_image_t *, caracal_detection_t *out,
    int capacity, int *count);
CARACAL_API caracal_status_t caracal_video_push_with_meta(
    caracal_video_t *, const caracal_image_t *, const caracal_frame_meta_t *,
    caracal_detection_t *out, int capacity, int *count);
CARACAL_API void caracal_video_reset(caracal_video_t *);

typedef struct caracal_xr_video_t caracal_xr_video_t;
typedef struct caracal_xr_video_config_t {
  caracal_xr_config_t detector;
  int32_t max_width, max_height;
  uint32_t max_tracks, max_missed_frames;
} caracal_xr_video_config_t;
CARACAL_API void caracal_xr_video_config_init(caracal_xr_video_config_t *);
CARACAL_API size_t caracal_xr_video_workspace_size(const caracal_xr_video_config_t *);
CARACAL_API caracal_status_t caracal_xr_video_init(
    const caracal_xr_video_config_t *, void *workspace, size_t bytes, caracal_xr_video_t **out);
CARACAL_API caracal_status_t caracal_xr_video_push(
    caracal_xr_video_t *, const caracal_image_t *, caracal_xr_video_detection_t *out,
    int capacity, int *count);
CARACAL_API caracal_status_t caracal_xr_video_push_with_meta(
    caracal_xr_video_t *, const caracal_image_t *, const caracal_frame_meta_t *,
    caracal_xr_video_detection_t *out, int capacity, int *count);
CARACAL_API void caracal_xr_video_reset(caracal_xr_video_t *);

typedef struct caracal_data_video_t caracal_data_video_t;
typedef struct caracal_data_video_config_t {
  caracal_data_config_t detector;
  int32_t max_width, max_height;
  uint32_t max_tracks, max_missed_frames;
} caracal_data_video_config_t;
CARACAL_API void caracal_data_video_config_init(caracal_data_video_config_t *);
CARACAL_API size_t caracal_data_video_workspace_size(const caracal_data_video_config_t *);
CARACAL_API caracal_status_t caracal_data_video_init(
    const caracal_data_video_config_t *, void *workspace, size_t bytes, caracal_data_video_t **out);
CARACAL_API caracal_status_t caracal_data_video_push(
    caracal_data_video_t *, const caracal_image_t *, caracal_data_video_detection_t *out,
    int capacity, int *count);
CARACAL_API caracal_status_t caracal_data_video_push_with_meta(
    caracal_data_video_t *, const caracal_image_t *, const caracal_frame_meta_t *,
    caracal_data_video_detection_t *out, int capacity, int *count);
CARACAL_API void caracal_data_video_reset(caracal_data_video_t *);

/* Every field immediately follows its predecessor, including the tail. */
#define CARACAL_NEXT(T, A, B) (offsetof(T, B) == offsetof(T, A) + sizeof(((T *)0)->A))
typedef char caracal_image_t_layout[(offsetof(caracal_image_t, format) == 0 &&
    CARACAL_NEXT(caracal_image_t, format, width) &&
    CARACAL_NEXT(caracal_image_t, width, height) &&
    CARACAL_NEXT(caracal_image_t, height, reserved) &&
    CARACAL_NEXT(caracal_image_t, reserved, data) &&
    CARACAL_NEXT(caracal_image_t, data, stride_bytes) &&
    CARACAL_NEXT(caracal_image_t, stride_bytes, uv_data) &&
    CARACAL_NEXT(caracal_image_t, uv_data, uv_stride_bytes) &&
    CARACAL_NEXT(caracal_image_t, uv_stride_bytes, v_data) &&
    CARACAL_NEXT(caracal_image_t, v_data, v_stride_bytes) &&
    sizeof(caracal_image_t) == offsetof(caracal_image_t, v_stride_bytes) + sizeof(((caracal_image_t *)0)->v_stride_bytes)) ? 1 : -1];
typedef char caracal_camera_t_layout[(offsetof(caracal_camera_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_camera_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_camera_t, struct_size, model) &&
    CARACAL_NEXT(caracal_camera_t, model, reserved) &&
    CARACAL_NEXT(caracal_camera_t, reserved, fx) &&
    CARACAL_NEXT(caracal_camera_t, fx, fy) &&
    CARACAL_NEXT(caracal_camera_t, fy, cx) &&
    CARACAL_NEXT(caracal_camera_t, cx, cy) &&
    CARACAL_NEXT(caracal_camera_t, cy, k1) &&
    CARACAL_NEXT(caracal_camera_t, k1, k2) &&
    CARACAL_NEXT(caracal_camera_t, k2, k3) &&
    CARACAL_NEXT(caracal_camera_t, k3, k4) &&
    CARACAL_NEXT(caracal_camera_t, k4, p1) &&
    CARACAL_NEXT(caracal_camera_t, p1, p2) &&
    sizeof(caracal_camera_t) == offsetof(caracal_camera_t, p2) + sizeof(((caracal_camera_t *)0)->p2)) ? 1 : -1];
typedef char caracal_pose_options_t_layout[(offsetof(caracal_pose_options_t, has_seed_pose) == 0 &&
    CARACAL_NEXT(caracal_pose_options_t, has_seed_pose, image_height) &&
    CARACAL_NEXT(caracal_pose_options_t, image_height, seed_rotation) &&
    CARACAL_NEXT(caracal_pose_options_t, seed_rotation, seed_translation) &&
    CARACAL_NEXT(caracal_pose_options_t, seed_translation, readout_time_s) &&
    CARACAL_NEXT(caracal_pose_options_t, readout_time_s, ang_vel_rad_s) &&
    CARACAL_NEXT(caracal_pose_options_t, ang_vel_rad_s, lin_vel_m_s) &&
    CARACAL_NEXT(caracal_pose_options_t, lin_vel_m_s, sigma_px) &&
    sizeof(caracal_pose_options_t) == offsetof(caracal_pose_options_t, sigma_px) + sizeof(((caracal_pose_options_t *)0)->sigma_px)) ? 1 : -1];
typedef char caracal_config_t_layout[(offsetof(caracal_config_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_config_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_config_t, struct_size, profile) &&
    CARACAL_NEXT(caracal_config_t, profile, backend) &&
    CARACAL_NEXT(caracal_config_t, backend, detect_flags) &&
    CARACAL_NEXT(caracal_config_t, detect_flags, reserved) &&
    CARACAL_NEXT(caracal_config_t, reserved, side_m) &&
    CARACAL_NEXT(caracal_config_t, side_m, erasure_mask) &&
    CARACAL_NEXT(caracal_config_t, erasure_mask, camera) &&
    CARACAL_NEXT(caracal_config_t, camera, pose_options) &&
    CARACAL_NEXT(caracal_config_t, pose_options, offset_x_px) &&
    CARACAL_NEXT(caracal_config_t, offset_x_px, offset_y_px) &&
    sizeof(caracal_config_t) == offsetof(caracal_config_t, offset_y_px) + sizeof(((caracal_config_t *)0)->offset_y_px)) ? 1 : -1];
typedef char caracal_workspace_t_layout[(offsetof(caracal_workspace_t, data) == 0 &&
    CARACAL_NEXT(caracal_workspace_t, data, bytes) &&
    sizeof(caracal_workspace_t) == offsetof(caracal_workspace_t, bytes) + sizeof(((caracal_workspace_t *)0)->bytes)) ? 1 : -1];
typedef char caracal_detection_t_layout[(offsetof(caracal_detection_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_detection_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_detection_t, struct_size, id) &&
    CARACAL_NEXT(caracal_detection_t, id, pose_valid) &&
    CARACAL_NEXT(caracal_detection_t, pose_valid, mirrored) &&
    CARACAL_NEXT(caracal_detection_t, mirrored, inverted) &&
    CARACAL_NEXT(caracal_detection_t, inverted, tier) &&
    CARACAL_NEXT(caracal_detection_t, tier, mesh_count) &&
    CARACAL_NEXT(caracal_detection_t, mesh_count, corners) &&
    CARACAL_NEXT(caracal_detection_t, corners, rotation) &&
    CARACAL_NEXT(caracal_detection_t, rotation, translation) &&
    CARACAL_NEXT(caracal_detection_t, translation, reproj_err_px) &&
    CARACAL_NEXT(caracal_detection_t, reproj_err_px, confidence) &&
    CARACAL_NEXT(caracal_detection_t, confidence, vtc_bits) &&
    CARACAL_NEXT(caracal_detection_t, vtc_bits, margin) &&
    CARACAL_NEXT(caracal_detection_t, margin, mesh_xy) &&
    CARACAL_NEXT(caracal_detection_t, mesh_xy, pose_ambiguity) &&
    CARACAL_NEXT(caracal_detection_t, pose_ambiguity, pose_cov) &&
    CARACAL_NEXT(caracal_detection_t, pose_cov, covariance_valid) &&
    CARACAL_NEXT(caracal_detection_t, covariance_valid, profile) &&
    CARACAL_NEXT(caracal_detection_t, profile, board_h) &&
    CARACAL_NEXT(caracal_detection_t, board_h, track_id) &&
    CARACAL_NEXT(caracal_detection_t, track_id, age_frames) &&
    sizeof(caracal_detection_t) == offsetof(caracal_detection_t, age_frames) + sizeof(((caracal_detection_t *)0)->age_frames)) ? 1 : -1];
typedef char caracal_point_t_layout[(offsetof(caracal_point_t, obj_x) == 0 &&
    CARACAL_NEXT(caracal_point_t, obj_x, obj_y) &&
    CARACAL_NEXT(caracal_point_t, obj_y, img_x) &&
    CARACAL_NEXT(caracal_point_t, img_x, img_y) &&
    sizeof(caracal_point_t) == offsetof(caracal_point_t, img_y) + sizeof(((caracal_point_t *)0)->img_y)) ? 1 : -1];
typedef char caracal_view_t_layout[(offsetof(caracal_view_t, points) == 0 &&
    CARACAL_NEXT(caracal_view_t, points, count) &&
    sizeof(caracal_view_t) == 2 * sizeof(void *)) ? 1 : -1];
typedef char caracal_transform_t_layout[(offsetof(caracal_transform_t, rotation) == 0 &&
    CARACAL_NEXT(caracal_transform_t, rotation, translation) &&
    sizeof(caracal_transform_t) == offsetof(caracal_transform_t, translation) + sizeof(((caracal_transform_t *)0)->translation)) ? 1 : -1];
typedef char caracal_pose_t_layout[(offsetof(caracal_pose_t, pose) == 0 &&
    CARACAL_NEXT(caracal_pose_t, pose, reproj_err_px) &&
    CARACAL_NEXT(caracal_pose_t, reproj_err_px, pose_ambiguity) &&
    CARACAL_NEXT(caracal_pose_t, pose_ambiguity, pose_cov) &&
    CARACAL_NEXT(caracal_pose_t, pose_cov, covariance_valid) &&
    CARACAL_NEXT(caracal_pose_t, covariance_valid, matched_markers) &&
    CARACAL_NEXT(caracal_pose_t, matched_markers, inliers) &&
    CARACAL_NEXT(caracal_pose_t, inliers, iterations) &&
    sizeof(caracal_pose_t) == offsetof(caracal_pose_t, iterations) + sizeof(((caracal_pose_t *)0)->iterations)) ? 1 : -1];
typedef char caracal_rig_marker_t_layout[(offsetof(caracal_rig_marker_t, id) == 0 &&
    CARACAL_NEXT(caracal_rig_marker_t, id, profile) &&
    CARACAL_NEXT(caracal_rig_marker_t, profile, side_m) &&
    CARACAL_NEXT(caracal_rig_marker_t, side_m, marker_to_rig) &&
    CARACAL_NEXT(caracal_rig_marker_t, marker_to_rig, view) &&
    sizeof(caracal_rig_marker_t) == offsetof(caracal_rig_marker_t, view) + sizeof(((caracal_rig_marker_t *)0)->view)) ? 1 : -1];
typedef char caracal_view_result_t_layout[(offsetof(caracal_view_result_t, pose) == 0 &&
    CARACAL_NEXT(caracal_view_result_t, pose, rms_px) &&
    CARACAL_NEXT(caracal_view_result_t, rms_px, inliers) &&
    CARACAL_NEXT(caracal_view_result_t, inliers, reserved) &&
    sizeof(caracal_view_result_t) == offsetof(caracal_view_result_t, reserved) + sizeof(((caracal_view_result_t *)0)->reserved)) ? 1 : -1];
typedef char caracal_calibration_t_layout[(offsetof(caracal_calibration_t, camera) == 0 &&
    CARACAL_NEXT(caracal_calibration_t, camera, rms_px) &&
    CARACAL_NEXT(caracal_calibration_t, rms_px, sigma_fx) &&
    CARACAL_NEXT(caracal_calibration_t, sigma_fx, sigma_fy) &&
    CARACAL_NEXT(caracal_calibration_t, sigma_fy, sigma_cx) &&
    CARACAL_NEXT(caracal_calibration_t, sigma_cx, sigma_cy) &&
    CARACAL_NEXT(caracal_calibration_t, sigma_cy, sigma_dist) &&
    CARACAL_NEXT(caracal_calibration_t, sigma_dist, min_tilt_deg) &&
    CARACAL_NEXT(caracal_calibration_t, min_tilt_deg, max_tilt_deg) &&
    CARACAL_NEXT(caracal_calibration_t, max_tilt_deg, tilt_span_deg) &&
    CARACAL_NEXT(caracal_calibration_t, tilt_span_deg, tilt_std_deg) &&
    CARACAL_NEXT(caracal_calibration_t, tilt_std_deg, inliers) &&
    CARACAL_NEXT(caracal_calibration_t, inliers, iterations) &&
    CARACAL_NEXT(caracal_calibration_t, iterations, flags) &&
    CARACAL_NEXT(caracal_calibration_t, flags, filled_cells) &&
    CARACAL_NEXT(caracal_calibration_t, filled_cells, cell_counts) &&
    CARACAL_NEXT(caracal_calibration_t, cell_counts, fov_coverage_mask) &&
    CARACAL_NEXT(caracal_calibration_t, fov_coverage_mask, reserved) &&
    CARACAL_NEXT(caracal_calibration_t, reserved, yaw_std_deg) &&
    CARACAL_NEXT(caracal_calibration_t, yaw_std_deg, pitch_std_deg) &&
    CARACAL_NEXT(caracal_calibration_t, pitch_std_deg, roll_std_deg) &&
    sizeof(caracal_calibration_t) == offsetof(caracal_calibration_t, roll_std_deg) + sizeof(((caracal_calibration_t *)0)->roll_std_deg)) ? 1 : -1];
typedef char caracal_stereo_t_layout[(offsetof(caracal_stereo_t, camera1_to_camera2) == 0 &&
    CARACAL_NEXT(caracal_stereo_t, camera1_to_camera2, rms_px) &&
    CARACAL_NEXT(caracal_stereo_t, rms_px, rms_left_px) &&
    CARACAL_NEXT(caracal_stereo_t, rms_left_px, rms_right_px) &&
    CARACAL_NEXT(caracal_stereo_t, rms_right_px, baseline_m) &&
    CARACAL_NEXT(caracal_stereo_t, baseline_m, sigma_baseline_m) &&
    CARACAL_NEXT(caracal_stereo_t, sigma_baseline_m, pose_cov) &&
    CARACAL_NEXT(caracal_stereo_t, pose_cov, inliers) &&
    CARACAL_NEXT(caracal_stereo_t, inliers, iterations) &&
    CARACAL_NEXT(caracal_stereo_t, iterations, covariance_valid) &&
    CARACAL_NEXT(caracal_stereo_t, covariance_valid, reserved) &&
    sizeof(caracal_stereo_t) == offsetof(caracal_stereo_t, reserved) + sizeof(((caracal_stereo_t *)0)->reserved)) ? 1 : -1];
typedef char caracal_hand_eye_t_layout[(offsetof(caracal_hand_eye_t, transform) == 0 &&
    CARACAL_NEXT(caracal_hand_eye_t, transform, rot_err_rad) &&
    CARACAL_NEXT(caracal_hand_eye_t, rot_err_rad, trans_err_m) &&
    CARACAL_NEXT(caracal_hand_eye_t, trans_err_m, pose_cov) &&
    CARACAL_NEXT(caracal_hand_eye_t, pose_cov, iterations) &&
    CARACAL_NEXT(caracal_hand_eye_t, iterations, covariance_valid) &&
    sizeof(caracal_hand_eye_t) == offsetof(caracal_hand_eye_t, covariance_valid) + sizeof(((caracal_hand_eye_t *)0)->covariance_valid)) ? 1 : -1];
typedef char caracal_score_t_layout[(offsetof(caracal_score_t, id) == 0 &&
    CARACAL_NEXT(caracal_score_t, id, best) &&
    CARACAL_NEXT(caracal_score_t, best, next) &&
    CARACAL_NEXT(caracal_score_t, next, rot) &&
    CARACAL_NEXT(caracal_score_t, rot, mirrored) &&
    CARACAL_NEXT(caracal_score_t, mirrored, inverted) &&
    CARACAL_NEXT(caracal_score_t, inverted, reserved) &&
    sizeof(caracal_score_t) == offsetof(caracal_score_t, reserved) + sizeof(((caracal_score_t *)0)->reserved)) ? 1 : -1];
typedef char caracal_render_options_t_layout[(offsetof(caracal_render_options_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_render_options_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_render_options_t, struct_size, profile) &&
    CARACAL_NEXT(caracal_render_options_t, profile, id) &&
    CARACAL_NEXT(caracal_render_options_t, id, pixels) &&
    CARACAL_NEXT(caracal_render_options_t, pixels, black) &&
    CARACAL_NEXT(caracal_render_options_t, black, white) &&
    CARACAL_NEXT(caracal_render_options_t, white, logo) &&
    CARACAL_NEXT(caracal_render_options_t, logo, side_mm) &&
    CARACAL_NEXT(caracal_render_options_t, side_mm, quiet) &&
    CARACAL_NEXT(caracal_render_options_t, quiet, logo_width) &&
    CARACAL_NEXT(caracal_render_options_t, logo_width, logo_height) &&
    sizeof(caracal_render_options_t) == offsetof(caracal_render_options_t, logo_height) + sizeof(((caracal_render_options_t *)0)->logo_height)) ? 1 : -1];
typedef char caracal_xr_print_t_layout[(offsetof(caracal_xr_print_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_xr_print_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_xr_print_t, struct_size, print) &&
    CARACAL_NEXT(caracal_xr_print_t, print, tenant) &&
    CARACAL_NEXT(caracal_xr_print_t, tenant, key_mode) &&
    CARACAL_NEXT(caracal_xr_print_t, key_mode, reserved) &&
    CARACAL_NEXT(caracal_xr_print_t, reserved, key) &&
    CARACAL_NEXT(caracal_xr_print_t, key, side_m) &&
    sizeof(caracal_xr_print_t) == offsetof(caracal_xr_print_t, side_m) + sizeof(((caracal_xr_print_t *)0)->side_m)) ? 1 : -1];
typedef char caracal_xr_config_t_layout[(offsetof(caracal_xr_config_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_xr_config_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_xr_config_t, struct_size, backend) &&
    CARACAL_NEXT(caracal_xr_config_t, backend, reserved) &&
    CARACAL_NEXT(caracal_xr_config_t, reserved, marker) &&
    CARACAL_NEXT(caracal_xr_config_t, marker, camera) &&
    CARACAL_NEXT(caracal_xr_config_t, camera, pose_options) &&
    sizeof(caracal_xr_config_t) == offsetof(caracal_xr_config_t, pose_options) + sizeof(((caracal_xr_config_t *)0)->pose_options)) ? 1 : -1];
typedef char caracal_xr_detection_t_layout[(offsetof(caracal_xr_detection_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_xr_detection_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_xr_detection_t, struct_size, print) &&
    CARACAL_NEXT(caracal_xr_detection_t, print, tenant) &&
    CARACAL_NEXT(caracal_xr_detection_t, tenant, payload_bits) &&
    CARACAL_NEXT(caracal_xr_detection_t, payload_bits, extrapolated_mask) &&
    CARACAL_NEXT(caracal_xr_detection_t, extrapolated_mask, point_count) &&
    CARACAL_NEXT(caracal_xr_detection_t, point_count, tests) &&
    CARACAL_NEXT(caracal_xr_detection_t, tests, payload) &&
    CARACAL_NEXT(caracal_xr_detection_t, payload, visible) &&
    CARACAL_NEXT(caracal_xr_detection_t, visible, reserved) &&
    CARACAL_NEXT(caracal_xr_detection_t, reserved, corners) &&
    CARACAL_NEXT(caracal_xr_detection_t, corners, pose) &&
    CARACAL_NEXT(caracal_xr_detection_t, pose, points) &&
    CARACAL_NEXT(caracal_xr_detection_t, points, visible_cells) &&
    CARACAL_NEXT(caracal_xr_detection_t, visible_cells, hard_errors) &&
    sizeof(caracal_xr_detection_t) == offsetof(caracal_xr_detection_t, hard_errors) + sizeof(((caracal_xr_detection_t *)0)->hard_errors)) ? 1 : -1];
typedef char caracal_data_print_t_layout[(offsetof(caracal_data_print_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_data_print_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_data_print_t, struct_size, size) &&
    CARACAL_NEXT(caracal_data_print_t, size, tenant) &&
    CARACAL_NEXT(caracal_data_print_t, tenant, key_mode) &&
    CARACAL_NEXT(caracal_data_print_t, key_mode, reserved) &&
    CARACAL_NEXT(caracal_data_print_t, reserved, key) &&
    CARACAL_NEXT(caracal_data_print_t, key, side_m) &&
    sizeof(caracal_data_print_t) == offsetof(caracal_data_print_t, side_m) + sizeof(((caracal_data_print_t *)0)->side_m)) ? 1 : -1];
typedef char caracal_data_config_t_layout[(offsetof(caracal_data_config_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_data_config_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_data_config_t, struct_size, backend) &&
    CARACAL_NEXT(caracal_data_config_t, backend, effort) &&
    CARACAL_NEXT(caracal_data_config_t, effort, max_verify_calls) &&
    CARACAL_NEXT(caracal_data_config_t, max_verify_calls, reserved) &&
    CARACAL_NEXT(caracal_data_config_t, reserved, marker) &&
    CARACAL_NEXT(caracal_data_config_t, marker, camera) &&
    CARACAL_NEXT(caracal_data_config_t, camera, pose_options) &&
    sizeof(caracal_data_config_t) == offsetof(caracal_data_config_t, pose_options) + sizeof(((caracal_data_config_t *)0)->pose_options)) ? 1 : -1];
typedef char caracal_data_detection_t_layout[(offsetof(caracal_data_detection_t, abi_version) == 0 &&
    CARACAL_NEXT(caracal_data_detection_t, abi_version, struct_size) &&
    CARACAL_NEXT(caracal_data_detection_t, struct_size, size) &&
    CARACAL_NEXT(caracal_data_detection_t, size, tenant) &&
    CARACAL_NEXT(caracal_data_detection_t, tenant, payload_bytes) &&
    CARACAL_NEXT(caracal_data_detection_t, payload_bytes, verify_calls) &&
    CARACAL_NEXT(caracal_data_detection_t, verify_calls, mask_id) &&
    CARACAL_NEXT(caracal_data_detection_t, mask_id, reserved) &&
    CARACAL_NEXT(caracal_data_detection_t, reserved, payload) &&
    CARACAL_NEXT(caracal_data_detection_t, payload, corners) &&
    CARACAL_NEXT(caracal_data_detection_t, corners, pose) &&
    sizeof(caracal_data_detection_t) == offsetof(caracal_data_detection_t, pose) + sizeof(((caracal_data_detection_t *)0)->pose)) ? 1 : -1];
typedef char caracal_frame_meta_t_layout[(offsetof(caracal_frame_meta_t, timestamp_us) == 0 &&
    CARACAL_NEXT(caracal_frame_meta_t, timestamp_us, flags) &&
    CARACAL_NEXT(caracal_frame_meta_t, flags, has_camera) &&
    CARACAL_NEXT(caracal_frame_meta_t, has_camera, has_pose_options) &&
    CARACAL_NEXT(caracal_frame_meta_t, has_pose_options, reserved) &&
    CARACAL_NEXT(caracal_frame_meta_t, reserved, camera) &&
    CARACAL_NEXT(caracal_frame_meta_t, camera, pose_options) &&
    sizeof(caracal_frame_meta_t) == offsetof(caracal_frame_meta_t, pose_options) + sizeof(((caracal_frame_meta_t *)0)->pose_options)) ? 1 : -1];
typedef char caracal_data_video_detection_t_layout[(offsetof(caracal_data_video_detection_t, track_id) == 0 &&
    CARACAL_NEXT(caracal_data_video_detection_t, track_id, age_frames) &&
    CARACAL_NEXT(caracal_data_video_detection_t, age_frames, verified) &&
    CARACAL_NEXT(caracal_data_video_detection_t, verified, source) &&
    CARACAL_NEXT(caracal_data_video_detection_t, source, looks) &&
    CARACAL_NEXT(caracal_data_video_detection_t, looks, split_bin) &&
    CARACAL_NEXT(caracal_data_video_detection_t, split_bin, payload_bytes) &&
    CARACAL_NEXT(caracal_data_video_detection_t, payload_bytes, payload_changed) &&
    CARACAL_NEXT(caracal_data_video_detection_t, payload_changed, payload) &&
    CARACAL_NEXT(caracal_data_video_detection_t, payload, corners) &&
    CARACAL_NEXT(caracal_data_video_detection_t, corners, pose) &&
    CARACAL_NEXT(caracal_data_video_detection_t, pose, pose_valid) &&
    CARACAL_NEXT(caracal_data_video_detection_t, pose_valid, reserved) &&
    sizeof(caracal_data_video_detection_t) == offsetof(caracal_data_video_detection_t, reserved) + sizeof(((caracal_data_video_detection_t *)0)->reserved)) ? 1 : -1];
typedef char caracal_xr_video_detection_t_layout[(offsetof(caracal_xr_video_detection_t, track_id) == 0 &&
    CARACAL_NEXT(caracal_xr_video_detection_t, track_id, age_frames) &&
    CARACAL_NEXT(caracal_xr_video_detection_t, age_frames, anchor) &&
    CARACAL_NEXT(caracal_xr_video_detection_t, anchor, stabilized_corners) &&
    CARACAL_NEXT(caracal_xr_video_detection_t, stabilized_corners, stabilized_pose) &&
    sizeof(caracal_xr_video_detection_t) == offsetof(caracal_xr_video_detection_t, stabilized_pose) + sizeof(((caracal_xr_video_detection_t *)0)->stabilized_pose)) ? 1 : -1];
typedef char caracal_video_config_t_layout[(offsetof(caracal_video_config_t, detector) == 0 &&
    CARACAL_NEXT(caracal_video_config_t, detector, max_width) &&
    CARACAL_NEXT(caracal_video_config_t, max_width, max_height) &&
    CARACAL_NEXT(caracal_video_config_t, max_height, max_tracks) &&
    CARACAL_NEXT(caracal_video_config_t, max_tracks, max_missed_frames) &&
    sizeof(caracal_video_config_t) == offsetof(caracal_video_config_t, max_missed_frames) + sizeof(((caracal_video_config_t *)0)->max_missed_frames)) ? 1 : -1];
typedef char caracal_xr_video_config_t_layout[(offsetof(caracal_xr_video_config_t, detector) == 0 &&
    CARACAL_NEXT(caracal_xr_video_config_t, detector, max_width) &&
    CARACAL_NEXT(caracal_xr_video_config_t, max_width, max_height) &&
    CARACAL_NEXT(caracal_xr_video_config_t, max_height, max_tracks) &&
    CARACAL_NEXT(caracal_xr_video_config_t, max_tracks, max_missed_frames) &&
    sizeof(caracal_xr_video_config_t) == offsetof(caracal_xr_video_config_t, max_missed_frames) + sizeof(((caracal_xr_video_config_t *)0)->max_missed_frames)) ? 1 : -1];
typedef char caracal_data_video_config_t_layout[(offsetof(caracal_data_video_config_t, detector) == 0 &&
    CARACAL_NEXT(caracal_data_video_config_t, detector, max_width) &&
    CARACAL_NEXT(caracal_data_video_config_t, max_width, max_height) &&
    CARACAL_NEXT(caracal_data_video_config_t, max_height, max_tracks) &&
    CARACAL_NEXT(caracal_data_video_config_t, max_tracks, max_missed_frames) &&
    sizeof(caracal_data_video_config_t) == offsetof(caracal_data_video_config_t, max_missed_frames) + sizeof(((caracal_data_video_config_t *)0)->max_missed_frames)) ? 1 : -1];
#undef CARACAL_NEXT

#ifdef __cplusplus
}
#endif
#endif
