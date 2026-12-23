#ifndef CARACAL_H
#define CARACAL_H
#include <stddef.h>
#include <stdint.h>
#define CARACAL_VERSION_MAJOR 1
#define CARACAL_VERSION_MINOR 0
#define CARACAL_VERSION_PATCH 0
#define CARACAL_ABI_VERSION 1u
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
  CARACAL_UNSUPPORTED_BACKEND
} caracal_status_t;
typedef enum {
  CARACAL_FAR,
  CARACAL_GRID,
  CARACAL_ARRAY16,
  CARACAL_M1,
  CARACAL_M3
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
  CARACAL_FLAG_MULTIPLE = 16,
  CARACAL_FLAG_UNDISTORT = 32,
  CARACAL_FLAG_FAST = 64
} caracal_detect_flags_t;
/* Integer pixel centers, coefficients in normalized camera coordinates.
   Brown uses k1..3 and p1,p2. KB uses k1..4 in radians. */
typedef struct {
  uint32_t abi_version, struct_size, model, reserved;
  double fx, fy, cx, cy, k1, k2, k3, k4, p1, p2;
} caracal_camera_t;
typedef struct {
  uint32_t abi_version, struct_size, profile, backend, detect_flags, reserved;
  double side_m;
  uint64_t erasure_mask; /* FAR/GRID only, <=16 canonical bits x+8*y */
  caracal_camera_t camera;
} caracal_config_t;
typedef struct {
  void *data;
  size_t bytes;
} caracal_workspace_t;
/* Canonical corners of the whole print, excluding extra quiet zone.
   0 ----> 1    +x right, +y down, +z forward
   |       |    row-major object-to-camera rotation, t in meters
   3 ----- 2    reflect object x before R when mirrored
   tier 1 = coarse, 3 = local lattice. RMSE uses all four image corners.
   Evidence and margin are profile-specific, not probabilities. */
typedef struct {
  uint32_t abi_version, struct_size;
  int32_t id, pose_valid, mirrored, inverted, tier, mesh_count;
  double corners[8], rotation[9], translation[3], reproj_err_px, confidence,
      vtc_bits, margin, mesh_xy[450];
} caracal_detection_t;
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
   IDs 0..3663 except ARRAY16 (0..4095). Invalid input returns -1. */
CARACAL_API double caracal_print_width(int profile);
CARACAL_API int caracal_ink(int profile, int id, double width, double u,
                            double v);
/* FAR/GRID D4 x polarity maximum likelihood. Positive samples favor white.
   Lowest ID then state wins ties. Returns 0 on success, -1 on error. */
CARACAL_API int caracal_score(const int8_t samples[64], int backend,
                              caracal_score_t *);
#ifdef __cplusplus
}
#endif
#endif
