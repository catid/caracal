#ifndef CARACAL_H
#define CARACAL_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef enum { CARACAL_FAR, CARACAL_GRID, CARACAL_ARRAY16 } caracal_profile_t;
typedef enum {
  CARACAL_AUTO,
  CARACAL_SCALAR,
  CARACAL_AVX2,
  CARACAL_AVX512BW,
  CARACAL_NEON
} caracal_backend_t;
typedef struct caracal_config_t {
  caracal_profile_t profile;
  double fx, fy, cx, cy, side_m;
  /* Zero selects the profile default. For print experiments only, in cells. */
  double print_width;
  int multiple;
  /* Canonical 8x8 payload cells, bit x+8*y. Zero for normal prints.
     Nonzero requires an outer quad (FAR or GRID). Rebuild ABI clients. */
#ifdef __cplusplus
  uint64_t erasure_mask = 0;
#else
  uint64_t erasure_mask;
#endif
} caracal_config_t;
typedef struct caracal_workspace_t {
  void *data;
  size_t bytes;
} caracal_workspace_t;
typedef struct caracal_detection_t {
  int id, pose_valid;
  /* TL, TR, BR, BL of the whole print, integer pixel centers. Row-major
     object-to-camera rotation, +x right +y down, translation in meters. */
  double corners[8], rotation[9], translation[3], vtc_bits, margin;
  int mesh_count;
  double mesh_xy[450];
} caracal_detection_t;
typedef struct caracal_score_t {
  int id, best, next;
} caracal_score_t;
/* Storage need not be aligned. Use separate storage per simultaneous call.
   Returns detection count or -1 on invalid arguments. */
size_t caracal_workspace_size(int width, int height);
int caracal_detect(const caracal_config_t *config,
                   caracal_workspace_t workspace, const uint8_t *gray,
                   int width, int height, int stride, caracal_detection_t *out,
                   int capacity);
double caracal_print_width(caracal_profile_t profile);
/* Binary print at normalized coordinates [-.5,.5]. Black=0, white=1.
   All families have IDs 0..4095. Invalid inputs return -1. */
int caracal_ink(caracal_profile_t profile, int id, double width, double u,
                double v);
int caracal_available(caracal_backend_t backend);
/* One FAR or GRID orientation. Lowest ID wins ties. next includes ties.
 * Positive values favor white. Returns -1 for unsupported ISA.
 */
int caracal_score(const int8_t samples[64], caracal_backend_t backend,
                  caracal_score_t *score);
#ifdef __cplusplus
}
#endif
#endif
