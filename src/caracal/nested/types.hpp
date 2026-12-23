#pragma once
#include "caracal/caracal.h"
typedef enum { CMS_M1, CMS_M3 } cms_design;
using cms_backend = caracal_backend_t;
typedef struct cms_print {
  cms_design design;
  int fill;
  caracal_backend_t backend =
      CARACAL_AUTO; /* M1 white percentage, 0 selects 80. Use 0 for other
                       designs. */
} cms_print;
typedef struct cms_config {
  cms_print print;
  double fx, fy, cx, cy, gamma;
  double side_m = .5;
  bool fast = false;
  bool refine = true; /* integer pixel centers, gamma 0 means linear */
} cms_config;
typedef struct {
  int id, band, mirrored, inverted; /* band 1 coarse, 3 fine */
  double rotation[9], translation[3], corners[8], confidence;
} cms_detection;
typedef struct {
  int state, best, next;
} cms_score;
/* IDs 0..3663. Black 0, white 1. Invalid arguments return -1. */
int cms_ink(cms_print print, int id, double u, double v);
/* Allocate once per concurrent reader. Detect returns 1, 0 or -1 on error. */
size_t cms_workspace_size(int width, int height);
int cms_detect(const cms_config *cfg, void *scratch, size_t bytes,
               const uint8_t *image, int width, int height, int stride,
               cms_detection *out);
/* state -1 rejects an unassigned or tied maximum. next bounds the runner-up.
 * state = 16*id + clockwise_quarters + 4*mirror_x_before_rotation + 8*invert */
int cms_coarse(const int8_t samples[64], cms_backend backend, cms_score *out);
int cms_available(cms_backend backend);
