#include "caracal/caracal.h"
#ifdef CARACAL_ABI_STANDALONE_MAIN
#include <stdio.h>
#include <stdlib.h>
#endif

int caracal_abi_probe(void) {
  caracal_config_t config = {
      .profile = CARACAL_FAR,
      .side_m = 0.5,
      .detect_flags = CARACAL_FLAG_NONE,
  };
  const caracal_workspace_t empty = {0};
  int8_t samples[64];
  caracal_score_t sc = {0};
  for (int i = 0; i < 64; ++i)
    samples[i] = (int8_t)(caracal_ink(CARACAL_FAR, 93, 0.0,
                                      ((i % 8) + 2.5) / 12.0 - 0.5,
                                      ((i / 8) + 2.5) / 12.0 - 0.5)
                              ? 96
                              : -96);
  return caracal_available(CARACAL_SCALAR) == 1 &&
         caracal_score(samples, CARACAL_AUTO, &sc) == 0 && sc.id == 93 &&
         sc.mirrored == 0 && sc.inverted == 0 &&
         caracal_print_width(CARACAL_GRID) == 11.0 &&
         caracal_detect(&config, empty, NULL, 32, 32, 32, NULL, 0) == -1 &&
         caracal_workspace_size(0, 0) == 0 &&
         caracal_ink(CARACAL_FAR, 3664, 0, 0, 0) == -1 &&
         caracal_ink(CARACAL_GRID, 3664, 0, 0, 0) == -1 &&
         caracal_ink(CARACAL_ARRAY16, 4096, 0, 0, 0) == -1;
}

#ifdef CARACAL_ABI_STANDALONE_MAIN
int main(void) {
  if (!caracal_abi_probe()) {
    fprintf(stderr, "FAIL: caracal_abi_probe\n");
    return 1;
  }
  enum { W = 320, H = 240, STRIDE = 384, TAG = 132 };
  uint8_t *gray = (uint8_t *)malloc((size_t)STRIDE * H);
  size_t ws_bytes = caracal_workspace_size(W, H);
  void *ws_mem = malloc(ws_bytes);
  if (!gray || !ws_mem)
    return 1;
  for (int i = 0; i < STRIDE * H; ++i)
    gray[i] = 140;
  for (int y = 0; y < TAG; ++y) {
    for (int x = 0; x < TAG; ++x) {
      double u = (x + 0.5) / TAG - 0.5;
      double v = (y + 0.5) / TAG - 0.5;
      int ink = caracal_ink(CARACAL_GRID, 93, 0.0, u, v);
      gray[((H - TAG) / 2 + y) * STRIDE + (W - TAG) / 2 + x] =
          (uint8_t)(ink ? 232 : 16);
    }
  }
  caracal_config_t cfg = {
      .profile = CARACAL_GRID,
      .fx = 400.0,
      .fy = 400.0,
      .cx = (W - 1) * 0.5,
      .cy = (H - 1) * 0.5,
      .side_m = 0.30,
      .detect_flags = CARACAL_FLAG_NONE,
  };
  caracal_workspace_t ws = {ws_mem, ws_bytes};
  caracal_detection_t det;
  int n = caracal_detect(&cfg, ws, gray, W, H, STRIDE, &det, 1);
  free(ws_mem);
  free(gray);
  if (n != 1 || det.id != 93 || !det.pose_valid || det.mirrored || det.inverted) {
    fprintf(stderr, "FAIL: shared C99 caracal_detect\n");
    return 1;
  }
  printf("Verified C99 shared library ABI (6/6 symbols, padded stride=%d)\n", STRIDE);
  return 0;
}
#endif
