#include "caracal_ms/caracal_ms.h"
#ifdef CARACAL_MS_ABI_STANDALONE_MAIN
#include <stdio.h>
#include <stdlib.h>
#endif

int caracal_ms_abi_probe(void) {
  cms_print m1 = {CMS_M1, 80};
  cms_print m3 = {CMS_M3, 0};
  int8_t samples[64];
  cms_score sc = {0};
  for (int i = 0; i < 64; ++i) {
    int sum = 0;
    for (int b = 0; b < 7; ++b)
      for (int a = 0; a < 7; ++a)
        sum += cms_ink(m1, 93, ((i % 8) + 1.5 + (a + 0.5) / 7.0) / 11.0 - 0.5,
                       ((i / 8) + 1.5 + (b + 0.5) / 7.0) / 11.0 - 0.5);
    samples[i] = (int8_t)(sum >= 25 ? 96 : -96);
  }
  return cms_available(CMS_SCALAR) == 1 &&
         cms_coarse(samples, CMS_AUTO, &sc) == 0 &&
         (sc.state / 16) == 93 && (sc.state & 15) == 0 &&
         cms_workspace_size(640, 480) > 0 &&
         cms_workspace_size(0, 0) == 0 &&
         cms_ink(m1, 3664, 0.0, 0.0) == -1 &&
         cms_ink(m3, 3664, 0.0, 0.0) == -1 &&
         cms_ink(m3, 93, 0.0, 0.0) >= 0;
}

#ifdef CARACAL_MS_ABI_STANDALONE_MAIN
int main(void) {
  if (!caracal_ms_abi_probe()) {
    fprintf(stderr, "FAIL: caracal_ms_abi_probe\n");
    return 1;
  }
  enum { W = 480, H = 480 };
  uint8_t *frame = (uint8_t *)malloc((size_t)W * H);
  size_t ws_bytes = cms_workspace_size(W, H);
  void *ws = malloc(ws_bytes);
  if (!frame || !ws)
    return 1;
  cms_design designs[2] = {CMS_M1, CMS_M3};
  for (int di = 0; di < 2; ++di) {
    cms_print pr = {designs[di], designs[di] == CMS_M1 ? 80 : 0};
    cms_config cfg = {pr, 600.0, 600.0, 239.5, 239.5, 1.0};
    double scales[2] = {220.0, 2700.0};
    for (int si = 0; si < 2; ++si) {
      double px = scales[si];
      for (int y = 0; y < H; ++y) {
        for (int x = 0; x < W; ++x) {
          int bit = cms_ink(pr, 195, (x - 239.5) / px, (y - 239.5) / px);
          frame[y * W + x] = (uint8_t)(bit < 0 ? 128 : bit * 223 + 12);
        }
      }
      cms_detection det;
      int n = cms_detect(&cfg, ws, ws_bytes, frame, W, H, W, &det);
      if (n != 1 || det.id != 195 || det.band != (si == 0 ? 1 : 3)) {
        fprintf(stderr, "FAIL: cms_detect design=%d scale=%d got n=%d id=%d band=%d\n",
                (int)designs[di], si, n, det.id, det.band);
        free(ws);
        free(frame);
        return 1;
      }
    }
  }
  free(ws);
  free(frame);
  printf("Verified C99 caracal_ms shared library ABI (5/5 symbols, M1+M3 bands 1&3)\n");
  return 0;
}
#endif
