#include "caracal/caracal.h"
int caracal_abi_probe(void) {
  caracal_config_t config = {.profile = CARACAL_FAR, .side_m = 0.5};
  const caracal_workspace_t empty = {0};
  return caracal_detect(&config, empty, NULL, 32, 32, 32, NULL, 0) == -1 &&
         caracal_workspace_size(0, 0) == 0 &&
         caracal_ink(CARACAL_GRID, 4096, 0, 0, 0) == -1;
}
