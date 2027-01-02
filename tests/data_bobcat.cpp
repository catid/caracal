#include "../tests/image.hpp"
// Exercise the real detector and verifier, substituting only the channel
// samples at the C99 boundary. Each concurrent caller owns its workspace.
#include <bobcat/bobcat.h>
#include <caracal/caracal.h>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <thread>
#include <vector>

#define CHECK(x) do { if (!(x)) { std::fprintf(stderr, "line %d: %s\n", __LINE__, #x); std::abort(); } } while (0)

namespace {
struct Tag {
  unsigned size, n, k, grid_hash;
  int cells;
  uint64_t fingerprint;
};
constexpr Tag tags[] = {
    {CARACAL_DATA_16B, 336, 168, 0xd2a02f05u, 26, UINT64_C(0xf878bed6bd043225)},
    {CARACAL_DATA_32B, 592, 296, 0xbc5e024au, 32, UINT64_C(0xb4b01dac9afccd67)},
    {CARACAL_DATA_64B, 1024, 552, 0xf67ca9dau, 40, UINT64_C(0x51675960b65069ae)},
};
enum class Channel { normal, minimum, clipped, erased };
thread_local Channel channel;
thread_local unsigned calls;
thread_local const Tag *tag;
thread_local unsigned effort;
} // namespace

extern "C" decltype(bobcat_decode_soft) __real_bobcat_decode_soft;
extern "C" bobcat_status_t __wrap_bobcat_decode_soft(
    uint32_t n, uint32_t k, const int8_t *llr, const bobcat_decode_opts_t *opts,
    void *work, size_t bytes, uint8_t *out, bobcat_diag_t *diag) {
  ++calls;
  CHECK(n == tag->n && k == tag->k);
  CHECK(opts->effort == effort && opts->flags == BOBCAT_FLAG_LOW_RAM_32K);
  CHECK(opts->isa == (effort % 2 ? BOBCAT_ISA_AUTO : BOBCAT_ISA_SCALAR));
  CHECK(opts->verify_cb && opts->verify_ctx);
  CHECK(bytes == 32768 && bytes == bobcat_scratch_bytes(n, k, opts->effort, opts->flags));
  CHECK(reinterpret_cast<uintptr_t>(work) % bobcat_workspace_alignment() == 0);

  alignas(64) int8_t shifted[1025];
  for (unsigned i = 0; i < n; ++i) {
    int8_t v = llr[i];
    if (channel == Channel::erased) v = 0;
    if (v < 0 && channel == Channel::minimum) v = -128;
    if (v < 0 && channel == Channel::clipped) v = -127;
    shifted[1 + i] = v;
  }
  uint8_t saved[69];
  std::memcpy(saved, out, k / 8);
  auto decode = [&](void *ptr, size_t length) {
    auto status = __real_bobcat_decode_soft(n, k, shifted + 1, opts, ptr, length, out, diag);
    if (status != BOBCAT_OK) CHECK(!std::memcmp(saved, out, k / 8));
    return status;
  };
  CHECK(decode(static_cast<uint8_t *>(work) + 1, bytes - 1) == BOBCAT_ERR_UNALIGNED_WORKSPACE);
  CHECK(decode(work, bytes - 1) == BOBCAT_ERR_WORKSPACE_TOO_SMALL);
  auto status = decode(work, bytes);
  CHECK(diag->verify_calls <= opts->max_verify_calls);
  if (status == BOBCAT_OK) CHECK(diag->flags_out & BOBCAT_DIAG_FLAG_VERIFIED);
  return status;
}

static void exercise(Tag spec) {
  tag = &spec;
  CHECK(bobcat_wire_fingerprint(spec.n, spec.k) == spec.fingerprint);
  caracal_data_config_t cfg;
  caracal_data_config_init(&cfg);
  cfg.marker.size = spec.size;
  cfg.camera.fx = cfg.camera.fy = 900;
  const int w = 10 * spec.cells, stride = w + 3;
  cfg.camera.cx = cfg.camera.cy = (w - 1) * 0.5;
  uint8_t payload[64]{}, grid[1600];
  const size_t len = spec.k / 8 - 5;
  int cells = 0;
  CHECK(!caracal_data_encode_grid(&cfg.marker, payload, len, grid, sizeof(grid), &cells));
  CHECK(cells == spec.cells);
  uint32_t hash = 2166136261u;
  for (int i = 0; i < cells * cells; ++i) hash = (hash ^ grid[i]) * 16777619u;
  CHECK(hash == spec.grid_hash);

  std::vector<uint8_t> image(w * stride + 1);
  CHECK(!caracal_data_render_gray(&cfg.marker, payload, len, w, image.data() + 1,
                                  stride, image.size() - 1));
  const size_t need = caracal_data_workspace_size(w, w);
  std::vector<uint8_t> buffer(need + 65, 0x5a);
  caracal_data_detection_t hit;
  caracal_data_detection_init(&hit);
  for (effort = 0; effort < 4; ++effort) {
    cfg.effort = effort;
    cfg.max_verify_calls = effort == 0 ? 1 : 64;
    cfg.backend = effort % 2 ? CARACAL_AUTO : CARACAL_SCALAR;
    const size_t offset = 1 + 17 * effort;
    auto detect = [&](Channel input, int expected) {
      channel = input;
      calls = 0;
      buffer[offset - 1] = buffer[offset + need] = 0x5a;
      const auto snapshot = hit;
      int count = -1;
      CHECK(!caracal_data_detect(&cfg, {buffer.data() + offset, need}, gray_view(image.data() + 1, w, w, stride), &hit, &count));
      CHECK(count == expected && calls == 1);
      CHECK(buffer[offset - 1] == 0x5a && buffer[offset + need] == 0x5a);
      if (count) {
        CHECK(hit.payload_bytes == len && !std::memcmp(payload, hit.payload, len));
      } else {
        CHECK(!std::memcmp(&hit, &snapshot, sizeof(hit)));
      }
    };
    detect(Channel::normal, 1);
    detect(Channel::minimum, 1);
    const auto minimum = hit;
    detect(Channel::clipped, 1);
    CHECK(!std::memcmp(&hit, &minimum, sizeof(hit)));
    detect(Channel::erased, 0);
    cfg.marker.tenant ^= 1;
    detect(Channel::normal, 0);
    cfg.marker.tenant ^= 1;
    detect(Channel::normal, 1);
  }
  tag = nullptr;
}

int main() {
  std::array<std::thread, 6> workers;
  for (size_t i = 0; i < workers.size(); ++i) workers[i] = std::thread(exercise, tags[i % 3]);
  for (auto &worker : workers) worker.join();
}
