# Caracal camera integration

Build a shared library for Python and keep the module from the same release.

```sh
cmake -S . -B build -DBUILD_SHARED_LIBS=ON
cmake --build build
cmake --install build --prefix /tmp/caracal
```

Configure your CMake consumer with `-DCMAKE_PREFIX_PATH=/tmp/caracal` and use
`find_package(caracal CONFIG REQUIRED)` followed by `target_link_libraries(app PRIVATE caracal::caracal)`.
Alternatively, point `PKG_CONFIG_PATH` at the installed `pkgconfig` directory and query `pkg-config --cflags --libs caracal`.

## Swift Package Manager

Prepare the pinned Bobcat 2.0.0 source in a fresh build directory. Run these commands
from the Caracal checkout with `CARACAL_BOBCAT_DIR` initially unset.

```sh
cmake -S . -B build-swift -DCARACAL_BUILD_TESTS=OFF
export CARACAL_BOBCAT_DIR="$PWD/build-swift/_deps/bobcat-src"
git -C "$CARACAL_BOBCAT_DIR" apply "$PWD/cmake/bobcat-swiftpm.patch"
swift test -c release
```

Keep the absolute `CARACAL_BOBCAT_DIR` in the environment when resolving and
building the app. Run the setup commands once per fresh checkout. They give
SwiftPM module entry headers and an explicit source list for the scalar FEC
backend. Leave Data detection on `CARACAL_AUTO` to use native image
acceleration with scalar FEC.
Forcing a SIMD backend can return `CARACAL_UNSUPPORTED_BACKEND`.

## Packed camera frames

Pass `RGB24`, `BGR24`, `RGBA32` or `BGRA32` in the camera’s byte order. The
reader ignores alpha and converts to luma using AVX2, NEON or WASM SIMD128
when available. If the camera already supplies full-range luma, pass that
plane as `GRAY8` to skip the conversion.

## OpenCV and ROS 2

Put `bindings/python` on `PYTHONPATH` and set `CARACAL_LIBRARY` to the installed shared library.
The binding uses only the Python standard library. The following callbacks take
a 1280 × 720 BGR frame or a ROS 2 `sensor_msgs/msg/Image`. Preserve row padding
when passing a message buffer. Use one reader per camera.

```python
from caracal.video import Video, BGR24, GRAY8
reader = Video(1280, 720)

def on_opencv(bgr):
    if bgr.shape != (720, 1280, 3) or bgr.dtype.name != "uint8":
        raise ValueError("expected 8-bit BGR")
    return reader.push(bgr.tobytes(), BGR24)

def on_ros(msg):
    if (msg.width, msg.height) != (1280, 720):
        raise ValueError("unexpected geometry")
    fmt = {"mono8": GRAY8, "bgr8": BGR24}[msg.encoding]
    return reader.push(msg.data, fmt, stride=msg.step)
```

The default reader tracks position tags. For XR use `kind="xr"` and pass
`detector=cfg` with a `caracal.XRConfig` whose camera intrinsics match the input.
For data tags use `kind="data"` and a `caracal.DataConfig` matching the print.
Call `reader.reset()` after a seek.

## Web Canvas RGBA32

Serve `caracal.mjs`, its companion `video.mjs` and the WASM binary together. The JavaScript video wrapper accepts one tightly packed frame. For YUV, concatenate Y with UV, VU or separate U and V planes in format order. Use the scalar binary on browsers without SIMD128.

```js
import {createVideo, PixelFormat} from './caracal.mjs';
const bytes = await (await fetch('./caracal_simd128.wasm')).arrayBuffer();
const video = await createVideo(bytes, 1280, 720);
function onCanvas(ctx) {
  const image = ctx.getImageData(0, 0, 1280, 720);
  return video.push(image.data, PixelFormat.RGBA32);
}
```

## Android CameraX NV12, NV21 and I420

For `YUV_420_888`, read each `ImageProxy.PlaneProxy` buffer at its current position,
including the crop offset. Check remaining lengths and positive strides.
Use even crop origins and dimensions. The C99 API expects full-range luma with
unit pixel stride. Expand limited-range input if needed.

```cpp
#include <caracal/caracal.h>

// Plane pointers include the crop offset. All strides are in bytes.
caracal_image_t planar(int32_t w, int32_t h, const uint8_t *y, size_t yPitch,
                      const uint8_t *u, size_t uPitch,
                      const uint8_t *v, size_t vPitch) {
    return {CARACAL_PIXFMT_I420, w, h, 0, y, yPitch, u, uPitch, v, vPitch};
}

caracal_image_t paired(int32_t w, int32_t h, const uint8_t *y, size_t yPitch,
                      const uint8_t *uv, size_t uvPitch, bool vu) {
    return {vu ? CARACAL_PIXFMT_NV21 : CARACAL_PIXFMT_NV12,
            w, h, 0, y, yPitch, uv, uvPitch, nullptr, 0};
}
```

Use `planar` for U and V with pixel stride one. Use `paired` only when a single
readable backing range contains complete interleaved pairs in confirmed UV
(NV12) or VU (NV21) order. Pixel stride two alone cannot establish this.
Otherwise copy each sample from `plane[row * rowStride + x * pixelStride]`
into separate I420 planes. Pass the selected descriptor to
`caracal_video_push` inside the analyzer and call `image.close()` in a
`finally` block after the native call returns.
