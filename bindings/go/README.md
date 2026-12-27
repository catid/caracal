# Caracal for Go

The [Go module](go.mod) uses cgo and links `-lcaracal`. Use [`New` and `DetectWithOptions`](../../docs/USAGE.md#7-which-language-interface-should-i-use) for FAR, GRID, ARRAY16 and SC2. For a monochrome XR print, [`NewXR`](xr.go) creates a reader that returns one verified marker with its pose and measured points.

## How do I run a local example?

On Linux, build the shared library from the repository root. Save the Go program below as `xr.go` at that root and run it from the module directory.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=ON
cmake --build build --parallel
export CGO_LDFLAGS="-L`pwd`/build"
export LD_LIBRARY_PATH="`pwd`/build"
cd bindings/go
go run ../../xr.go
```

## How do I print and track a monochrome XR marker?

Set `Profile`, `SideM` and `KeyMode` explicitly. For `XRAnchor` and `XRTag32`, pack a 15-bit or 32-bit ID little-endian in a `[16]byte`, with unused bits zero. For `XRUUID128`, pass the 16 UUID bytes in their original order.

```go
package main

import (
	"fmt"
	"log"

	"github.com/catid/caracal/bindings/go"
)

func main() {
	marker := caracal.XRPrint{
		Profile: caracal.XRAnchor, SideM: 0.140, KeyMode: caracal.XRPublic,
	}
	payload := [16]byte{195}
	cells, _, err := marker.EncodeGrid(payload)
	if err != nil {
		log.Fatal(err)
	}
	n := cells * 16
	gray, err := marker.Render(payload, n)
	if err != nil {
		log.Fatal(err)
	}
	reader, err := caracal.NewXR(n, n)
	if err != nil {
		log.Fatal(err)
	}
	center := float64(n-1) / 2
	camera := caracal.Camera{Fx: 1400, Fy: 1400, Cx: center, Cy: center}
	hit, err := reader.Detect(gray, n, camera, marker, caracal.XROptions{})
	if err != nil {
		log.Fatal(err)
	}
	if hit == nil || hit.Payload != payload {
		log.Fatal("expected Anchor 195")
	}
	tracked, err := reader.Detect(gray, n, camera, marker, caracal.XROptions{Prior: hit})
	if err != nil {
		log.Fatal(err)
	}
	if tracked != nil {
		fmt.Printf("Depth %.3f m\n", tracked.Translation[2])
	}
}
```

Expect about **0.766 m**. `SideM` includes the black frame on Tag32 and UUID128 and excludes the white margin on every print. This borderless Anchor has 16 measured cells and 18 padded cells per side.

| Method on `XRPrint` | Result before `error` |
| --- | --- |
| `EncodeGrid(payload)` | Padded side in cells and row-major bytes, 1 for ink and 0 for paper |
| `Render(payload, pixels)` | Packed grayscale square. Use at least 12 whole pixels per padded cell. |
| `RenderSVG(payload)` | SVG string sized in millimeters, including the margin |

For a reproducible public check, use `XRPublic` with a zero `Key`. For a private check, set `Tenant`, `KeyMode: caracal.XRSecret` and a private, nonzero `[16]byte` key in `Key`. Pass the same `XRPrint` to the renderer and reader.

## How do I read live frames?

Reuse the `XRDetector` for one image size. It serializes access to its scratch buffer. Pass grayscale bytes, the actual row stride in bytes and a calibrated `Camera`. A miss returns `(nil, nil)`. An invalid call returns an error.

Pass the last associated `*XRDetection` in `XROptions.Prior` to try tracking first. Omit it after losing the marker. For rolling shutter, set `ReadoutTime` in seconds and `Angular` and `Linear` in camera axes, in rad/s and m/s respectively.

`Rotation` is row-major and `Translation` is in meters. Use `Points` for measured observations. `ExtrapolatedMask` flags projected `Corners`. `VisibleCells` counts coded cells with evidence, `HardErrors` counts disagreements (at most four) and `Tests` counts exact 40-bit checks (at most 64).

[XR tests](xr_test.go) · [Print dimensions and results](../../docs/USAGE.md#how-do-i-print-and-track-a-monochrome-xr-marker) · [How XR handles occlusion](../../codec_details.md#7-how-does-monochrome-xr-read-a-covered-marker)
