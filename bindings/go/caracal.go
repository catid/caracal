// Package caracal wraps the version 1 C ABI.
package caracal

/*
#cgo CFLAGS: -I${SRCDIR}/../../include
#cgo LDFLAGS: -lcaracal
#include <caracal/caracal.h>
*/
import "C"
import (
	"errors"
	"sync"
	"unsafe"
)

const (
	Far = iota
	Grid
	Array16
	M1
	M3
)

type Camera struct {
	Fx, Fy, Cx, Cy float64
	Model          uint32
	K              [4]float64
	P              [2]float64
}
type Detection struct {
	ID, Tier         int
	PoseValid        bool
	Corners          [8]float64
	Rotation         [9]float64
	Translation      [3]float64
	RMSE, Confidence float64
}
type Detector struct {
	w, h    int
	profile uint32
	scratch []byte
	mu      sync.Mutex
}

func New(w, h, profile int) (*Detector, error) {
	if w < 32 || h < 32 || w > 16384 || h > 16384 || profile < 0 || profile > 4 || C.caracal_abi_version() != 1 {
		return nil, errors.New("invalid detector or ABI")
	}
	n := C.caracal_workspace_size(C.int(w), C.int(h))
	if n == 0 {
		return nil, errors.New("workspace too large")
	}
	return &Detector{w: w, h: h, profile: uint32(profile), scratch: make([]byte, n)}, nil
}
func (r *Detector) Detect(gray []byte, stride int, camera Camera, side float64, capacity int) ([]Detection, error) {
	if len(r.scratch) == 0 || stride < r.w || stride > 2147483647 || int64(stride)*int64(r.h-1)+int64(r.w) > int64(len(gray)) || capacity < 1 || capacity > 65536 {
		return nil, errors.New("invalid frame or capacity")
	}
	r.mu.Lock()
	defer r.mu.Unlock()
	var cfg C.caracal_config_t
	C.caracal_config_init(&cfg)
	cfg.profile = C.uint32_t(r.profile)
	cfg.side_m = C.double(side)
	c := &cfg.camera
	c.model = C.uint32_t(camera.Model)
	c.fx, c.fy, c.cx, c.cy = C.double(camera.Fx), C.double(camera.Fy), C.double(camera.Cx), C.double(camera.Cy)
	c.k1, c.k2, c.k3, c.k4 = C.double(camera.K[0]), C.double(camera.K[1]), C.double(camera.K[2]), C.double(camera.K[3])
	c.p1, c.p2 = C.double(camera.P[0]), C.double(camera.P[1])
	if capacity > 1 {
		cfg.detect_flags |= C.CARACAL_FLAG_MULTIPLE
	}
	out := make([]C.caracal_detection_t, capacity)
	for i := range out {
		C.caracal_detection_init(&out[i])
	}
	ws := C.caracal_workspace_t{data: unsafe.Pointer(&r.scratch[0]), bytes: C.size_t(len(r.scratch))}
	var n C.int
	rc := C.caracal_detect(&cfg, ws, (*C.uint8_t)(&gray[0]), C.int(r.w), C.int(r.h), C.int(stride), &out[0], C.int(capacity), &n)
	if rc != 0 {
		return nil, errors.New(C.GoString(C.caracal_status_string(rc)))
	}
	result := make([]Detection, n)
	for i := range result {
		d := &out[i]
		v := &result[i]
		v.ID = int(d.id)
		v.Tier = int(d.tier)
		v.PoseValid = d.pose_valid != 0
		v.RMSE = float64(d.reproj_err_px)
		v.Confidence = float64(d.confidence)
		for j, f := range d.corners {
			v.Corners[j] = float64(f)
		}
		for j, f := range d.rotation {
			v.Rotation[j] = float64(f)
		}
		for j, f := range d.translation {
			v.Translation[j] = float64(f)
		}
	}
	return result, nil
}
