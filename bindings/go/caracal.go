// Package caracal wraps the version 1 C ABI.
package caracal

/*
#cgo CFLAGS: -I${SRCDIR}/../../include
#cgo LDFLAGS: -lcaracal
#include <caracal/caracal.h>
static inline caracal_status_t go_detect(const caracal_config_t *cfg, caracal_workspace_t ws,
    caracal_image_t im, caracal_detection_t *out, int cap, int *n) {
    return caracal_detect(cfg, ws, &im, out, cap, n);
}
static inline caracal_status_t go_extract_points(const caracal_config_t *cfg, caracal_workspace_t ws,
    caracal_image_t im, const caracal_detection_t *hit, caracal_point_t *out, int cap, int *n) {
    return caracal_extract_points(cfg, ws, &im, hit, out, cap, n);
}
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
	SC2
)

const (
	StatusOK = iota
	StatusInvalidArgument
	StatusABIMismatch
	StatusBufferTooSmall
	StatusUnsupportedBackend
	StatusDegenerate
	StatusNoConvergence
)

const (
	BackendAuto = iota
	BackendScalar
	BackendAVX2
	BackendAVX512BW
	BackendNEON
	BackendWasmSIMD128
)

const (
	FlagNone          = 0
	FlagAllowMirrored = 1
	FlagAllowInverted = 2
	FlagPose          = 4
	FlagRefine        = 8
	FlagUndistort     = 16
	FlagFast          = 32
	FlagMotionBlur    = 64
	FlagDefault       = FlagPose | FlagRefine | FlagUndistort
)

func StatusString(status int) string {
	return C.GoString(C.caracal_status_string(C.caracal_status_t(status)))
}

func BackendName(backend int) string {
	return C.GoString(C.caracal_backend_name(C.int(backend)))
}

func AvailableBackends() uint32 {
	return uint32(C.caracal_available_backends())
}

func ActiveBackend(requested int) int {
	return int(C.caracal_active_backend(C.int(requested)))
}

func Available(backend int) bool {
	return C.caracal_available(C.int(backend)) != 0
}

type Camera struct {
	Fx, Fy, Cx, Cy float64
	Model          uint32
	K              [4]float64
	P              [2]float64
}
type Point struct{ ObjX, ObjY, ImgX, ImgY float64 }
type Options struct {
	Seed                                   *Detection
	ReadoutTime, SigmaPx, OffsetX, OffsetY float64
	Angular, Linear                        [3]float64
	ErasureMask                            uint64
	Backend                                int
	Flags                                  uint32
	RawFlags                               bool
	Points                                 bool
}
type Detection struct {
	Ambiguity           float64
	Covariance          [36]float64
	CovarianceValid     bool
	Points              []Point
	ID, Tier, MeshCount int
	Profile             int
	Mirrored, Inverted  bool
	MeshXY              []float64
	PoseValid           bool
	Corners             [8]float64
	BoardH              [8]float64
	Rotation            [9]float64
	Translation         [3]float64
	RMSE, Confidence    float64
	VtcBits, Margin     float64
}
type Detector struct {
	w, h    int
	profile uint32
	scratch []byte
	mu      sync.Mutex
}

func (camera Camera) write(c *C.caracal_camera_t) {
	c.model = C.uint32_t(camera.Model)
	c.fx, c.fy, c.cx, c.cy = C.double(camera.Fx), C.double(camera.Fy), C.double(camera.Cx), C.double(camera.Cy)
	c.k1, c.k2, c.k3, c.k4 = C.double(camera.K[0]), C.double(camera.K[1]), C.double(camera.K[2]), C.double(camera.K[3])
	c.p1, c.p2 = C.double(camera.P[0]), C.double(camera.P[1])
}

func writeMotion(o *C.caracal_pose_options_t, readout, sigma float64, angular, linear [3]float64) {
	o.readout_time_s = C.double(readout)
	o.sigma_px = C.double(sigma)
	for i := 0; i < 3; i++ {
		o.ang_vel_rad_s[i] = C.double(angular[i])
		o.lin_vel_m_s[i] = C.double(linear[i])
	}
}

func writeSeed(o *C.caracal_pose_options_t, rotation [9]float64, translation [3]float64) {
	o.has_seed_pose = 1
	for i, x := range rotation {
		o.seed_rotation[i] = C.double(x)
	}
	for i, x := range translation {
		o.seed_translation[i] = C.double(x)
	}
}

func New(w, h, profile int) (*Detector, error) {
	if w < 32 || h < 32 || w > 16384 || h > 16384 || profile < 0 || profile > 3 || C.caracal_abi_version() != 1 {
		return nil, errors.New("invalid detector or ABI")
	}
	n := C.caracal_workspace_size(C.int(w), C.int(h))
	if n == 0 {
		return nil, errors.New("workspace too large")
	}
	return &Detector{w: w, h: h, profile: uint32(profile), scratch: make([]byte, n)}, nil
}
func (r *Detector) Detect(gray []byte, stride int, camera Camera, side float64, capacity int) ([]Detection, error) {
	return r.DetectWithOptions(gray, stride, camera, side, capacity, Options{})
}
func (r *Detector) DetectWithOptions(gray []byte, stride int, camera Camera, side float64, capacity int, options Options) ([]Detection, error) {
	if len(r.scratch) == 0 || stride < r.w || stride > 2147483647 || int64(stride)*int64(r.h-1)+int64(r.w) > int64(len(gray)) || capacity < 1 || capacity > 65536 {
		return nil, errors.New("invalid frame or capacity")
	}
	if options.Flags > 127 {
		return nil, errors.New("invalid flags")
	}
	if options.Backend < BackendAuto || options.Backend > BackendWasmSIMD128 {
		return nil, errors.New("invalid backend")
	}
	r.mu.Lock()
	defer r.mu.Unlock()
	var cfg C.caracal_config_t
	C.caracal_config_init(&cfg)
	cfg.profile = C.uint32_t(r.profile)
	cfg.backend = C.uint32_t(options.Backend)
	cfg.side_m = C.double(side)
	cfg.erasure_mask = C.uint64_t(options.ErasureMask)
	cfg.offset_x_px = C.double(options.OffsetX)
	cfg.offset_y_px = C.double(options.OffsetY)
	camera.write(&cfg.camera)
	writeMotion(&cfg.pose_options, options.ReadoutTime, options.SigmaPx, options.Angular, options.Linear)
	if options.Seed != nil && options.Seed.PoseValid {
		writeSeed(&cfg.pose_options, options.Seed.Rotation, options.Seed.Translation)
	}
	if options.RawFlags {
		cfg.detect_flags = C.uint32_t(options.Flags)
	} else {
		cfg.detect_flags |= C.uint32_t(options.Flags)
	}
	out := make([]C.caracal_detection_t, capacity)
	for i := range out {
		C.caracal_detection_init(&out[i])
	}
	ws := C.caracal_workspace_t{data: unsafe.Pointer(&r.scratch[0]), bytes: C.size_t(len(r.scratch))}
	var n C.int
	rc := C.go_detect(&cfg, ws, C.caracal_image_t{width: C.int32_t(r.w), height: C.int32_t(r.h), data: (*C.uint8_t)(&gray[0]), stride_bytes: C.size_t(stride)}, &out[0], C.int(capacity), &n)
	if rc != 0 {
		return nil, errors.New(C.GoString(C.caracal_status_string(rc)))
	}
	result := make([]Detection, n)
	for i := range result {
		d := &out[i]
		v := &result[i]
		v.ID = int(d.id)
		v.Ambiguity = float64(d.pose_ambiguity)
		v.CovarianceValid = d.covariance_valid != 0
		for j, x := range d.pose_cov {
			v.Covariance[j] = float64(x)
		}
		if options.Points {
			points := make([]C.caracal_point_t, C.CARACAL_MAX_POINTS)
			var count C.int
			rc := C.go_extract_points(&cfg, ws, C.caracal_image_t{width: C.int32_t(r.w), height: C.int32_t(r.h), data: (*C.uint8_t)(&gray[0]), stride_bytes: C.size_t(stride)}, d, &points[0], C.int(len(points)), &count)
			if rc != 0 {
				return nil, errors.New(C.GoString(C.caracal_status_string(rc)))
			}
			v.Points = make([]Point, count)
			for j, x := range points[:count] {
				v.Points[j] = Point{float64(x.obj_x), float64(x.obj_y), float64(x.img_x), float64(x.img_y)}
			}
		}
		v.Tier = int(d.tier)
		v.MeshCount = int(d.mesh_count)
		if v.MeshCount > 0 && v.MeshCount <= 225 {
			v.MeshXY = make([]float64, v.MeshCount*2)
			for j := 0; j < v.MeshCount*2; j++ {
				v.MeshXY[j] = float64(d.mesh_xy[j])
			}
		}
		v.Profile = int(d.profile)
		v.Mirrored = d.mirrored != 0
		v.Inverted = d.inverted != 0
		v.PoseValid = d.pose_valid != 0
		v.RMSE = float64(d.reproj_err_px)
		v.Confidence = float64(d.confidence)
		v.VtcBits = float64(d.vtc_bits)
		v.Margin = float64(d.margin)
		for j, f := range d.corners {
			v.Corners[j] = float64(f)
		}
		for j, f := range d.board_h {
			v.BoardH[j] = float64(f)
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

// Render returns an antialiased square print with the default quiet zone.
func Render(profile, id, pixels int) ([]byte, error) {
	maxID := 3663
	if profile >= Array16 {
		maxID = 4095
	}
	if profile < Far || profile > SC2 || id < 0 || id > maxID || pixels < 16 || pixels > 16384 {
		return nil, errors.New("invalid marker")
	}
	var o C.caracal_render_options_t
	C.caracal_render_options_init(&o)
	o.profile, o.id, o.pixels = C.uint32_t(profile), C.uint32_t(id), C.uint32_t(pixels)
	img := make([]byte, pixels*pixels)
	if rc := C.caracal_render_gray(&o, (*C.uint8_t)(&img[0]), C.int(pixels), C.size_t(len(img))); rc != 0 {
		return nil, errors.New(C.GoString(C.caracal_status_string(rc)))
	}
	return img, nil
}
