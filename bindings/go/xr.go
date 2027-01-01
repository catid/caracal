package caracal

/*
#include <caracal/caracal.h>
#include <stddef.h>
_Static_assert(sizeof(caracal_xr_print_t)==48 && offsetof(caracal_xr_print_t,key)==24, "XR print");
_Static_assert(sizeof(caracal_xr_config_t)==328 && offsetof(caracal_xr_config_t,camera)==64, "XR config");
_Static_assert(sizeof(caracal_xr_detection_t)==2616 &&
               offsetof(caracal_xr_detection_t,pose)==144 &&
               offsetof(caracal_xr_detection_t,points)==560, "XR detection");
static inline caracal_status_t go_xr_detect(const caracal_xr_config_t *cfg, caracal_workspace_t ws,
    caracal_image_t im, caracal_xr_detection_t *out, int *n) {
    return caracal_xr_detect(cfg, ws, &im, out, n);
}
*/
import "C"
import (
	"errors"
	"sync"
	"unsafe"
)

const (
	XRAnchor = C.CARACAL_XR_ANCHOR
	XRPublic = C.CARACAL_XR_PUBLIC
	XRSecret = C.CARACAL_XR_SECRET
)

// XRPrint measures the 16-cell active square in meters, excluding the quiet zone.
// Leave Key zero for XRPublic. XRSecret requires a private, nonzero key.
type XRPrint struct {
	Profile, Tenant, KeyMode uint32
	Key                      [16]byte
	SideM                    float64
}

type XROptions struct {
	Seed                 *XRDetection
	ReadoutTime, SigmaPx float64
	Angular, Linear      [3]float64
	Backend              int
}

type XRDetection struct {
	Profile, Tenant, PayloadBits                      uint32
	Payload                                           [16]byte
	Visible                                           [30]byte
	VisibleCells, HardErrors, Tests, ExtrapolatedMask uint32
	Points                                            []Point
	Corners                                           [8]float64
	Rotation                                          [9]float64
	Translation                                       [3]float64
	RMSE, Ambiguity                                   float64
	Covariance                                        [36]float64
	CovarianceValid                                   bool
	MatchedMarkers, Inliers, Iterations               int
}

func (m XRPrint) write(c *C.caracal_xr_print_t) {
	C.caracal_xr_print_init(c)
	c.print, c.tenant = C.uint32_t(m.Profile), C.uint32_t(m.Tenant)
	c.key_mode, c.side_m = C.uint32_t(m.KeyMode), C.double(m.SideM)
	for i, x := range m.Key {
		c.key[i] = C.uint8_t(x)
	}
}

// EncodeGrid returns the padded side and one byte per cell, 1 for ink.
// Pack the 15-bit ID little endian with all unused bits zero.
func (m XRPrint) EncodeGrid(payload [16]byte) (int, []byte, error) {
	var c C.caracal_xr_print_t
	m.write(&c)
	var side C.int
	ink := make([]byte, 400)
	if rc := C.caracal_xr_encode_grid(&c, (*C.uint8_t)(&payload[0]), (*C.uint8_t)(&ink[0]), C.size_t(len(ink)), &side); rc != 0 {
		return 0, nil, errors.New(StatusString(int(rc)))
	}
	return int(side), ink[:side*side], nil
}

// Render returns tightly packed grayscale pixels at an integral cell pitch.
func (m XRPrint) Render(payload [16]byte, pixels int) ([]byte, error) {
	if pixels < 1 || pixels > 16384 {
		return nil, errors.New("invalid pixel count")
	}
	var c C.caracal_xr_print_t
	m.write(&c)
	gray := make([]byte, pixels*pixels)
	if rc := C.caracal_xr_render_gray(&c, (*C.uint8_t)(&payload[0]), C.int(pixels), (*C.uint8_t)(&gray[0]),
		C.int(pixels), C.size_t(len(gray))); rc != 0 {
		return nil, errors.New(StatusString(int(rc)))
	}
	return gray, nil
}

func (m XRPrint) RenderSVG(payload [16]byte) (string, error) {
	var c C.caracal_xr_print_t
	m.write(&c)
	var size C.size_t
	if rc := C.caracal_xr_render_svg(&c, (*C.uint8_t)(&payload[0]), nil, 0, &size); rc != 0 {
		return "", errors.New(StatusString(int(rc)))
	}
	buf := make([]byte, size)
	if rc := C.caracal_xr_render_svg(&c, (*C.uint8_t)(&payload[0]), (*C.char)(unsafe.Pointer(&buf[0])), size, &size); rc != 0 {
		return "", errors.New(StatusString(int(rc)))
	}
	return string(buf[:size-1]), nil
}

// XRDetector serializes access to one reusable, caller-owned workspace.
type XRDetector struct {
	w, h    int
	scratch []byte
	mu      sync.Mutex
}

func NewXR(w, h int) (*XRDetector, error) {
	if w < 32 || w > 16384 || h < 32 || h > 16384 || C.caracal_abi_version() != 1 {
		return nil, errors.New("invalid XR dimensions or ABI")
	}
	n := C.caracal_xr_workspace_size(C.int(w), C.int(h))
	if n == 0 {
		return nil, errors.New("invalid XR workspace size")
	}
	return &XRDetector{w: w, h: h, scratch: make([]byte, n)}, nil
}

// Detect returns (nil, nil) when the frame contains no verified marker.
func (r *XRDetector) Detect(gray []byte, stride int, camera Camera, marker XRPrint, options XROptions) (*XRDetection, error) {
	if len(r.scratch) == 0 || stride < r.w || stride > 2147483647/r.h || stride*(r.h-1)+r.w > len(gray) ||
		options.Backend < BackendAuto || options.Backend > BackendWasmSIMD128 {
		return nil, errors.New("invalid XR frame or backend")
	}
	var c C.caracal_xr_config_t
	C.caracal_xr_config_init(&c)
	c.backend = C.uint32_t(options.Backend)
	marker.write(&c.marker)
	camera.write(&c.camera)
	writeMotion(&c.pose_options, options.ReadoutTime, options.SigmaPx, options.Angular, options.Linear)
	if options.Seed != nil {
		writeSeed(&c.pose_options, options.Seed.Rotation, options.Seed.Translation)
	}
	var d C.caracal_xr_detection_t
	C.caracal_xr_detection_init(&d)
	var n C.int
	r.mu.Lock()
	ws := C.caracal_workspace_t{data: unsafe.Pointer(&r.scratch[0]), bytes: C.size_t(len(r.scratch))}
	rc := C.go_xr_detect(&c, ws, C.caracal_image_t{width: C.int32_t(r.w), height: C.int32_t(r.h), data: (*C.uint8_t)(&gray[0]), stride_bytes: C.size_t(stride)}, &d, &n)
	r.mu.Unlock()
	if rc != 0 {
		return nil, errors.New(StatusString(int(rc)))
	}
	if n == 0 {
		return nil, nil
	}
	hit := &XRDetection{Profile: uint32(d.print), Tenant: uint32(d.tenant), PayloadBits: uint32(d.payload_bits),
		ExtrapolatedMask: uint32(d.extrapolated_mask), Tests: uint32(d.tests),
		VisibleCells: uint32(d.visible_cells), HardErrors: uint32(d.hard_errors),
		RMSE: float64(d.pose.reproj_err_px), Ambiguity: float64(d.pose.pose_ambiguity),
		CovarianceValid: d.pose.covariance_valid != 0, MatchedMarkers: int(d.pose.matched_markers),
		Inliers: int(d.pose.inliers), Iterations: int(d.pose.iterations),
		Points: make([]Point, d.point_count)}
	for i, v := range d.payload {
		hit.Payload[i] = byte(v)
	}
	for i, v := range d.visible {
		hit.Visible[i] = byte(v)
	}
	for i, v := range d.corners {
		hit.Corners[i] = float64(v)
	}
	for i, v := range d.pose.pose.rotation {
		hit.Rotation[i] = float64(v)
	}
	for i, v := range d.pose.pose.translation {
		hit.Translation[i] = float64(v)
	}
	for i, v := range d.pose.pose_cov {
		hit.Covariance[i] = float64(v)
	}
	for i := range hit.Points {
		p := d.points[i]
		hit.Points[i] = Point{float64(p.obj_x), float64(p.obj_y), float64(p.img_x), float64(p.img_y)}
	}
	return hit, nil
}
