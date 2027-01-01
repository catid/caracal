package caracal

/*
#include <caracal/caracal.h>
#include <stddef.h>
_Static_assert(sizeof(caracal_data_print_t)==48 &&
               offsetof(caracal_data_print_t,key)==24 &&
               offsetof(caracal_data_print_t,side_m)==40, "Data print");
_Static_assert(sizeof(caracal_data_config_t)==336 &&
               offsetof(caracal_data_config_t,marker)==24 &&
               offsetof(caracal_data_config_t,camera)==72 &&
               offsetof(caracal_data_config_t,pose_options)==168, "Data config");
_Static_assert(sizeof(caracal_data_detection_t)==576 &&
               offsetof(caracal_data_detection_t,payload)==32 &&
               offsetof(caracal_data_detection_t,corners)==96 &&
               offsetof(caracal_data_detection_t,pose)==160, "Data detection");
static inline caracal_status_t go_data_detect(const caracal_data_config_t *cfg, caracal_workspace_t ws,
    caracal_image_t im, caracal_data_detection_t *out, int *n) {
    return caracal_data_detect(cfg, ws, &im, out, n);
}
*/
import "C"
import (
	"errors"
	"sync"
	"unsafe"
)

const (
	Data16B = C.CARACAL_DATA_16B
	Data32B = C.CARACAL_DATA_32B
	Data64B = C.CARACAL_DATA_64B

	DataPublic = C.CARACAL_DATA_PUBLIC
	DataSecret = C.CARACAL_DATA_SECRET

	DataUltraFast = C.CARACAL_DATA_ULTRA_FAST
	DataFast      = C.CARACAL_DATA_FAST
	DataBalanced  = C.CARACAL_DATA_BALANCED
	DataDeep      = C.CARACAL_DATA_DEEP
)

// DataPrint configures a printable optical data tag (16, 32, or 64 B).
// SideM measures the outer-frame square in meters, excluding the 2-cell quiet zone.
type DataPrint struct {
	Size, Tenant, KeyMode uint32
	Key                   [16]byte
	SideM                 float64
}

type DataOptions struct {
	Seed                 *DataDetection
	ReadoutTime, SigmaPx float64
	Angular, Linear      [3]float64
	Backend              int
	Effort               uint32
	RawEffort            bool
	MaxVerifyCalls       uint32
}

type DataDetection struct {
	Size, Tenant, PayloadBytes          uint32
	VerifyCalls, MaskID                 uint32
	Payload                             []byte
	Corners                             [8]float64
	Rotation                            [9]float64
	Translation                         [3]float64
	RMSE, Ambiguity                     float64
	Covariance                          [36]float64
	CovarianceValid                     bool
	MatchedMarkers, Inliers, Iterations int
}

func (m DataPrint) write(c *C.caracal_data_print_t) {
	C.caracal_data_print_init(c)
	c.size, c.tenant = C.uint32_t(m.Size), C.uint32_t(m.Tenant)
	c.key_mode, c.side_m = C.uint32_t(m.KeyMode), C.double(m.SideM)
	for i, x := range m.Key {
		c.key[i] = C.uint8_t(x)
	}
}

// EncodeGrid returns the padded side (26, 32, or 40) and row-major ink bytes (1 for ink, 0 for paper).
func (m DataPrint) EncodeGrid(payload []byte) (int, []byte, error) {
	if len(payload) == 0 {
		return 0, nil, errors.New("empty payload")
	}
	var c C.caracal_data_print_t
	m.write(&c)
	var side C.int
	ink := make([]byte, 1600)
	if rc := C.caracal_data_encode_grid(&c, (*C.uint8_t)(&payload[0]), C.size_t(len(payload)),
		(*C.uint8_t)(&ink[0]), C.size_t(len(ink)), &side); rc != 0 {
		return 0, nil, errors.New(StatusString(int(rc)))
	}
	return int(side), ink[:side*side], nil
}

// Render returns tightly packed grayscale pixels at an integral cell pitch (>= 8 px/cell).
func (m DataPrint) Render(payload []byte, pixels int) ([]byte, error) {
	if len(payload) == 0 || pixels < 1 || pixels > 16384 {
		return nil, errors.New("invalid payload or pixel count")
	}
	var c C.caracal_data_print_t
	m.write(&c)
	gray := make([]byte, pixels*pixels)
	if rc := C.caracal_data_render_gray(&c, (*C.uint8_t)(&payload[0]), C.size_t(len(payload)),
		C.int(pixels), (*C.uint8_t)(&gray[0]), C.int(pixels), C.size_t(len(gray))); rc != 0 {
		return nil, errors.New(StatusString(int(rc)))
	}
	return gray, nil
}

func (m DataPrint) RenderSVG(payload []byte) (string, error) {
	if len(payload) == 0 {
		return "", errors.New("empty payload")
	}
	var c C.caracal_data_print_t
	m.write(&c)
	var size C.size_t
	if rc := C.caracal_data_render_svg(&c, (*C.uint8_t)(&payload[0]), C.size_t(len(payload)), nil, 0, &size); rc != 0 {
		return "", errors.New(StatusString(int(rc)))
	}
	buf := make([]byte, size)
	if rc := C.caracal_data_render_svg(&c, (*C.uint8_t)(&payload[0]), C.size_t(len(payload)),
		(*C.char)(unsafe.Pointer(&buf[0])), size, &size); rc != 0 {
		return "", errors.New(StatusString(int(rc)))
	}
	return string(buf[:size-1]), nil
}

// DataDetector serializes access to one reusable, caller-owned workspace.
type DataDetector struct {
	w, h    int
	scratch []byte
	mu      sync.Mutex
}

func NewData(w, h int) (*DataDetector, error) {
	if w < 32 || w > 16384 || h < 32 || h > 16384 || C.caracal_abi_version() != 1 {
		return nil, errors.New("invalid Data dimensions or ABI")
	}
	n := C.caracal_data_workspace_size(C.int(w), C.int(h))
	if n == 0 {
		return nil, errors.New("invalid Data workspace size")
	}
	return &DataDetector{w: w, h: h, scratch: make([]byte, n)}, nil
}

// Detect returns (nil, nil) when the frame contains no verified data tag.
func (r *DataDetector) Detect(gray []byte, stride int, camera Camera, marker DataPrint, options DataOptions) (*DataDetection, error) {
	if len(r.scratch) == 0 || stride < r.w || stride > 2147483647/r.h || stride*(r.h-1)+r.w > len(gray) ||
		options.Backend < BackendAuto || options.Backend > BackendWasmSIMD128 {
		return nil, errors.New("invalid Data frame or backend")
	}
	var c C.caracal_data_config_t
	C.caracal_data_config_init(&c)
	c.backend = C.uint32_t(options.Backend)
	if options.Effort != 0 || options.RawEffort {
		c.effort = C.uint32_t(options.Effort)
	}
	if options.MaxVerifyCalls != 0 {
		c.max_verify_calls = C.uint32_t(options.MaxVerifyCalls)
	}
	marker.write(&c.marker)
	camera.write(&c.camera)
	writeMotion(&c.pose_options, options.ReadoutTime, options.SigmaPx, options.Angular, options.Linear)
	if options.Seed != nil {
		writeSeed(&c.pose_options, options.Seed.Rotation, options.Seed.Translation)
	}
	var d C.caracal_data_detection_t
	C.caracal_data_detection_init(&d)
	var n C.int
	r.mu.Lock()
	ws := C.caracal_workspace_t{data: unsafe.Pointer(&r.scratch[0]), bytes: C.size_t(len(r.scratch))}
	rc := C.go_data_detect(&c, ws, C.caracal_image_t{width: C.int32_t(r.w), height: C.int32_t(r.h), data: (*C.uint8_t)(&gray[0]), stride_bytes: C.size_t(stride)}, &d, &n)
	r.mu.Unlock()
	if rc != 0 {
		return nil, errors.New(StatusString(int(rc)))
	}
	if n == 0 {
		return nil, nil
	}
	payLen := int(d.payload_bytes)
	if payLen > len(d.payload) {
		payLen = len(d.payload)
	}
	hit := &DataDetection{
		Size:            uint32(d.size),
		Tenant:          uint32(d.tenant),
		PayloadBytes:    uint32(d.payload_bytes),
		VerifyCalls:     uint32(d.verify_calls),
		MaskID:          uint32(d.mask_id),
		Payload:         make([]byte, payLen),
		RMSE:            float64(d.pose.reproj_err_px),
		Ambiguity:       float64(d.pose.pose_ambiguity),
		CovarianceValid: d.pose.covariance_valid != 0,
		MatchedMarkers:  int(d.pose.matched_markers),
		Inliers:         int(d.pose.inliers),
		Iterations:      int(d.pose.iterations),
	}
	for i := 0; i < payLen; i++ {
		hit.Payload[i] = byte(d.payload[i])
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
	return hit, nil
}
