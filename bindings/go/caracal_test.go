package caracal

import (
	"os"
	"strconv"
	"strings"
	"testing"
)

func TestBlank(t *testing.T) {
	for p := Far; p <= SC2; p++ {
		d, err := New(96, 96, p)
		if err != nil {
			t.Fatal(err)
		}
		cam := Camera{Fx: 100, Fy: 100, Cx: 47.5, Cy: 47.5}
		if n, e := d.Detect(make([]byte, 9216), 96, cam, .3, 2); e != nil || len(n) != 0 {
			t.Fatal(n, e)
		}
		if _, e := d.Detect(nil, 96, cam, .3, 1); e == nil {
			t.Fatal("short input")
		}
	}
}

func TestMetrology(t *testing.T) {
	for p := Far; p <= SC2; p++ {
		d, err := New(275, 275, p)
		if err != nil {
			t.Fatal(err)
		}
		image, err := Render(p, 195, 275)
		if err != nil {
			t.Fatal(err)
		}
		c := Camera{Fx: 600, Fy: 600, Cx: 137, Cy: 137}
		opts := Options{Points: true}
		for frame := 0; frame < 2; frame++ {
			hits, err := d.DetectWithOptions(image, 275, c, .18, 1, opts)
			if err != nil || len(hits) != 1 {
				t.Fatal(p, frame, err, len(hits))
			}
			hit := &hits[0]
			if hit.ID != 195 || len(hit.Points) < 4 || !hit.CovarianceValid || !hit.PoseValid || !(hit.Ambiguity >= 1) {
				t.Fatal(p, frame, hit.ID, len(hit.Points))
			}
			opts.Prior = hit
		}
	}
}

func parseCEnum(t *testing.T, hdr, typeName string) map[string]int {
	t.Helper()
	marker := "} " + typeName + ";"
	end := strings.Index(hdr, marker)
	if end < 0 {
		t.Fatalf("missing enum %s", typeName)
	}
	start := strings.LastIndex(hdr[:end], "{")
	out := map[string]int{}
	next := 0
	for _, raw := range strings.Split(hdr[start+1:end], ",") {
		tok := strings.TrimSpace(raw)
		if tok == "" {
			continue
		}
		if k, v, ok := strings.Cut(tok, "="); ok {
			n, err := strconv.Atoi(strings.TrimSpace(v))
			if err != nil {
				t.Fatal(err)
			}
			next = n
			out[strings.TrimSpace(k)] = next
		} else {
			out[tok] = next
		}
		next++
	}
	return out
}

func TestEnumAndStatusParityWithCHeader(t *testing.T) {
	raw, err := os.ReadFile("../../include/caracal/caracal.h")
	if err != nil {
		t.Fatal(err)
	}
	hdr := string(raw)
	st := parseCEnum(t, hdr, "caracal_status_t")
	if st["CARACAL_OK"] != StatusOK || st["CARACAL_UNSUPPORTED_BACKEND"] != StatusUnsupportedBackend || st["CARACAL_NO_CONVERGENCE"] != StatusNoConvergence || len(st) != 7 {
		t.Fatalf("status enum mismatch: %v", st)
	}
	be := parseCEnum(t, hdr, "caracal_backend_t")
	if be["CARACAL_AUTO"] != BackendAuto || be["CARACAL_SCALAR"] != BackendScalar || be["CARACAL_NEON"] != BackendNEON || be["CARACAL_WASM_SIMD128"] != BackendWasmSIMD128 || len(be) != 6 {
		t.Fatalf("backend enum mismatch: %v", be)
	}
	fl := parseCEnum(t, hdr, "caracal_detect_flags_t")
	if fl["CARACAL_FLAG_FAST"] != FlagFast || fl["CARACAL_FLAG_UNDISTORT"] != FlagUndistort || fl["CARACAL_FLAG_MOTION_BLUR"] != FlagMotionBlur {
		t.Fatalf("flags mismatch: %v", fl)
	}
	for s := StatusOK; s <= StatusNoConvergence; s++ {
		if StatusString(s) == "unknown status" {
			t.Fatalf("unexpected unknown status for %d", s)
		}
	}
	for b := BackendAuto; b <= BackendWasmSIMD128; b++ {
		if BackendName(b) == "unknown" {
			t.Fatalf("unexpected unknown backend for %d", b)
		}
	}
	if !Available(BackendScalar) || Available(BackendWasmSIMD128) || (AvailableBackends()&(1<<BackendScalar)) == 0 {
		t.Fatal("backend availability mismatch")
	}
	if ActiveBackend(BackendAuto) < BackendScalar {
		t.Fatal("active backend mismatch")
	}
}
