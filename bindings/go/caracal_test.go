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
	body := hdr[start+1 : end]
	for {
		cs := strings.Index(body, "/*")
		if cs < 0 {
			break
		}
		ce := strings.Index(body[cs+2:], "*/")
		if ce < 0 {
			t.Fatal("unclosed comment in caracal.h")
		}
		body = body[:cs] + body[cs+2+ce+2:]
	}
	out := map[string]int{}
	next := 0
	for _, raw := range strings.Split(body, ",") {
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
	pr := parseCEnum(t, hdr, "caracal_profile_t")
	if pr["CARACAL_FAR"] != Far || pr["CARACAL_GRID"] != Grid || pr["CARACAL_ARRAY16"] != Array16 || pr["CARACAL_SC2"] != SC2 || len(pr) != 4 {
		t.Fatalf("profile enum mismatch: %v", pr)
	}
	fl := parseCEnum(t, hdr, "caracal_detect_flags_t")
	if _, hasMulti := fl["CARACAL_FLAG_MULTIPLE"]; hasMulti || len(fl) != 8 ||
		fl["CARACAL_FLAG_FAST"] != FlagFast || fl["CARACAL_FLAG_UNDISTORT"] != FlagUndistort ||
		fl["CARACAL_FLAG_MOTION_BLUR"] != FlagMotionBlur || FlagDefault != (FlagPose|FlagRefine|FlagUndistort) {
		t.Fatalf("flags mismatch: %v", fl)
	}
	xrp := parseCEnum(t, hdr, "caracal_xr_profile_t")
	if xrp["CARACAL_XR_ANCHOR"] != XRAnchor || len(xrp) != 1 {
		t.Fatalf("xr profile mismatch: %v", xrp)
	}
	xrk := parseCEnum(t, hdr, "caracal_xr_key_mode_t")
	if xrk["CARACAL_XR_PUBLIC"] != XRPublic || xrk["CARACAL_XR_SECRET"] != XRSecret || len(xrk) != 2 {
		t.Fatalf("xr key mode mismatch: %v", xrk)
	}
	dsz := parseCEnum(t, hdr, "caracal_data_size_t")
	if dsz["CARACAL_DATA_16B"] != Data16B || dsz["CARACAL_DATA_32B"] != Data32B || dsz["CARACAL_DATA_64B"] != Data64B || len(dsz) != 3 {
		t.Fatalf("data size mismatch: %v", dsz)
	}
	dkm := parseCEnum(t, hdr, "caracal_data_key_mode_t")
	if dkm["CARACAL_DATA_PUBLIC"] != DataPublic || dkm["CARACAL_DATA_SECRET"] != DataSecret || len(dkm) != 2 {
		t.Fatalf("data key mode mismatch: %v", dkm)
	}
	def := parseCEnum(t, hdr, "caracal_data_effort_t")
	if def["CARACAL_DATA_ULTRA_FAST"] != DataUltraFast || def["CARACAL_DATA_FAST"] != DataFast ||
		def["CARACAL_DATA_BALANCED"] != DataBalanced || def["CARACAL_DATA_DEEP"] != DataDeep || len(def) != 4 {
		t.Fatalf("data effort mismatch: %v", def)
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

func TestFlagsAndRenderBounds(t *testing.T) {
	if _, err := Render(Grid, 3664, 128); err == nil {
		t.Fatal("expected invalid marker for Grid ID 3664")
	}
	if _, err := Render(Array16, 4095, 128); err != nil {
		t.Fatalf("expected Array16 ID 4095 valid, got %v", err)
	}
	if _, err := Render(SC2, 4095, 128); err != nil {
		t.Fatalf("expected SC2 ID 4095 valid, got %v", err)
	}
	const w, h, s = 560, 280, 240
	t1, err := Render(Grid, 41, s)
	if err != nil {
		t.Fatal(err)
	}
	t2, err := Render(Grid, 219, s)
	if err != nil {
		t.Fatal(err)
	}
	frame := make([]byte, w*h)
	for i := range frame {
		frame[i] = 235
	}
	for y := 0; y < s; y++ {
		for x := 0; x < s; x++ {
			frame[(20+y)*w+(20+x)] = t1[y*s+x]
			frame[(20+y)*w+(300+x)] = t2[y*s+x]
		}
	}
	blur := make([]byte, w*h)
	for y := 0; y < h; y++ {
		for x := 0; x < w; x++ {
			sum := 0
			for d := -3; d <= 3; d++ {
				xx := x + d
				if xx < 0 {
					xx = 0
				} else if xx >= w {
					xx = w - 1
				}
				sum += int(frame[y*w+xx])
			}
			blur[y*w+x] = byte((sum + 3) / 7)
		}
	}
	det, err := New(w, h, Grid)
	if err != nil {
		t.Fatal(err)
	}
	cam := Camera{Fx: 500, Fy: 500, Cx: 279.5, Cy: 139.5}
	// Additive Flags (RawFlags == false) must preserve FlagDefault (Pose | Refine | Undistort)!
	hits, err := det.DetectWithOptions(blur, w, cam, 0.16, 4, Options{
		Flags: FlagMotionBlur,
	})
	if err != nil || len(hits) != 2 {
		t.Fatalf("expected 2 motion-blurred hits, got %d (err=%v)", len(hits), err)
	}
	if !hits[0].PoseValid || !hits[1].PoseValid || hits[0].Profile != Grid || hits[0].VtcBits <= 0 {
		t.Fatalf("additive Flags clobbered PoseValid or metadata: %+v", hits[0])
	}
	// RawFlags == true with Flags: FlagMotionBlur disables PoseValid cleanly:
	noPose, err := det.DetectWithOptions(blur, w, cam, 0.16, 4, Options{
		Flags:    FlagMotionBlur,
		RawFlags: true,
		Prior:    &noPosePrior,
		Backend:  BackendScalar,
	})
	if err != nil || len(noPose) != 2 || noPose[0].PoseValid {
		t.Fatalf("RawFlags/unvalid Prior check failed: err=%v hits=%+v", err, noPose)
	}
}

var noPosePrior = Detection{ID: 41, PoseValid: false}
