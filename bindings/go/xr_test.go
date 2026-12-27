package caracal

import (
	"strings"
	"testing"
)

func TestXR(t *testing.T) {
	for _, p := range []struct {
		profile    uint32
		side, bits int
	}{{XRAnchor, 18, 15}, {XRTag32, 16, 32}, {XRUUID128, 20, 128}} {
		w := p.side * 18
		r, err := NewXR(w, w)
		if err != nil {
			t.Fatal(err)
		}
		cam := Camera{Fx: 1400, Fy: 1400, Cx: float64(w-1) * .5, Cy: float64(w-1) * .5}
		var id [16]byte
		for i := 0; i < p.bits; i++ {
			id[i/8] |= 1 << (i % 8)
		}
		for _, mode := range []uint32{XRPublic, XRSecret} {
			m := XRPrint{Profile: p.profile, SideM: .14, Tenant: 0xfedcba98, KeyMode: mode}
			if mode == XRSecret {
				for i := range m.Key {
					m.Key[i] = byte(i)
				}
			}
			n, ink, err := m.EncodeGrid(id)
			if err != nil || n != p.side || len(ink) != n*n {
				t.Fatalf("grid %d: %v", n, err)
			}
			svg, err := m.RenderSVG(id)
			if err != nil || !strings.Contains(svg, "</svg>") {
				t.Fatal("SVG", err)
			}
			im, err := m.Render(id, w)
			if err != nil {
				t.Fatal(err)
			}
			d, err := r.Detect(im, w, cam, m, XROptions{Backend: BackendScalar})
			if err != nil || d == nil || d.Payload != id || d.Tenant != m.Tenant || d.PayloadBits != uint32(p.bits) || !d.CovarianceValid || d.Iterations != 2 || len(d.Points) != d.Inliers || d.Inliers < 6 {
				t.Fatal("cold", err)
			}
			prior := XROptions{Prior: d}
			d, err = r.Detect(im, w, cam, m, prior)
			if err != nil || d == nil || d.Payload != id || d.HardErrors != 0 {
				t.Fatal("tracked", err)
			}
			m.Tenant++
			if d, err = r.Detect(im, w, cam, m, prior); err != nil || d != nil {
				t.Fatal("wrong tenant", err)
			}
			if _, err = r.Detect(im[:w*w-1], w, cam, m, prior); err == nil {
				t.Fatal("short frame")
			}
			m.KeyMode = XRSecret
			m.Key = [16]byte{}
			if _, _, err = m.EncodeGrid(id); err == nil {
				t.Fatal("empty key")
			}
		}
	}
}
