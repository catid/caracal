package caracal

import (
	"bytes"
	"strings"
	"testing"
)

func TestData(t *testing.T) {
	for _, sp := range []struct {
		size               uint32
		payBytes, sideCell int
	}{
		{Data16B, 16, 26},
		{Data32B, 32, 32},
		{Data64B, 64, 40},
	} {
		w := sp.sideCell * 12
		r, err := NewData(w, w)
		if err != nil {
			t.Fatal(err)
		}
		cam := Camera{Fx: 900, Fy: 900, Cx: float64(w-1) * 0.5, Cy: float64(w-1) * 0.5}
		payload := make([]byte, sp.payBytes)
		for i := range payload {
			payload[i] = byte((0x80 + i*29 + sp.payBytes) & 0xff)
		}

		for _, mode := range []uint32{DataPublic, DataSecret} {
			m := DataPrint{Size: sp.size, SideM: 0.12, Tenant: 0x13572468, KeyMode: mode}
			if mode == DataSecret {
				for i := range m.Key {
					m.Key[i] = byte(0x21 + 13*i)
				}
			}
			n, ink, err := m.EncodeGrid(payload)
			if err != nil || n != sp.sideCell || len(ink) != n*n {
				t.Fatalf("grid %d: %v", n, err)
			}
			svg, err := m.RenderSVG(payload)
			if err != nil || !strings.Contains(svg, "</svg>") {
				t.Fatal("SVG", err)
			}
			im, err := m.Render(payload, w)
			if err != nil {
				t.Fatal(err)
			}

			for _, opt := range []DataOptions{
				{Backend: BackendScalar, Effort: DataUltraFast, RawEffort: true},
				{Effort: DataFast},
				{Effort: DataBalanced},
				{},
			} {
				d, err := r.Detect(im, w, cam, m, opt)
				if err != nil || d == nil || !bytes.Equal(d.Payload, payload) || d.Tenant != m.Tenant ||
					d.PayloadBytes != uint32(sp.payBytes) || !d.CovarianceValid || d.Inliers < 4 {
					t.Fatalf("detect size=%d mode=%d opt=%+v: %v (d=%+v)", sp.size, mode, opt, err, d)
				}
			}

			m.Tenant++
			if d, err := r.Detect(im, w, cam, m, DataOptions{}); err != nil || d != nil {
				t.Fatal("wrong tenant", err)
			}
			if _, err := r.Detect(im[:w*w-1], w, cam, m, DataOptions{}); err == nil {
				t.Fatal("short frame")
			}
			if _, _, err := m.EncodeGrid(payload[:len(payload)-1]); err == nil {
				t.Fatal("short payload")
			}
			m.KeyMode = DataSecret
			m.Key = [16]byte{}
			if _, _, err := m.EncodeGrid(payload); err == nil {
				t.Fatal("empty secret key")
			}
		}
	}
}
