package caracal

import "testing"

func TestBlank(t *testing.T) {
	for p := Far; p <= M3; p++ {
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
	for p := Far; p <= M3; p++ {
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
