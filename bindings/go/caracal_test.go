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
