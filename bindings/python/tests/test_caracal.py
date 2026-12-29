from pathlib import Path
import re
import unittest
import caracal


class TestCaracal(unittest.TestCase):
    def test_markers(self):
        for profile in range(4):
            pixels = 240 if profile == 2 else 275
            reader = caracal.Detector(pixels, pixels, profile)
            camera = reader.config.camera
            camera.fx = camera.fy = 600
            camera.cx = camera.cy = (pixels-1)/2
            image = caracal.render(profile, 195, pixels)
            for data in (memoryview(image), bytes(image)):
                result = reader.detect(data)
                self.assertEqual([d.id for d in result], [195])
                self.assertTrue(result[0].pose_valid)
                self.assertTrue(result[0].covariance_valid)
                self.assertGreaterEqual(result[0].pose_ambiguity, 1)
                self.assertGreaterEqual(len(reader.points(data, result[0])), 4)

    def test_multiple_and_render_bounds(self):
        with self.assertRaises(ValueError):
            caracal.render(caracal.GRID, 3664, 128)
        self.assertEqual(len(caracal.render(caracal.ARRAY16, 4095, 128)), 128 * 128)
        self.assertEqual(len(caracal.render(caracal.SC2, 4095, 128)), 128 * 128)

        w, h, s = 560, 280, 240
        t1 = caracal.render(caracal.GRID, 41, s)
        t2 = caracal.render(caracal.GRID, 219, s)
        frame = bytearray([235] * (w * h))
        for y in range(s):
            frame[(20 + y) * w + 20 : (20 + y) * w + 20 + s] = t1[y * s : (y + 1) * s]
            frame[(20 + y) * w + 300 : (20 + y) * w + 300 + s] = t2[y * s : (y + 1) * s]
        reader = caracal.Detector(w, h, caracal.GRID)
        reader.config.camera.fx = reader.config.camera.fy = 500
        reader.config.camera.cx, reader.config.camera.cy = 279.5, 139.5
        hits = reader.detect(frame)
        self.assertEqual(sorted(d.id for d in hits), [41, 219])
        one_hit = reader.detect(frame, max_detections=1)
        self.assertEqual(len(one_hit), 1)

    def test_bad_frame(self):
        with self.assertRaises(ValueError):
            caracal.Detector(80, 80).detect(bytearray(6399))

    def test_geometry(self):
        from math import sin, cos
        g = caracal.Geometry(12)
        left, right, robot, board = [], [], [], []
        for i in range(9):
            a, b = .38*cos(i), .4*sin(.7*i)
            r = [cos(a), sin(a)*sin(b), sin(a)*cos(b),
                 0, cos(b), -sin(b), -sin(a), cos(a)*sin(b), cos(a)*cos(b)]
            t = [.06*sin(i), .04*cos(i), .5+.03*cos(i)]
            board.append(caracal.Transform(tuple(r), tuple(t)))
            inv = [r[k+3*j] for k in range(3) for j in range(3)]
            robot.append(caracal.Transform(tuple(inv), tuple(
                -sum(t[k]*inv[3*j+k] for k in range(3)) for j in range(3))))
            for views, baseline in ((left, 0), (right, .065)):
                frame = []
                for j in range(25):
                    x, y = .035*(j%5-2), .035*(j//5-2)
                    u, v, z = (t[k]+r[k*3]*x+r[k*3+1]*y for k in range(3))
                    frame.append(caracal.Point(x, y, 319.5+540*(u-baseline)/z, 239.5+545*v/z))
                views.append(frame)
        k, poses = g.calibrate(caracal.PINHOLE, 640, 480, left)
        self.assertAlmostEqual(k.camera.fx, 540, places=4)
        self.assertEqual(poses[0].inliers, 25)
        self.assertTrue(g.estimate_pose(k.camera, left[0]).covariance_valid)
        identity = caracal.Transform((1,0,0,0,1,0,0,0,1), (0,0,0))
        result = g.localize_rig(k.camera, [(45, caracal.GRID, .16, identity, left[0])])
        self.assertEqual(result.matched_markers, 1)
        stereo, poses = g.calibrate_stereo(k.camera, k.camera, left, right)
        self.assertAlmostEqual(stereo.baseline_m, .065, places=6)
        self.assertAlmostEqual(poses[1].pose.translation[2], board[1].translation[2], places=5)
        hand = g.calibrate_hand_eye(caracal.EYE_IN_HAND, robot, board)
        self.assertAlmostEqual(hand.transform.rotation[0], 1, places=6)
        with self.assertRaises(ValueError):
            g.calibrate_stereo(k.camera, k.camera, left, right[:-1])
        with self.assertRaises(ValueError):
            g.calibrate(caracal.PINHOLE, 640, 480, left[:2])

    def test_enum_and_status_parity_with_c_header(self):
        import os
        env_src = os.environ.get("CARACAL_SRC_DIR")
        sdist_hdr = Path(__file__).resolve().parents[1] / "_csrc/include/caracal/caracal.h"
        if env_src and (Path(env_src) / "include/caracal/caracal.h").is_file():
            hdr_path = Path(env_src) / "include/caracal/caracal.h"
        elif sdist_hdr.is_file():
            hdr_path = sdist_hdr
        else:
            hdr_path = Path(__file__).resolve().parents[3] / "include/caracal/caracal.h"
        hdr = hdr_path.read_text(encoding="utf-8")

        def parse_enum(type_name):
            m = re.search(rf"typedef\s+enum\s*\{{([^}}]*)\}}\s*{type_name}\s*;", hdr)
            self.assertIsNotNone(m)
            body = re.sub(r"/\*.*?\*/", "", m.group(1), flags=re.S)
            out, nxt = {}, 0
            for raw in body.split(","):
                tok = raw.strip()
                if not tok:
                    continue
                if "=" in tok:
                    k, v = map(str.strip, tok.split("="))
                    nxt = int(v)
                    out[k] = nxt
                else:
                    out[tok] = nxt
                nxt += 1
            return out

        self.assertEqual(parse_enum("caracal_status_t"), {
            "CARACAL_OK": caracal.OK,
            "CARACAL_INVALID_ARGUMENT": caracal.INVALID_ARGUMENT,
            "CARACAL_ABI_MISMATCH": caracal.ABI_MISMATCH,
            "CARACAL_BUFFER_TOO_SMALL": caracal.BUFFER_TOO_SMALL,
            "CARACAL_UNSUPPORTED_BACKEND": caracal.UNSUPPORTED_BACKEND,
            "CARACAL_DEGENERATE": caracal.DEGENERATE,
            "CARACAL_NO_CONVERGENCE": caracal.NO_CONVERGENCE,
        })
        self.assertEqual(parse_enum("caracal_backend_t"), {
            "CARACAL_AUTO": caracal.AUTO,
            "CARACAL_SCALAR": caracal.SCALAR,
            "CARACAL_AVX2": caracal.AVX2,
            "CARACAL_AVX512BW": caracal.AVX512BW,
            "CARACAL_NEON": caracal.NEON,
            "CARACAL_WASM_SIMD128": caracal.WASM_SIMD128,
        })
        self.assertEqual(parse_enum("caracal_profile_t"), {
            "CARACAL_FAR": caracal.FAR,
            "CARACAL_GRID": caracal.GRID,
            "CARACAL_ARRAY16": caracal.ARRAY16,
            "CARACAL_SC2": caracal.SC2,
        })
        self.assertEqual(parse_enum("caracal_model_t"), {
            "CARACAL_PINHOLE": caracal.PINHOLE,
            "CARACAL_BROWN_CONRADY": caracal.BROWN_CONRADY,
            "CARACAL_KANNALA_BRANDT": caracal.KANNALA_BRANDT,
        })
        self.assertEqual(parse_enum("caracal_detect_flags_t"), {
            "CARACAL_FLAG_NONE": 0,
            "CARACAL_FLAG_ALLOW_MIRRORED": caracal.MIRRORED,
            "CARACAL_FLAG_ALLOW_INVERTED": caracal.INVERTED,
            "CARACAL_FLAG_POSE": caracal.POSE,
            "CARACAL_FLAG_REFINE": caracal.REFINE,
            "CARACAL_FLAG_UNDISTORT": caracal.UNDISTORT,
            "CARACAL_FLAG_FAST": caracal.FAST,
            "CARACAL_FLAG_MOTION_BLUR": caracal.MOTION_BLUR,
        })
        self.assertEqual(caracal.DEFAULT_FLAGS, caracal.POSE | caracal.REFINE | caracal.UNDISTORT)
        self.assertEqual(parse_enum("caracal_xr_profile_t"), {
            "CARACAL_XR_ANCHOR": caracal.XR_ANCHOR,
        })
        self.assertEqual(parse_enum("caracal_xr_key_mode_t"), {
            "CARACAL_XR_PUBLIC": caracal.XR_PUBLIC,
            "CARACAL_XR_SECRET": caracal.XR_SECRET,
        })
        self.assertEqual(parse_enum("caracal_data_size_t"), {
            "CARACAL_DATA_16B": caracal.DATA_16B,
            "CARACAL_DATA_32B": caracal.DATA_32B,
            "CARACAL_DATA_64B": caracal.DATA_64B,
        })
        self.assertEqual(parse_enum("caracal_data_key_mode_t"), {
            "CARACAL_DATA_PUBLIC": caracal.DATA_PUBLIC,
            "CARACAL_DATA_SECRET": caracal.DATA_SECRET,
        })
        self.assertEqual(parse_enum("caracal_data_effort_t"), {
            "CARACAL_DATA_ULTRA_FAST": caracal.DATA_ULTRA_FAST,
            "CARACAL_DATA_FAST": caracal.DATA_FAST,
            "CARACAL_DATA_BALANCED": caracal.DATA_BALANCED,
            "CARACAL_DATA_DEEP": caracal.DATA_DEEP,
        })
        for st in range(7):
            self.assertNotEqual(caracal.status_string(st), "unknown status")
        for be in range(6):
            self.assertNotEqual(caracal.backend_name(be), "unknown")
        self.assertTrue(caracal.available(caracal.SCALAR))
        self.assertFalse(caracal.available(caracal.WASM_SIMD128))
        self.assertNotEqual(caracal.available_backends() & (1 << caracal.SCALAR), 0)
        self.assertGreaterEqual(caracal.active_backend(), caracal.SCALAR)
