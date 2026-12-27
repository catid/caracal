import ctypes as C
import unittest

import caracal as c


class TestXR(unittest.TestCase):
    def test_roundtrip(self):
        for profile, cells, bits in [(c.XR_ANCHOR, 18, 15), (c.XR_TAG32, 16, 32),
                                     (c.XR_UUID128, 20, 128)]:
            for secret in (False, True):
                mode = {"key_mode": c.XR_SECRET, "key": bytes(range(16))} if secret else {}
                m = c.XRPrint(profile, tenant=0xfedcba98, side_m=.14, **mode)
                payload = (2**bits - 1).to_bytes(16, "little")
                side, ink = c.xr_encode_grid(m, payload)
                self.assertEqual((side, len(ink)), (cells, cells*cells))
                self.assertIn("</svg>", c.xr_render_svg(m, payload))
                w = cells*16
                data = c.xr_render(m, payload, w)
                self.assertEqual(len(data), w*w)
                reader = c.XRDetector(w, w, m)
                cam = reader.config.camera
                cam.fx = cam.fy = 1400
                cam.cx = cam.cy = (w-1)*.5
                hit = reader.detect(bytes(data))
                self.assertEqual(bytes(hit.payload), payload)
                self.assertEqual(hit.tenant, m.tenant)
                self.assertEqual(hit.point_count, hit.pose.inliers)
                self.assertEqual(hit.pose.iterations, 2)
                self.assertTrue(hit.pose.covariance_valid)
                o = reader.config.pose_options
                o.has_prior_pose = 1
                o.prior_translation[:] = hit.pose.pose.translation
                o.prior_rotation[:] = hit.pose.pose.rotation
                self.assertEqual(bytes(reader.detect(memoryview(data)).payload), payload)
                reader.config.marker.tenant += 1
                self.assertIsNone(reader.detect(data))

    def test_contract(self):
        self.assertEqual([C.sizeof(t) for t in (c.XRPrint, c.XRConfig, c.XRDetection)], [48, 328, 2616])
        self.assertEqual([field.offset for field in (
            c.XRPrint.side_m, c.XRConfig.pose_options, c.XRDetection.payload, c.XRDetection.visible,
            c.XRDetection.corners, c.XRDetection.points, c.XRDetection.visible_cells)],
            [40, 160, 32, 48, 80, 560, 2608])
        m = c.XRPrint()
        for kw in ({"key": bytes(16)}, {"key_mode": c.XR_SECRET},
                   {"key_mode": c.XR_SECRET, "key": b"short"}, {"tenant": 2**32}):
            with self.assertRaises(ValueError):
                c.XRPrint(**kw)
        for payload in (bytes(15), bytes(17), b"\0\x80"+bytes(14)):
            with self.assertRaises(ValueError):
                c.xr_encode_grid(m, payload)
        with self.assertRaises(ValueError):
            c.xr_render(m, bytes(16), 257)
        with self.assertRaises(ValueError):
            c.XRDetector(64, 64, m).detect(bytes(4095))
