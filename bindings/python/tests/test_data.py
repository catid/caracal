import unittest
import caracal


class TestCaracalData(unittest.TestCase):
    def test_roundtrip_all_sizes_and_modes(self):
        specs = [
            (caracal.DATA_16B, 16, 26, 22),
            (caracal.DATA_32B, 32, 32, 28),
            (caracal.DATA_64B, 64, 40, 36),
        ]
        secret_key = bytes(0x21 + 13 * i for i in range(16))

        for size_id, nbytes, padded_cells, frame_cells in specs:
            payload = bytes((0x80 + i * 29 + nbytes) & 0xFF for i in range(nbytes))
            pitch = 12
            pixels = padded_cells * pitch

            for use_secret in (False, True):
                marker = caracal.DataPrint(
                    size_id,
                    side_m=0.12,
                    tenant=0x13572468,
                    key_mode=caracal.DATA_SECRET if use_secret else caracal.DATA_PUBLIC,
                    key=secret_key if use_secret else None,
                )
                cells, ink = caracal.data_encode_grid(marker, payload)
                self.assertEqual(cells, padded_cells)
                self.assertEqual(len(ink), padded_cells * padded_cells)

                svg = caracal.data_render_svg(marker, payload)
                self.assertTrue(svg.startswith("<svg ") and "</svg>" in svg)

                img = caracal.data_render(marker, payload, pixels)
                self.assertEqual(len(img), pixels * pixels)

                reader = caracal.DataDetector(pixels, pixels, marker)
                cam = reader.config.camera
                cam.fx = cam.fy = 900.0
                cam.cx = cam.cy = (pixels - 1) * 0.5

                for eff in (
                    caracal.DATA_ULTRA_FAST,
                    caracal.DATA_FAST,
                    caracal.DATA_BALANCED,
                    caracal.DATA_DEEP,
                ):
                    reader.config.effort = eff
                    for buf in (img, bytes(img)):
                        hit = reader.detect(buf)
                        self.assertIsNotNone(hit)
                        self.assertEqual(hit.size, size_id)
                        self.assertEqual(hit.tenant, 0x13572468)
                        self.assertEqual(hit.payload_bytes, nbytes)
                        self.assertEqual(hit.payload_data(), payload)
                        self.assertGreaterEqual(hit.verify_calls, 1)
                        self.assertLess(hit.mask_id, 4)
                        self.assertEqual(hit.pose.covariance_valid, 1)
                        self.assertGreaterEqual(hit.pose.inliers, 4)
                        expected_z = 0.12 * 900.0 / (frame_cells * pitch)
                        self.assertAlmostEqual(hit.pose.pose.translation[2], expected_z, delta=0.01)

                # Strided frame
                stride = pixels + 7
                strided = bytearray([235] * (pixels * stride))
                for y in range(pixels):
                    strided[y * stride : y * stride + pixels] = img[y * pixels : (y + 1) * pixels]
                shit = reader.detect(strided, stride=stride)
                self.assertIsNotNone(shit)
                self.assertEqual(shit.payload_data(), payload)

                # Tenant mismatch -> None
                reader.config.marker.tenant ^= 1
                self.assertIsNone(reader.detect(img))
                reader.config.marker.tenant ^= 1

    def test_validation_errors(self):
        with self.assertRaises(ValueError):
            caracal.DataPrint(0)
        with self.assertRaises(ValueError):
            caracal.DataPrint(caracal.DATA_16B, key_mode=caracal.DATA_SECRET)
        with self.assertRaises(ValueError):
            caracal.DataPrint(caracal.DATA_16B, key=bytes(16))
        with self.assertRaises(ValueError):
            caracal.DataPrint(caracal.DATA_16B, key_mode=caracal.DATA_SECRET, key=bytes(15))

        m = caracal.DataPrint(caracal.DATA_16B)
        with self.assertRaises(ValueError):
            caracal.data_encode_grid(m, bytes(15))
        with self.assertRaises(ValueError):
            caracal.data_render(m, bytes(16), 259)
        with self.assertRaises(ValueError):
            caracal.DataDetector(260, 260, m).detect(bytearray(260 * 260 - 1))
