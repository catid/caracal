import unittest
import caracal


class TestCaracal(unittest.TestCase):
    def test_markers(self):
        for profile in range(5):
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

    def test_bad_frame(self):
        with self.assertRaises(ValueError):
            caracal.Detector(80, 80).detect(bytearray(6399))
