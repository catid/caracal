import unittest
import caracal
from caracal.video import Video, FrameMeta, RGBA32, NV12, NV21, I420


class Tracking(unittest.TestCase):
    def test_frames(self):
        s = 272
        gray = caracal.render(caracal.FAR, 195, s)
        video = Video(s, s)
        first, = video.push(gray)
        self.assertEqual((first.id, first.age_frames), (195, 1))
        rgba = bytearray([255]) * (4*s*s)
        for channel in range(3):
            rgba[channel::4] = gray
        second, = video.push(rgba, RGBA32, meta=FrameMeta(timestamp_us=200))
        self.assertEqual((second.track_id, second.age_frames), (first.track_id, 2))
        with self.assertRaises(ValueError):
            video.push(gray, stride=s+1)
        with self.assertRaises(ValueError):
            video.push(gray, NV12, uv=b'x')
        for fmt in (NV12, NV21, I420):
            video.reset()
            kwargs = dict(uv=bytes(s*s//2))
            if fmt == I420:
                kwargs = dict(uv=bytes(s*s//4), v=bytes(s*s//4))
            hit, = video.push(gray, fmt, **kwargs)
            self.assertEqual((hit.id, hit.age_frames), (195, 1))
        for kind in ("xr", "data"):
            stream = Video(s, s, kind)
            self.assertFalse(stream.push(bytes(s*s)))
            stream.reset()

    def test_payload_tracks(self):
        payload = bytes([1]) + bytes(15)
        tag = caracal.xr_render(caracal.XRPrint(), payload, 216)
        config = caracal.XRConfig()
        config.camera.fx = config.camera.fy = 1100
        config.camera.cx = config.camera.cy = 107.5
        hit, = Video(216, 216, "xr", tracks=1, detector=config).push(tag)
        self.assertEqual(bytes(hit.anchor.payload), payload)
        self.assertTrue(any(hit.stabilized_corners))
        tag = caracal.data_render(caracal.DataPrint(caracal.DATA_16B), payload, 208)
        hit, = Video(208, 208, "data", tracks=1).push(tag)
        self.assertEqual(bytes(hit.payload[:hit.payload_bytes]), payload)
