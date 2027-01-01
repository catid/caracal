"""Bounded Position, XR and Data video streams for the Caracal 1.0 image API."""
import ctypes as C
import threading
from . import (Camera, Config, Detection, Image, Pose, PoseOptions, Transform, XRConfig,
               XRDetection, DataConfig, _check, _fields, _fn, D, I, P, S, U)

GRAY8, RGB24, BGR24, RGBA32, BGRA32, NV12, NV21, I420 = range(8)


class FrameMeta(C.Structure):
    _fields_ = ([("timestamp_us", C.c_uint64)] +
                _fields(U, "flags has_camera has_pose_options reserved") +
                [("camera", Camera), ("pose_options", PoseOptions)])


class DataHit(C.Structure):
    _fields_ = (_fields(U, "track_id age_frames verified source looks") +
                [("split_bin", I), ("payload_bytes", U), ("payload_changed", U),
                 ("payload", C.c_ubyte*64), ("corners", D*8), ("pose", Pose),
                 ("pose_valid", U), ("reserved", U)])


class XRHit(C.Structure):
    _fields_ = [("track_id", U), ("age_frames", U), ("anchor", XRDetection),
                ("stabilized_corners", D*8), ("stabilized_pose", Transform)]


if list(map(C.sizeof, (FrameMeta, DataHit, XRHit))) != [288, 584, 2784]:
    raise ImportError("incompatible Caracal video ABI")


def _plane(buf, row, rows, stride):
    data = memoryview(buf).cast("B")
    stride = row if stride is None else stride
    if type(stride) is not int or not row <= stride < 2**31 or len(data) < (rows-1)*stride+row:
        raise ValueError("invalid stride or truncated plane")
    array = C.c_ubyte * len(data)
    return (array.from_buffer_copy(data) if data.readonly else array.from_buffer(data)), stride


class Video:
    """One fixed geometry. Pass separate U and V planes for I420, UV or VU for NV12 or NV21."""

    def __init__(self, width, height, kind="position", *, tracks=8, detector=None):
        if not all(type(x) is int and 64 <= x <= 16384 for x in (width, height)):
            raise ValueError("invalid dimensions")
        if type(tracks) is not int or not 1 <= tracks <= 64:
            raise ValueError("invalid track count")
        prefix, record, self._hit = {
            "position": ("video_", Config, Detection),
            "xr": ("xr_video_", XRConfig, XRHit),
            "data": ("data_video_", DataConfig, DataHit),
        }[kind]

        class Settings(C.Structure):
            _fields_ = [("detector", record), ("width", I), ("height", I),
                        ("tracks", U), ("max_missed_frames", U)]

        cfg = Settings()
        _fn(prefix+"config_init", None, P)(C.byref(cfg))
        if detector is not None:
            cfg.detector = detector
        cfg.width, cfg.height, cfg.tracks = width, height, tracks
        size = _fn(prefix+"workspace_size", S, P)(C.byref(cfg))
        if not size:
            raise ValueError("invalid video configuration")
        self._arena = C.create_string_buffer(size+63)
        self._handle = P()
        addr = (C.addressof(self._arena)+63) & ~63
        _check(_fn(prefix+"init", I, P, P, S, P)(C.byref(cfg), addr, size, C.byref(self._handle)))
        self._push = _fn(prefix+"push", I, P, P, P, I, P)
        self._push_meta = _fn(prefix+"push_with_meta", I, P, P, P, P, I, P)
        self._reset = _fn(prefix+"reset", None, P)
        self._width, self._height, self._tracks = width, height, tracks
        self._lock = threading.Lock()

    def reset(self):
        with self._lock:
            self._reset(self._handle)

    def push(self, data, format=GRAY8, *, stride=None, uv=None, uv_stride=None,
             v=None, v_stride=None, meta=None):
        if type(format) is not int or format not in range(8):
            raise ValueError("invalid pixel format")
        w, h = self._width, self._height
        if (format >= NV12 and (w | h) & 1) or ((uv is not None) != (format >= NV12)
                                               or (v is not None) != (format == I420)):
            raise ValueError("invalid chroma layout")
        buf, pitch = _plane(data, w*(1, 3, 3, 4, 4, 1, 1, 1)[format], h, stride)
        image = Image(format, w, h, 0, C.addressof(buf), pitch)
        if uv is not None:
            chroma, image.uv_stride_bytes = _plane(uv, w//2 if v is not None else w, h//2, uv_stride)
            image.uv_data = C.addressof(chroma)
        if v is not None:
            red, image.v_stride_bytes = _plane(v, w//2, h//2, v_stride)
            image.v_data = C.addressof(red)
        hits, count = (self._hit*self._tracks)(), I()
        args = (hits, self._tracks, C.byref(count))
        with self._lock:
            if meta is None:
                _check(self._push(self._handle, C.byref(image), *args))
            elif isinstance(meta, FrameMeta):
                _check(self._push_meta(self._handle, C.byref(image), C.byref(meta), *args))
            else:
                raise TypeError("expected FrameMeta")
        return hits[:count.value]
