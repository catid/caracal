"""Printable optical data tags (16 / 32 / 64 B) with Bobcat 2.0.0 FEC and 40-bit SipHash-2-4."""
import ctypes as C
import math
import threading

from . import Image, Camera, Pose, PoseOptions, _Workspace, _check, _fields, _fn, D, I, P, S, U

DATA_16B, DATA_32B, DATA_64B = 1, 2, 3
DATA_PUBLIC, DATA_SECRET = 1, 2
DATA_ULTRA_FAST, DATA_FAST, DATA_BALANCED, DATA_DEEP = range(4)

_SIZE_BYTES = {DATA_16B: 16, DATA_32B: 32, DATA_64B: 64}
_Bytes16 = C.c_ubyte * 16
_Bytes64 = C.c_ubyte * 64


def _bytes16(value):
    view = memoryview(value).cast("B")
    if len(view) != 16:
        raise ValueError("expected exactly 16 bytes")
    return _Bytes16.from_buffer_copy(view)


def _payload_buf(marker, payload):
    if not isinstance(marker, DataPrint):
        raise TypeError("expected DataPrint instance")
    need = _SIZE_BYTES.get(int(marker.size))
    if need is None:
        raise ValueError("invalid DataPrint size")
    view = memoryview(payload).cast("B")
    if len(view) != need:
        raise ValueError(f"expected exactly {need} payload bytes")
    return (C.c_ubyte * need).from_buffer_copy(view), need


class DataPrint(C.Structure):
    """side_m is the measured outer-frame side, excluding the 2-cell quiet zone."""
    _fields_ = _fields(U, "abi_version struct_size size tenant key_mode reserved") + [
        ("key", _Bytes16), ("side_m", D)]

    def __init__(self, size=DATA_16B, *, side_m=0.1, tenant=0, key_mode=DATA_PUBLIC, key=None):
        super().__init__()
        if (size not in _SIZE_BYTES or not (0 <= tenant < 2**32) or
                key_mode not in (DATA_PUBLIC, DATA_SECRET) or
                not (math.isfinite(side_m) and 0 < side_m <= 1e6)):
            raise ValueError("invalid data print parameters")
        if (key is not None) != (key_mode == DATA_SECRET):
            raise ValueError("supply a 16-byte key only for DATA_SECRET")
        _init_print(C.byref(self))
        self.size, self.side_m, self.tenant = size, side_m, tenant
        self.key_mode = key_mode
        if key is not None:
            self.key = _bytes16(key)


class DataConfig(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size backend effort max_verify_calls reserved") + [
        ("marker", DataPrint), ("camera", Camera), ("pose_options", PoseOptions)]

    def __init__(self):
        super().__init__()
        _init_config(C.byref(self))


class DataDetection(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size size tenant payload_bytes "
                          "verify_calls mask_id reserved") + [
        ("payload", _Bytes64), ("corners", D * 8), ("pose", Pose)]

    def __init__(self):
        super().__init__()
        _init_detection(C.byref(self))

    def payload_data(self):
        return bytes(self.payload[:self.payload_bytes])


if (list(map(C.sizeof, (DataPrint, DataConfig, DataDetection))) != [48, 336, 576] or
        DataPrint.key.offset != 24 or DataConfig.marker.offset != 24 or
        DataConfig.camera.offset != 72 or DataConfig.pose_options.offset != 168 or
        DataDetection.payload.offset != 32 or DataDetection.corners.offset != 96 or
        DataDetection.pose.offset != 160):
    raise ImportError("incompatible Caracal Data ABI")

_init_print = _fn("data_print_init", None, P)
_init_config = _fn("data_config_init", None, P)
_init_detection = _fn("data_detection_init", None, P)
_size = _fn("data_workspace_size", S, I, I)
_grid = _fn("data_encode_grid", I, C.POINTER(DataPrint), P, S, P, S, P)
_render = _fn("data_render_gray", I, C.POINTER(DataPrint), P, S, I, P, I, S)
_svg = _fn("data_render_svg", I, C.POINTER(DataPrint), P, S, P, S, P)
_detect = _fn("data_detect", I, C.POINTER(DataConfig), _Workspace, P, P, P)


def data_encode_grid(marker, payload):
    """Return (padded side in cells, row-major ink bytes)."""
    data, nbytes = _payload_buf(marker, payload)
    ink, cells = (C.c_ubyte * 1600)(), I()
    _check(_grid(C.byref(marker), data, nbytes, ink, len(ink), C.byref(cells)))
    return cells.value, bytes(ink[:cells.value ** 2])


def data_render(marker, payload, pixels):
    """Render a square grayscale bytearray at an integral cell pitch (>= 8 px/cell)."""
    if isinstance(pixels, bool) or not isinstance(pixels, int) or not (1 <= pixels <= 16384):
        raise ValueError("invalid pixel count")
    data, nbytes = _payload_buf(marker, payload)
    image = bytearray(pixels * pixels)
    _check(_render(C.byref(marker), data, nbytes, pixels,
                   (C.c_ubyte * len(image)).from_buffer(image), pixels, len(image)))
    return image


def data_render_svg(marker, payload):
    data, nbytes = _payload_buf(marker, payload)
    required = S()
    _check(_svg(C.byref(marker), data, nbytes, None, 0, C.byref(required)))
    buf = C.create_string_buffer(required.value)
    _check(_svg(C.byref(marker), data, nbytes, buf, len(buf), C.byref(required)))
    return buf.value.decode("ascii")


class DataDetector:
    """Set config.camera before detection. One reusable workspace per live stream."""
    def __init__(self, width, height, marker, *, effort=DATA_DEEP, max_verify_calls=64):
        if not isinstance(marker, DataPrint):
            raise TypeError("expected DataPrint instance")
        if (isinstance(width, bool) or isinstance(height, bool) or
                not (32 <= width <= 16384 and 32 <= height <= 16384) or
                effort not in (DATA_ULTRA_FAST, DATA_FAST, DATA_BALANCED, DATA_DEEP) or
                not (1 <= max_verify_calls <= 64)):
            raise ValueError("invalid DataDetector parameters")
        self.config = DataConfig()
        self.config.marker = marker
        self.config.effort = effort
        self.config.max_verify_calls = max_verify_calls
        self._width, self._height = width, height
        self._scratch = C.create_string_buffer(_size(width, height))
        self._lock = threading.Lock()

    def detect(self, image, stride=None):
        """Return a DataDetection or None. Writable buffers are borrowed."""
        w, h = self._width, self._height
        stride = w if stride is None else stride
        view = memoryview(image).cast("B")
        if not (w <= stride and stride * h < 2**31 and len(view) >= stride * (h - 1) + w):
            raise ValueError("invalid stride or image length")
        array = C.c_ubyte * len(view)
        data = array.from_buffer_copy(view) if view.readonly else array.from_buffer(view)
        result, count = DataDetection(), I()
        with self._lock:
            ws = _Workspace(C.addressof(self._scratch), len(self._scratch))
            _check(_detect(C.byref(self.config), ws, C.byref(Image(0, w, h, 0, C.addressof(data), stride)), C.byref(result), C.byref(count)))
        return result if count.value else None
