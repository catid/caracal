"""Monochrome XR printing and detection. Use one detector per live stream."""
import ctypes as C
import threading

from . import Camera, Point, Pose, PoseOptions, _Workspace, _check, _fields, _fn, D, I, P, S, U

XR_ANCHOR, XR_TAG32, XR_UUID128 = range(1, 4)
XR_PUBLIC, XR_SECRET = range(1, 3)
_Bytes16 = C.c_ubyte * 16


def _bytes16(value):
    view = memoryview(value).cast("B")
    if len(view) != 16:
        raise ValueError("expected exactly 16 bytes")
    return _Bytes16.from_buffer_copy(view)


class XRPrint(C.Structure):
    """side_m includes any black frame and excludes the quiet zone."""
    _fields_ = _fields(U, "abi_version struct_size print tenant key_mode reserved") + [
        ("key", _Bytes16), ("side_m", D)]

    def __init__(self, profile=XR_ANCHOR, *, side_m=.1, tenant=0, key_mode=XR_PUBLIC, key=None):
        super().__init__()
        if not (XR_ANCHOR <= profile <= XR_UUID128 and 0 <= tenant < 2**32 and
                key_mode in (XR_PUBLIC, XR_SECRET) and 0 < side_m <= 1e6):
            raise ValueError("invalid XR print parameters")
        if (key is not None) != (key_mode == XR_SECRET):
            raise ValueError("supply a 16-byte key only for XR_SECRET")
        _init_print(C.byref(self))
        self.print, self.side_m, self.tenant = profile, side_m, tenant
        self.key_mode = key_mode
        if key is not None:
            self.key = _bytes16(key)


class XRConfig(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size backend reserved") + [
        ("marker", XRPrint), ("camera", Camera), ("pose_options", PoseOptions)]

    def __init__(self):
        super().__init__()
        _init_config(C.byref(self))


class XRDetection(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size print tenant payload_bits "
                          "extrapolated_mask point_count tests") + [
        ("payload", _Bytes16), ("visible", C.c_ubyte*30), ("reserved", C.c_ubyte*2),
        ("corners", D*8), ("pose", Pose), ("points", Point*64)] + _fields(
        U, "visible_cells hard_errors")

    def __init__(self):
        super().__init__()
        _init_detection(C.byref(self))


if (list(map(C.sizeof, (XRPrint, XRConfig, XRDetection))) != [48, 328, 2616] or
        XRPrint.key.offset != 24 or XRConfig.camera.offset != 64 or
        XRDetection.pose.offset != 144 or XRDetection.points.offset != 560):
    raise ImportError("incompatible XR ABI")

_init_print = _fn("xr_print_init", None, P)
_init_config = _fn("xr_config_init", None, P)
_init_detection = _fn("xr_detection_init", None, P)
_size = _fn("xr_workspace_size", S, I, I)
_grid = _fn("xr_encode_grid", I, C.POINTER(XRPrint), P, P, S, P)
_render = _fn("xr_render_gray", I, C.POINTER(XRPrint), P, I, P, I, S)
_svg = _fn("xr_render_svg", I, C.POINTER(XRPrint), P, P, S, P)
_detect = _fn("xr_detect", I, C.POINTER(XRConfig), _Workspace, P, I, I, I, P, P)


def xr_encode_grid(marker, payload):
    """Return (padded side in cells, row-major ink bytes)."""
    ink, cells = (C.c_ubyte*400)(), I()
    _check(_grid(marker, _bytes16(payload), ink, len(ink), C.byref(cells)))
    return cells.value, bytes(ink[:cells.value**2])


def xr_render(marker, payload, pixels):
    """Render a square grayscale bytearray at an integral cell pitch."""
    if not (1 <= pixels <= 16384):
        raise ValueError("invalid pixel count")
    image = bytearray(pixels*pixels)
    _check(_render(marker, _bytes16(payload), pixels, (C.c_ubyte*len(image)).from_buffer(image),
                   pixels, len(image)))
    return image


def xr_render_svg(marker, payload):
    required, data = S(), _bytes16(payload)
    _check(_svg(marker, data, None, 0, C.byref(required)))
    buf = C.create_string_buffer(required.value)
    _check(_svg(marker, data, buf, len(buf), C.byref(required)))
    return buf.value.decode("ascii")


class XRDetector:
    """Set config.camera before detection. A pose prior is optional."""
    def __init__(self, width, height, marker):
        if not (32 <= width <= 16384 and 32 <= height <= 16384):
            raise ValueError("invalid XR detector dimensions")
        self.config = XRConfig()
        self.config.marker = marker
        self._width, self._height = width, height
        self._scratch = C.create_string_buffer(_size(width, height))
        self._lock = threading.Lock()

    def detect(self, image, stride=None):
        """Return an XRDetection or None. Writable buffers are borrowed."""
        w, h = self._width, self._height
        stride = w if stride is None else stride
        view = memoryview(image).cast("B")
        if not (w <= stride and stride*h < 2**31 and len(view) >= stride*(h-1)+w):
            raise ValueError("invalid stride or image length")
        array = C.c_ubyte*len(view)
        data = array.from_buffer_copy(view) if view.readonly else array.from_buffer(view)
        result, count = XRDetection(), I()
        with self._lock:
            ws = _Workspace(C.addressof(self._scratch), len(self._scratch))
            _check(_detect(self.config, ws, data, w, h, stride, C.byref(result), C.byref(count)))
        return result if count.value else None
