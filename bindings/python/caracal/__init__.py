"""ctypes interface to libcaracal 1.0. Use one Detector per concurrent reader."""
import ctypes as C
import ctypes.util
import os
import threading

FAR, GRID, ARRAY16, M1, M3 = range(5)
PINHOLE, BROWN_CONRADY, KANNALA_BRANDT = range(3)
MIRRORED, INVERTED, POSE, REFINE, MULTIPLE, UNDISTORT, FAST = (1 << i for i in range(7))
U, D, I, S, P = C.c_uint32, C.c_double, C.c_int, C.c_size_t, C.c_void_p
_lib = C.CDLL(os.environ.get("CARACAL_LIBRARY") or ctypes.util.find_library("caracal") or "libcaracal.so")


def _fields(t, names):
    return [(key, t) for key in names.split()]


class Camera(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size model reserved") + _fields(
        D, "fx fy cx cy k1 k2 k3 k4 p1 p2")


class Config(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size profile backend detect_flags reserved") + [
        ("side_m", D), ("erasure_mask", C.c_uint64), ("camera", Camera)]


class Detection(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size") + _fields(
        I, "id pose_valid mirrored inverted tier mesh_count") + [
        ("corners", D*8), ("rotation", D*9), ("translation", D*3)] + _fields(
        D, "reproj_err_px confidence vtc_bits margin") + [("mesh_xy", D*450)]


class _Workspace(C.Structure):
    _fields_ = [("data", P), ("bytes", S)]


class RenderOptions(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size profile id pixels black white logo") + _fields(
        D, "side_mm quiet logo_width logo_height")


def _fn(name, result, *args):
    func = getattr(_lib, "caracal_" + name)
    func.argtypes, func.restype = args, result
    return func


if _fn("abi_version", U)() != 1 or list(map(C.sizeof, (Config, Detection, RenderOptions))) != [136, 3824, 64]:
    raise ImportError("incompatible Caracal ABI")

_init = _fn("config_init", None, P)
_init_det = _fn("detection_init", None, P)
_size = _fn("workspace_size", S, I, I)
_detect = _fn("detect", I, P, _Workspace, P, I, I, I, P, I, P)
_message = _fn("status_string", C.c_char_p, I)
_render_init = _fn("render_options_init", None, P)
_render = _fn("render_gray", I, P, P, I, S)


def _check(status):
    if status:
        raise ValueError(_message(status).decode())


def render(profile, marker_id, pixels=512, quiet=0.125):
    if not (16 <= pixels <= 16384 and 0 <= profile <= 4 and 0 <= marker_id <= 4095):
        raise ValueError("invalid marker")
    options = RenderOptions()
    _render_init(C.byref(options))
    options.profile, options.id, options.pixels, options.quiet = profile, marker_id, pixels, quiet
    image = bytearray(pixels*pixels)
    _check(_render(C.byref(options), (C.c_ubyte*len(image)).from_buffer(image), pixels, len(image)))
    return image


class Detector:
    def __init__(self, width, height, profile=FAR):
        if not (32 <= width <= 16384 and 32 <= height <= 16384 and 0 <= profile <= 4):
            raise ValueError("invalid detector dimensions or profile")
        self._width, self._height = width, height
        self._scratch = C.create_string_buffer(_size(width, height))
        self._lock = threading.Lock()
        self.config = Config()
        _init(C.byref(self.config))
        self.config.profile = profile

    def detect(self, image, stride=None, capacity=1):
        """Accept a contiguous byte buffer. Writable buffers are borrowed."""
        w, h = self._width, self._height
        stride = w if stride is None else stride
        view = memoryview(image).cast("B")
        if not (1 <= capacity <= 65536 and w <= stride < 2**31 and len(view) >= stride*(h-1)+w):
            raise ValueError("invalid capacity, stride or image length")
        array = C.c_ubyte*len(view)
        data = array.from_buffer_copy(view) if view.readonly else array.from_buffer(view)
        result = (Detection*capacity)()
        for slot in result:
            _init_det(C.byref(slot))
        count = I()
        with self._lock:
            ws = _Workspace(C.addressof(self._scratch), len(self._scratch))
            _check(_detect(C.byref(self.config), ws, data, w, h, stride, result, capacity, C.byref(count)))
        return result[:count.value]
