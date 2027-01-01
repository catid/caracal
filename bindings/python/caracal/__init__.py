"""ctypes interface to libcaracal 1.0 (ABI 1). Use one Detector per concurrent reader."""
import ctypes as C
import ctypes.util
import os
import threading

OK, INVALID_ARGUMENT, ABI_MISMATCH, BUFFER_TOO_SMALL, UNSUPPORTED_BACKEND, DEGENERATE, NO_CONVERGENCE = range(7)
AUTO, SCALAR, AVX2, AVX512BW, NEON, WASM_SIMD128 = range(6)
FAR, GRID, ARRAY16, SC2 = range(4)
PINHOLE, BROWN_CONRADY, KANNALA_BRANDT = range(3)
MIRRORED, INVERTED, POSE, REFINE, UNDISTORT, FAST, MOTION_BLUR = (1 << i for i in range(7))
DEFAULT_FLAGS = POSE | REFINE | UNDISTORT
U, D, I, S, P = C.c_uint32, C.c_double, C.c_int, C.c_size_t, C.c_void_p
def _load_caracal_lib():
    from pathlib import Path
    if env_lib := os.environ.get("CARACAL_LIBRARY"):
        return C.CDLL(env_lib)
    cands = []
    if env_dir := os.environ.get("CARACAL_LIB_DIR"):
        d = Path(env_dir)
        cands.extend(sorted(p for p in d.glob("_libcaracal*") if p.suffix in (".so", ".dylib", ".dll", ".pyd")))
        cands.extend([d / "libcaracal.so", d / "libcaracal.dylib", d / "caracal.dll"])
    pkg_dir = Path(__file__).resolve().parent
    cands.extend(sorted(p for p in pkg_dir.glob("_libcaracal*") if p.suffix in (".so", ".dylib", ".dll", ".pyd")))
    cands.extend([pkg_dir / "libcaracal.so", pkg_dir / "libcaracal.dylib", pkg_dir / "caracal.dll"])
    for cand in cands:
        if cand.is_file():
            return C.CDLL(str(cand))
    return C.CDLL(ctypes.util.find_library("caracal") or "libcaracal.so")


_lib = _load_caracal_lib()


def _fields(t, names):
    return [(key, t) for key in names.split()]


class Camera(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size model reserved") + _fields(
        D, "fx fy cx cy k1 k2 k3 k4 p1 p2")


class PoseOptions(C.Structure):
    _fields_ = _fields(I, "has_seed_pose image_height") + [
        ("seed_rotation", D*9), ("seed_translation", D*3), ("readout_time_s", D),
        ("ang_vel_rad_s", D*3), ("lin_vel_m_s", D*3), ("sigma_px", D)]


class Point(C.Structure):
    _fields_ = _fields(D, "obj_x obj_y img_x img_y")


class Config(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size profile backend detect_flags reserved") + [
        ("side_m", D), ("erasure_mask", C.c_uint64), ("camera", Camera),
        ("pose_options", PoseOptions), ("offset_x_px", D), ("offset_y_px", D)]


class Detection(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size") + _fields(
        I, "id pose_valid mirrored inverted tier mesh_count") + [
        ("corners", D*8), ("rotation", D*9), ("translation", D*3)] + _fields(
        D, "reproj_err_px confidence vtc_bits margin") + [
            ("mesh_xy", D*450), ("pose_ambiguity", D), ("pose_cov", D*36),
            ("covariance_valid", I), ("profile", I), ("board_h", D*8), ("track_id", U), ("age_frames", U)]


class Image(C.Structure):
    _fields_ = [("format", U), ("width", I), ("height", I), ("reserved", U),
                ("data", P), ("stride_bytes", S), ("uv_data", P),
                ("uv_stride_bytes", S), ("v_data", P), ("v_stride_bytes", S)]


class _Workspace(C.Structure):
    _fields_ = [("data", P), ("bytes", S)]


class RenderOptions(C.Structure):
    _fields_ = _fields(U, "abi_version struct_size profile id pixels black white logo") + _fields(
        D, "side_mm quiet logo_width logo_height")


def _fn(name, result, *args):
    func = getattr(_lib, "caracal_" + name)
    func.argtypes, func.restype = args, result
    return func


if _fn("abi_version", U)() != 1 or list(map(C.sizeof, (Config, Detection, RenderOptions))) != [320, 4200, 64]:
    raise ImportError("incompatible Caracal ABI")

_init = _fn("config_init", None, P)
_init_det = _fn("detection_init", None, P)
_size = _fn("workspace_size", S, I, I)
_detect = _fn("detect", I, P, _Workspace, P, P, I, P)
_extract = _fn("extract_points", I, P, _Workspace, P, P, P, I, P)
_message = _fn("status_string", C.c_char_p, I)
_render_init = _fn("render_options_init", None, P)
_render = _fn("render_gray", I, P, P, I, S)


_avail_mask = _fn("available_backends", U)
_active_be = _fn("active_backend", I, I)
_be_name = _fn("backend_name", C.c_char_p, I)
_avail = _fn("available", I, I)


def status_string(status):
    return _message(int(status)).decode()


def backend_name(backend):
    return _be_name(int(backend)).decode()


def available_backends():
    return int(_avail_mask())


def active_backend(requested=AUTO):
    return int(_active_be(int(requested)))


def available(backend):
    return bool(_avail(int(backend)))


def _check(status):
    if status:
        raise ValueError(_message(status).decode())


def render(profile, marker_id, pixels=512, quiet=0.125):
    max_id = 4095 if profile >= ARRAY16 else 3663
    if not (16 <= pixels <= 16384 and 0 <= profile <= 3 and 0 <= marker_id <= max_id):
        raise ValueError("invalid marker")
    options = RenderOptions()
    _render_init(C.byref(options))
    options.profile, options.id, options.pixels, options.quiet = profile, marker_id, pixels, quiet
    image = bytearray(pixels*pixels)
    _check(_render(C.byref(options), (C.c_ubyte*len(image)).from_buffer(image), pixels, len(image)))
    return image


class Detector:
    def __init__(self, width, height, profile=FAR):
        if not (32 <= width <= 16384 and 32 <= height <= 16384 and 0 <= profile <= 3):
            raise ValueError("invalid detector dimensions or profile")
        self._width, self._height = width, height
        self._scratch = C.create_string_buffer(_size(width, height))
        self._lock = threading.Lock()
        self.config = Config()
        _init(C.byref(self.config))
        self.config.profile = profile

    def points(self, image, detection, stride=None):
        """Measure visible calibration points on the original frame."""
        w, h = self._width, self._height
        stride = w if stride is None else stride
        view = memoryview(image).cast("B")
        if not isinstance(detection, Detection) or not (w <= stride < 2**31 and len(view) >= stride*(h-1)+w):
            raise ValueError("invalid frame or detection")
        arr = C.c_ubyte*len(view)
        data = arr.from_buffer_copy(view) if view.readonly else arr.from_buffer(view)
        points, count = (Point*7573)(), I()
        with self._lock:
            ws = _Workspace(C.addressof(self._scratch), len(self._scratch))
            _check(_extract(C.byref(self.config), ws, C.byref(Image(0, w, h, 0, C.addressof(data), stride)), C.byref(detection),
                            points, len(points), C.byref(count)))
        return points[:count.value]

    def detect(self, image, stride=None, capacity=None, max_detections=None):
        """Accept a contiguous byte buffer. Writable buffers are borrowed."""
        w, h = self._width, self._height
        stride = w if stride is None else stride
        if capacity is not None and max_detections is not None and capacity != max_detections:
            raise ValueError("conflicting capacity and max_detections")
        if capacity is None:
            capacity = 64 if max_detections is None else max_detections
        if isinstance(capacity, bool) or not isinstance(capacity, int):
            raise TypeError("capacity must be an integer")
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
            _check(_detect(C.byref(self.config), ws, C.byref(Image(0, w, h, 0, C.addressof(data), stride)), result, capacity, C.byref(count)))
        return result[:count.value]

EYE_IN_HAND, EYE_TO_HAND = range(2)
WEAK_COVERAGE, WEAK_TILT, SINGULAR = 1, 2, 4


class Transform(C.Structure):
    """Row-major rotation and translation in meters."""
    _fields_ = [("rotation", D*9), ("translation", D*3)]


class Pose(C.Structure):
    _fields_ = [("pose", Transform), ("reproj_err_px", D), ("pose_ambiguity", D),
                ("pose_cov", D*36)] + _fields(I, "covariance_valid matched_markers inliers iterations")


class Calibration(C.Structure):
    _fields_ = [("camera", Camera)] + _fields(D, "rms_px sigma_fx sigma_fy sigma_cx sigma_cy") + [
        ("sigma_dist", D*5)] + _fields(D, "min_tilt_deg max_tilt_deg tilt_span_deg tilt_std_deg") + _fields(
            I, "inliers iterations flags filled_cells") + [
                ("cell_counts", I*16), ("fov_coverage_mask", C.c_uint16)] + _fields(
                    D, "yaw_std_deg pitch_std_deg roll_std_deg")


class Stereo(C.Structure):
    _fields_ = [("camera1_to_camera2", Transform)] + _fields(
        D, "rms_px rms_left_px rms_right_px baseline_m sigma_baseline_m") + [
            ("pose_cov", D*36)] + _fields(I, "inliers iterations covariance_valid")


class HandEye(C.Structure):
    _fields_ = [("transform", Transform), ("rot_err_rad", D), ("trans_err_m", D),
                ("pose_cov", D*36)] + _fields(I, "iterations covariance_valid")


class ViewResult(C.Structure):
    _fields_ = [("pose", Transform), ("rms_px", D), ("inliers", I)]


class _View(C.Structure):
    _fields_ = [("points", C.POINTER(Point)), ("count", I)]


class _Marker(C.Structure):
    _fields_ = [("id", I), ("profile", I), ("side_m", D),
                ("marker_to_rig", Transform), ("view", _View)]


if list(map(C.sizeof, (Pose, Calibration, Stereo, HandEye, ViewResult))) != [416, 320, 440, 408, 112]:
    raise ImportError("incompatible geometry layout")

_geo_size = _fn("calibration_workspace_size", S, I)
_pose = _fn("estimate_pose", I, C.POINTER(Camera), _Workspace, _View, C.POINTER(PoseOptions), P)
_rig = _fn("localize_rig", I, C.POINTER(Camera), _Workspace, P, I, C.POINTER(PoseOptions), P)
_mono = _fn("calibrate", I, I, I, I, P, I, _Workspace, P, P)
_stereo = _fn("calibrate_stereo", I, C.POINTER(Camera), C.POINTER(Camera), P, P, I, _Workspace, P, P)
_hand = _fn("calibrate_hand_eye", I, I, P, P, I, _Workspace, P)


def _view_buf(points):
    n = len(points)
    if not 1 <= n <= 65536:
        raise ValueError("invalid point count")
    buf = (Point*n)(*points)
    return _View(buf, n), buf


def _require_camera(cam):
    if not isinstance(cam, Camera):
        raise TypeError("expected Camera instance")


def _require_options(options):
    if options is not None and not isinstance(options, PoseOptions):
        raise TypeError("expected PoseOptions or None")


class Geometry:
    """One reusable geometry workspace per thread, sized in views or markers."""
    def __init__(self, capacity=64):
        if isinstance(capacity, bool) or not isinstance(capacity, int) or not 1 <= capacity <= 1024:
            raise ValueError("invalid capacity")
        self._scratch = C.create_string_buffer(_geo_size(capacity))
        self._ws = _Workspace(C.addressof(self._scratch), len(self._scratch))
        self._capacity = capacity
        self._lock = threading.Lock()

    def _count(self, first, second=None):
        n = len(first)
        if not 1 <= n <= self._capacity or (second is not None and len(second) != n):
            raise ValueError("invalid or mismatched view count")
        return n

    def estimate_pose(self, camera, points, options=None):
        _require_camera(camera)
        _require_options(options)
        view, keepalive = _view_buf(points)
        result = Pose()
        with self._lock:
            _check(_pose(C.byref(camera), self._ws, view,
                         None if options is None else C.byref(options), C.byref(result)))
        del keepalive
        return result

    def localize_rig(self, camera, markers, options=None):
        """Use (id, profile, side_m, marker_to_rig, points) for each observation."""
        _require_camera(camera)
        _require_options(options)
        n = self._count(markers)
        data = (_Marker*n)()
        keepalive = []
        for i, (marker_id, profile, side, transform, points) in enumerate(markers):
            if not isinstance(transform, Transform):
                raise TypeError("expected Transform for marker_to_rig")
            max_id = 4095 if profile >= ARRAY16 else 3663
            if not (0 <= profile <= 3 and 0 <= marker_id <= max_id):
                raise ValueError("invalid marker")
            vw, buf = _view_buf(points)
            keepalive.append(buf)
            data[i] = _Marker(marker_id, profile, side, transform, vw)
        result = Pose()
        with self._lock:
            _check(_rig(C.byref(camera), self._ws, data, n,
                        None if options is None else C.byref(options), C.byref(result)))
        del keepalive
        return result

    def calibrate(self, model, width, height, views):
        """Return intrinsics with diagnostics and one result per input view."""
        if not (0 <= model <= 2 and 32 <= width <= 65536 and 32 <= height <= 65536):
            raise ValueError("invalid model or dimensions")
        n = self._count(views)
        keepalive = []
        vlist = []
        for pts in views:
            vw, buf = _view_buf(pts)
            keepalive.append(buf)
            vlist.append(vw)
        data = (_View*n)(*vlist)
        result, poses = Calibration(), (ViewResult*n)()
        with self._lock:
            _check(_mono(model, width, height, data, n, self._ws, C.byref(result), poses))
        del keepalive
        return result, poses

    def calibrate_stereo(self, left, right, views_left, views_right):
        """Return the left-to-right transform and board poses in the left camera."""
        _require_camera(left)
        _require_camera(right)
        n = self._count(views_left, views_right)
        keepalive = []
        alist, blist = [], []
        for pts_l, pts_r in zip(views_left, views_right):
            vw_l, buf_l = _view_buf(pts_l)
            vw_r, buf_r = _view_buf(pts_r)
            keepalive.extend((buf_l, buf_r))
            alist.append(vw_l)
            blist.append(vw_r)
        a, b = (_View*n)(*alist), (_View*n)(*blist)
        result, poses = Stereo(), (ViewResult*n)()
        with self._lock:
            _check(_stereo(C.byref(left), C.byref(right), a, b, n, self._ws, C.byref(result), poses))
        del keepalive
        return result, poses

    def calibrate_hand_eye(self, mode, gripper_to_base, board_to_camera):
        if mode not in (EYE_IN_HAND, EYE_TO_HAND):
            raise ValueError("invalid mode")
        n = self._count(gripper_to_base, board_to_camera)
        g, b = (Transform*n)(*gripper_to_base), (Transform*n)(*board_to_camera)
        result = HandEye()
        with self._lock:
            _check(_hand(mode, g, b, n, self._ws, C.byref(result)))
        return result


# Older ABI-1 shared libraries provide only the original profiles.
if hasattr(_lib, "caracal_xr_detect"):
    from .xr import (XR_ANCHOR, XR_PUBLIC, XR_SECRET,
                     XRPrint, XRConfig, XRDetection, XRDetector,
                     xr_encode_grid, xr_render, xr_render_svg)

if hasattr(_lib, "caracal_data_detect"):
    from .data import (DATA_16B, DATA_32B, DATA_64B,
                       DATA_PUBLIC, DATA_SECRET,
                       DATA_ULTRA_FAST, DATA_FAST, DATA_BALANCED, DATA_DEEP,
                       DataPrint, DataConfig, DataDetection, DataDetector,
                       data_encode_grid, data_render, data_render_svg)
