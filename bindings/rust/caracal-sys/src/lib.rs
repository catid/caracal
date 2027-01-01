//! Low-level bindings for Caracal C ABI 1 (CARACAL_1.0).
mod data;
mod xr;
pub use data::*;
pub use xr::*;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Camera {
    pub abi_version: u32,
    pub struct_size: u32,
    pub model: u32,
    reserved: u32,
    pub fx: f64,
    pub fy: f64,
    pub cx: f64,
    pub cy: f64,
    pub k1: f64,
    pub k2: f64,
    pub k3: f64,
    pub k4: f64,
    pub p1: f64,
    pub p2: f64,
}
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct PoseOptions {
    pub has_seed_pose: i32,
    pub image_height: i32,
    pub seed_rotation: [f64; 9],
    pub seed_translation: [f64; 3],
    pub readout_time_s: f64,
    pub ang_vel_rad_s: [f64; 3],
    pub lin_vel_m_s: [f64; 3],
    pub sigma_px: f64,
}
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct Point {
    pub obj_x: f64,
    pub obj_y: f64,
    pub img_x: f64,
    pub img_y: f64,
}
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Config {
    pub abi_version: u32,
    pub struct_size: u32,
    pub profile: u32,
    pub backend: u32,
    pub detect_flags: u32,
    reserved: u32,
    pub side_m: f64,
    pub erasure_mask: u64,
    pub camera: Camera,
    pub pose_options: PoseOptions,
    pub offset_x_px: f64,
    pub offset_y_px: f64,
}
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Detection {
    abi_version: u32,
    struct_size: u32,
    pub id: i32,
    pub pose_valid: i32,
    pub mirrored: i32,
    pub inverted: i32,
    pub tier: i32,
    pub mesh_count: i32,
    pub corners: [f64; 8],
    pub rotation: [f64; 9],
    pub translation: [f64; 3],
    pub reproj_err_px: f64,
    pub confidence: f64,
    pub vtc_bits: f64,
    pub margin: f64,
    pub mesh_xy: [f64; 450],
    pub pose_ambiguity: f64,
    pub pose_cov: [f64; 36],
    pub covariance_valid: i32,
    pub profile: i32,
    pub board_h: [f64; 8],
    pub track_id: u32,
    pub age_frames: u32,
}
#[repr(C)]
pub struct Workspace {
    pub data: *mut u8,
    pub bytes: usize,
}
extern "C" {
    pub fn caracal_abi_version() -> u32;
    pub fn caracal_status_string(status: i32) -> *const std::ffi::c_char;
    pub fn caracal_backend_name(backend: i32) -> *const std::ffi::c_char;
    pub fn caracal_available_backends() -> u32;
    pub fn caracal_active_backend(requested: i32) -> i32;
    pub fn caracal_available(backend: i32) -> i32;

    pub fn caracal_workspace_size(w: i32, h: i32) -> usize;
    pub fn caracal_camera_init(c: *mut Camera);
    pub fn caracal_config_init(c: *mut Config);
    pub fn caracal_detection_init(d: *mut Detection);
    pub fn caracal_extract_points(
        c: *const Config,
        ws: Workspace,
        image: *const crate::Image,
        d: *const Detection,
        points: *mut Point,
        cap: i32,
        count: *mut i32,
    ) -> i32;
    pub fn caracal_detect(
        c: *const Config,
        ws: Workspace,
        image: *const crate::Image,
        out: *mut Detection,
        cap: i32,
        n: *mut i32,
    ) -> i32;
    pub fn caracal_ink(p: i32, id: i32, width: f64, u: f64, v: f64) -> i32;
}

impl Default for Camera {
    fn default() -> Self {
        unsafe {
            let mut c = std::mem::MaybeUninit::uninit();
            caracal_camera_init(c.as_mut_ptr());
            c.assume_init()
        }
    }
}

impl Default for Config {
    fn default() -> Self {
        unsafe {
            let mut c = std::mem::MaybeUninit::uninit();
            caracal_config_init(c.as_mut_ptr());
            c.assume_init()
        }
    }
}

impl Default for Detection {
    fn default() -> Self {
        // SAFETY: the C initializer writes the full fixed-layout output.
        unsafe {
            let mut d = std::mem::MaybeUninit::uninit();
            caracal_detection_init(d.as_mut_ptr());
            d.assume_init()
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Image {
    pub format: u32,
    pub width: i32,
    pub height: i32,
    pub reserved: u32,
    pub data: *const u8,
    pub stride_bytes: usize,
    pub uv_data: *const u8,
    pub uv_stride_bytes: usize,
    pub v_data: *const u8,
    pub v_stride_bytes: usize,
}
impl Image {
    pub fn gray(pixels: &[u8], width: i32, height: i32, stride: i32) -> Self {
        Self {
            format: 0, width, height, reserved: 0, data: pixels.as_ptr(),
            stride_bytes: stride as usize, uv_data: core::ptr::null(), uv_stride_bytes: 0,
            v_data: core::ptr::null(), v_stride_bytes: 0,
        }
    }
}
