use super::{Camera, Point, PoseOptions, Workspace};
use std::ffi::c_char;
use std::mem::{offset_of, size_of, MaybeUninit};

pub const CARACAL_XR_ANCHOR: u32 = 1;
pub const CARACAL_XR_TAG32: u32 = 2;
pub const CARACAL_XR_UUID128: u32 = 3;
pub const CARACAL_XR_PUBLIC: u32 = 1;
pub const CARACAL_XR_SECRET: u32 = 2;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Transform {
    pub rotation: [f64; 9],
    pub translation: [f64; 3],
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Pose {
    pub pose: Transform,
    pub reproj_err_px: f64,
    pub pose_ambiguity: f64,
    pub pose_cov: [f64; 36],
    pub covariance_valid: i32,
    pub matched_markers: i32,
    pub inliers: i32,
    pub iterations: i32,
}

#[repr(C)]
#[derive(Clone)]
pub struct XrPrint {
    pub abi_version: u32,
    pub struct_size: u32,
    pub print: u32,
    pub tenant: u32,
    pub key_mode: u32,
    reserved: u32,
    pub key: [u8; 16],
    pub side_m: f64,
}

#[repr(C)]
#[derive(Clone)]
pub struct XrConfig {
    pub abi_version: u32,
    pub struct_size: u32,
    pub backend: u32,
    reserved: u32,
    pub marker: XrPrint,
    pub camera: Camera,
    pub pose_options: PoseOptions,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct XrDetection {
    pub abi_version: u32,
    pub struct_size: u32,
    pub print: u32,
    pub tenant: u32,
    pub payload_bits: u32,
    pub extrapolated_mask: u32,
    pub point_count: u32,
    pub tests: u32,
    pub payload: [u8; 16],
    pub visible: [u8; 30],
    reserved: [u8; 2],
    pub corners: [f64; 8],
    pub pose: Pose,
    pub points: [Point; 64],
    pub visible_cells: u32,
    pub hard_errors: u32,
}

const _: () = {
    assert!(
        size_of::<XrPrint>() == 48
            && offset_of!(XrPrint, key) == 24
            && offset_of!(XrPrint, side_m) == 40
    );
    assert!(size_of::<XrConfig>() == 328 && offset_of!(XrConfig, marker) == 16);
    assert!(offset_of!(XrConfig, camera) == 64 && offset_of!(XrConfig, pose_options) == 160);
    assert!(size_of::<XrDetection>() == 2616 && offset_of!(XrDetection, payload) == 32);
    assert!(offset_of!(XrDetection, visible) == 48 && offset_of!(XrDetection, corners) == 80);
    assert!(offset_of!(XrDetection, pose) == 144 && offset_of!(XrDetection, points) == 560);
    assert!(offset_of!(XrDetection, visible_cells) == 2608);
};

extern "C" {
    pub fn caracal_xr_print_init(p: *mut XrPrint);
    pub fn caracal_xr_config_init(c: *mut XrConfig);
    pub fn caracal_xr_detection_init(d: *mut XrDetection);
    pub fn caracal_xr_workspace_size(w: i32, h: i32) -> usize;
    pub fn caracal_xr_encode_grid(
        p: *const XrPrint,
        payload: *const u8,
        ink: *mut u8,
        bytes: usize,
        cells: *mut i32,
    ) -> i32;
    pub fn caracal_xr_render_gray(
        p: *const XrPrint,
        payload: *const u8,
        pixels: i32,
        gray: *mut u8,
        stride: i32,
        bytes: usize,
    ) -> i32;
    pub fn caracal_xr_render_svg(
        p: *const XrPrint,
        payload: *const u8,
        buf: *mut c_char,
        bytes: usize,
        required: *mut usize,
    ) -> i32;
    pub fn caracal_xr_detect(
        c: *const XrConfig,
        workspace: Workspace,
        gray: *const u8,
        w: i32,
        h: i32,
        stride: i32,
        d: *mut XrDetection,
        count: *mut i32,
    ) -> i32;
}

impl Default for XrPrint {
    fn default() -> Self {
        // SAFETY: the initializer writes every field of the fixed layout.
        unsafe {
            let mut p = MaybeUninit::uninit();
            caracal_xr_print_init(p.as_mut_ptr());
            p.assume_init()
        }
    }
}
impl Default for XrConfig {
    fn default() -> Self {
        // SAFETY: the initializer also initializes the embedded structures.
        unsafe {
            let mut c = MaybeUninit::uninit();
            caracal_xr_config_init(c.as_mut_ptr());
            c.assume_init()
        }
    }
}
impl Default for XrDetection {
    fn default() -> Self {
        // SAFETY: the C initializer writes the header and clears the body.
        unsafe {
            let mut d = MaybeUninit::uninit();
            caracal_xr_detection_init(d.as_mut_ptr());
            d.assume_init()
        }
    }
}
