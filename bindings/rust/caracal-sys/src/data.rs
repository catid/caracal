use super::xr::Pose;
use super::{Camera, PoseOptions, Workspace};
use std::ffi::c_char;
use std::mem::{offset_of, size_of, MaybeUninit};

pub const CARACAL_DATA_16B: u32 = 1;
pub const CARACAL_DATA_32B: u32 = 2;
pub const CARACAL_DATA_64B: u32 = 3;

pub const CARACAL_DATA_PUBLIC: u32 = 1;
pub const CARACAL_DATA_SECRET: u32 = 2;

pub const CARACAL_DATA_ULTRA_FAST: u32 = 0;
pub const CARACAL_DATA_FAST: u32 = 1;
pub const CARACAL_DATA_BALANCED: u32 = 2;
pub const CARACAL_DATA_DEEP: u32 = 3;

#[repr(C)]
#[derive(Clone)]
pub struct DataPrint {
    pub abi_version: u32,
    pub struct_size: u32,
    pub size: u32,
    pub tenant: u32,
    pub key_mode: u32,
    reserved: u32,
    pub key: [u8; 16],
    pub side_m: f64,
}

#[repr(C)]
#[derive(Clone)]
pub struct DataConfig {
    pub abi_version: u32,
    pub struct_size: u32,
    pub backend: u32,
    pub effort: u32,
    pub max_verify_calls: u32,
    reserved: u32,
    pub marker: DataPrint,
    pub camera: Camera,
    pub pose_options: PoseOptions,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct DataDetection {
    pub abi_version: u32,
    pub struct_size: u32,
    pub size: u32,
    pub tenant: u32,
    pub payload_bytes: u32,
    pub verify_calls: u32,
    pub mask_id: u32,
    reserved: u32,
    pub payload: [u8; 64],
    pub corners: [f64; 8],
    pub pose: Pose,
}

const _: () = {
    assert!(
        size_of::<DataPrint>() == 48
            && offset_of!(DataPrint, key) == 24
            && offset_of!(DataPrint, side_m) == 40
    );
    assert!(size_of::<DataConfig>() == 336 && offset_of!(DataConfig, marker) == 24);
    assert!(offset_of!(DataConfig, camera) == 72 && offset_of!(DataConfig, pose_options) == 168);
    assert!(size_of::<DataDetection>() == 576 && offset_of!(DataDetection, payload) == 32);
    assert!(offset_of!(DataDetection, corners) == 96 && offset_of!(DataDetection, pose) == 160);
};

extern "C" {
    pub fn caracal_data_print_init(p: *mut DataPrint);
    pub fn caracal_data_config_init(c: *mut DataConfig);
    pub fn caracal_data_detection_init(d: *mut DataDetection);
    pub fn caracal_data_workspace_size(w: i32, h: i32) -> usize;
    pub fn caracal_data_encode_grid(
        p: *const DataPrint,
        payload: *const u8,
        payload_bytes: usize,
        ink: *mut u8,
        ink_bytes: usize,
        cells: *mut i32,
    ) -> i32;
    pub fn caracal_data_render_gray(
        p: *const DataPrint,
        payload: *const u8,
        payload_bytes: usize,
        pixels: i32,
        gray: *mut u8,
        stride: i32,
        gray_bytes: usize,
    ) -> i32;
    pub fn caracal_data_render_svg(
        p: *const DataPrint,
        payload: *const u8,
        payload_bytes: usize,
        buf: *mut c_char,
        bytes: usize,
        required: *mut usize,
    ) -> i32;
    pub fn caracal_data_detect(
        c: *const DataConfig,
        workspace: Workspace,
        gray: *const u8,
        w: i32,
        h: i32,
        stride: i32,
        out: *mut DataDetection,
        count: *mut i32,
    ) -> i32;
}

impl Default for DataPrint {
    fn default() -> Self {
        unsafe {
            let mut p = MaybeUninit::uninit();
            caracal_data_print_init(p.as_mut_ptr());
            p.assume_init()
        }
    }
}

impl Default for DataConfig {
    fn default() -> Self {
        unsafe {
            let mut c = MaybeUninit::uninit();
            caracal_data_config_init(c.as_mut_ptr());
            c.assume_init()
        }
    }
}

impl Default for DataDetection {
    fn default() -> Self {
        unsafe {
            let mut d = MaybeUninit::uninit();
            caracal_data_detection_init(d.as_mut_ptr());
            d.assume_init()
        }
    }
}
