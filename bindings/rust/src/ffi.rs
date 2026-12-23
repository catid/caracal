#[repr(C)]
#[derive(Clone, Copy, Default)]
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
}
#[repr(C)]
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
}
#[repr(C)]
pub struct Workspace {
    pub data: *mut u8,
    pub bytes: usize,
}
extern "C" {
    pub fn caracal_abi_version() -> u32;
    pub fn caracal_workspace_size(w: i32, h: i32) -> usize;
    pub fn caracal_config_init(c: *mut Config);
    pub fn caracal_detection_init(d: *mut Detection);
    pub fn caracal_detect(
        c: *const Config,
        ws: Workspace,
        image: *const u8,
        w: i32,
        h: i32,
        stride: i32,
        out: *mut Detection,
        cap: i32,
        n: *mut i32,
    ) -> i32;
    #[cfg(test)]
    pub fn caracal_ink(p: i32, id: i32, width: f64, u: f64, v: f64) -> i32;
}
