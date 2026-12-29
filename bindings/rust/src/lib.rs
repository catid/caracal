//! Reusable, exclusively borrowed reader for Caracal ABI 1 (CARACAL_1.0).
pub mod data;
pub mod xr;
pub use purrfec_caracal_sys as sys;
use purrfec_caracal_sys as ffi;
pub use ffi::{Camera, Config, Detection, Point, PoseOptions};
use std::mem::{size_of, MaybeUninit};
const _: () = assert!(size_of::<Config>() == 320 && size_of::<Detection>() == 4192);
#[repr(i32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Ok = 0,
    InvalidArgument = 1,
    AbiMismatch = 2,
    BufferTooSmall = 3,
    UnsupportedBackend = 4,
    Degenerate = 5,
    NoConvergence = 6,
}

#[repr(u32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Profile {
    Far = 0,
    Grid = 1,
    Array16 = 2,
    Sc2 = 3,
}

#[repr(u32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Backend {
    Auto = 0,
    Scalar = 1,
    Avx2 = 2,
    Avx512Bw = 3,
    Neon = 4,
    WasmSimd128 = 5,
}

#[repr(u32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Model {
    Pinhole = 0,
    BrownConrady = 1,
    KannalaBrandt = 2,
}

pub mod flags {
    pub const NONE: u32 = 0;
    pub const ALLOW_MIRRORED: u32 = 1;
    pub const ALLOW_INVERTED: u32 = 2;
    pub const POSE: u32 = 4;
    pub const REFINE: u32 = 8;
    pub const UNDISTORT: u32 = 16;
    pub const FAST: u32 = 32;
    pub const MOTION_BLUR: u32 = 64;
    pub const DEFAULT: u32 = POSE | REFINE | UNDISTORT;
}

pub fn status_string(status: i32) -> &'static str {
    unsafe {
        let p = ffi::caracal_status_string(status);
        std::ffi::CStr::from_ptr(p).to_str().unwrap_or("unknown status")
    }
}

pub fn backend_name(backend: i32) -> &'static str {
    unsafe {
        let p = ffi::caracal_backend_name(backend);
        std::ffi::CStr::from_ptr(p).to_str().unwrap_or("unknown")
    }
}

pub fn available_backends() -> u32 {
    unsafe { ffi::caracal_available_backends() }
}

pub fn active_backend(requested: Backend) -> i32 {
    unsafe { ffi::caracal_active_backend(requested as i32) }
}

pub fn backend_available(backend: Backend) -> bool {
    unsafe { ffi::caracal_available(backend as i32) != 0 }
}

#[derive(Debug, PartialEq)]
pub struct Error(pub i32);
pub struct Detector {
    pub config: Config,
    w: i32,
    h: i32,
    scratch: Vec<u8>,
}
impl Detector {
    pub fn new(w: i32, h: i32, profile: u32) -> Result<Self, Error> {
        // SAFETY: the ABI and fixed layouts are checked before initialization.
        unsafe {
            if ffi::caracal_abi_version() != 1 {
                return Err(Error(2));
            }
            let bytes = ffi::caracal_workspace_size(w, h);
            if bytes == 0 || profile > 3 {
                return Err(Error(1));
            }
            let mut c = MaybeUninit::uninit();
            ffi::caracal_config_init(c.as_mut_ptr());
            let mut config = c.assume_init();
            config.profile = profile;
            Ok(Self {
                w,
                h,
                config,
                scratch: vec![0; bytes],
            })
        }
    }
    pub fn points(
        &mut self,
        gray: &[u8],
        stride: i32,
        hit: &Detection,
        out: &mut [Point],
    ) -> Result<usize, Error> {
        if stride < self.w
            || i64::from(self.h - 1) * i64::from(stride) + i64::from(self.w) > gray.len() as i64
            || out.is_empty()
            || out.len() > i32::MAX as usize
        {
            return Err(Error(1));
        }
        let mut n = 0;
        let ws = ffi::Workspace {
            data: self.scratch.as_mut_ptr(),
            bytes: self.scratch.len(),
        };
        // SAFETY: the frame extent and array capacity are checked above.
        let rc = unsafe {
            ffi::caracal_extract_points(
                &self.config,
                ws,
                gray.as_ptr(),
                self.w,
                self.h,
                stride,
                hit,
                out.as_mut_ptr(),
                out.len() as i32,
                &mut n,
            )
        };
        if rc == 0 {
            Ok(n as usize)
        } else {
            Err(Error(rc))
        }
    }
    pub fn detect(
        &mut self,
        gray: &[u8],
        stride: i32,
        out: &mut [Detection],
    ) -> Result<usize, Error> {
        if stride < self.w
            || i64::from(self.h - 1) * i64::from(stride) + i64::from(self.w) > gray.len() as i64
            || out.is_empty()
            || out.len() > 65536
        {
            return Err(Error(1));
        }
        for slot in out.iter_mut() {
            unsafe {
                ffi::caracal_detection_init(slot as *mut Detection);
            }
        }
        let mut n = 0;
        let ws = ffi::Workspace {
            data: self.scratch.as_mut_ptr(),
            bytes: self.scratch.len(),
        };
        // SAFETY: slices cover all rows and output slots. Exclusive borrows
        // prevent concurrent use of the scratch buffer. C retains no pointers.
        let rc = unsafe {
            ffi::caracal_detect(
                &self.config,
                ws,
                gray.as_ptr(),
                self.w,
                self.h,
                stride,
                out.as_mut_ptr(),
                out.len() as i32,
                &mut n,
            )
        };
        if rc == 0 {
            Ok(n as usize)
        } else {
            Err(Error(rc))
        }
    }
    pub fn detect_all(
        &mut self,
        gray: &[u8],
        stride: i32,
        max_detections: Option<usize>,
    ) -> Result<Vec<Detection>, Error> {
        let cap = max_detections.unwrap_or(64);
        if cap == 0 || cap > 65536 {
            return Err(Error(1));
        }
        let mut out: Vec<Detection> = std::iter::repeat_with(Detection::default).take(cap).collect();
        let n = self.detect(gray, stride, &mut out)?;
        out.truncate(n);
        Ok(out)
    }
}
#[test]
fn roundtrip() {
    let mut reader = Detector::new(240, 240, 0).unwrap();
    reader.config.camera.fx = 500.;
    reader.config.camera.fy = 500.;
    reader.config.camera.cx = 119.5;
    reader.config.camera.cy = 119.5;
    let mut d = [Detection::default()];
    assert_eq!(reader.detect(&[], 240, &mut d), Err(Error(1)));
    let img: Vec<_> = (0..57600)
        .map(|i| {
            match unsafe {
                ffi::caracal_ink(
                    0,
                    42,
                    0.,
                    ((i % 240) as f64 - 119.5) / 180.,
                    ((i / 240) as f64 - 119.5) / 180.,
                )
            } {
                0 => 12,
                1 => 235,
                _ => 128,
            }
        })
        .collect();
    assert_eq!(reader.detect(&img, 240, &mut d), Ok(1));
    assert_eq!(d[0].id, 42);
    assert_eq!(d[0].covariance_valid, 1);
    let mut points = [Point::default(); 4];
    assert_eq!(reader.points(&img, 240, &d[0], &mut points), Ok(4));
    assert_eq!(reader.points(&[], 240, &d[0], &mut points), Err(Error(1)));
}

#[test]
fn detect_all_multiple() {
    let (w, h) = (480usize, 240usize);
    let mut img = vec![128u8; w * h];
    for (id, cx) in [(42, 119.5f64), (195, 359.5f64)] {
        for y in 0..h {
            for x in (cx as usize - 105)..(cx as usize + 105) {
                let u = (x as f64 - cx) / 170.0;
                let v = (y as f64 - 119.5) / 170.0;
                img[y * w + x] = match unsafe { ffi::caracal_ink(0, id, 0.0, u, v) } {
                    0 => 12,
                    1 => 235,
                    _ => 128,
                };
            }
        }
    }
    let mut reader = Detector::new(w as i32, h as i32, 0).unwrap();
    reader.config.camera.fx = 500.0;
    reader.config.camera.fy = 500.0;
    reader.config.camera.cx = 239.5;
    reader.config.camera.cy = 119.5;
    assert_eq!(reader.config.detect_flags, flags::DEFAULT);
    let mut stack_slots = [Detection::default(); 8];
    assert_eq!(reader.detect(&img, w as i32, &mut stack_slots).unwrap(), 2);
    let hits = reader.detect_all(&img, w as i32, None).unwrap();
    let mut ids: Vec<i32> = hits.iter().map(|d| d.id).collect();
    ids.sort();
    assert_eq!(ids, vec![42, 195]);
}

#[test]
fn enum_and_status_parity_with_c_header() {
    let hdr_path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../include/caracal/caracal.h");
    if hdr_path.is_file() {
    let hdr = std::fs::read_to_string(&hdr_path).unwrap();
    let parse_enum = |type_name: &str| -> Vec<(String, i32)> {
        let marker = format!("}} {type_name};");
        let end = hdr.find(&marker).unwrap_or_else(|| panic!("missing {type_name}"));
        let start = hdr[..end].rfind('{').unwrap() + 1;
        let raw_body = &hdr[start..end];
        let mut clean = String::with_capacity(raw_body.len());
        let mut rest = raw_body;
        while let Some(cs) = rest.find("/*") {
            clean.push_str(&rest[..cs]);
            let after = &rest[cs + 2..];
            let ce = after.find("*/").expect("unclosed comment in caracal.h");
            rest = &after[ce + 2..];
        }
        clean.push_str(rest);
        let mut out = Vec::new();
        let mut next_val = 0i32;
        for raw in clean.split(',') {
            let tok = raw.trim();
            if tok.is_empty() {
                continue;
            }
            if let Some((k, v)) = tok.split_once('=') {
                next_val = v.trim().parse().unwrap();
                out.push((k.trim().to_string(), next_val));
            } else {
                out.push((tok.to_string(), next_val));
            }
            next_val += 1;
        }
        out
    };
    assert_eq!(
        parse_enum("caracal_status_t"),
        vec![
            ("CARACAL_OK".into(), Status::Ok as i32),
            ("CARACAL_INVALID_ARGUMENT".into(), Status::InvalidArgument as i32),
            ("CARACAL_ABI_MISMATCH".into(), Status::AbiMismatch as i32),
            ("CARACAL_BUFFER_TOO_SMALL".into(), Status::BufferTooSmall as i32),
            ("CARACAL_UNSUPPORTED_BACKEND".into(), Status::UnsupportedBackend as i32),
            ("CARACAL_DEGENERATE".into(), Status::Degenerate as i32),
            ("CARACAL_NO_CONVERGENCE".into(), Status::NoConvergence as i32),
        ]
    );
    assert_eq!(
        parse_enum("caracal_backend_t"),
        vec![
            ("CARACAL_AUTO".into(), Backend::Auto as i32),
            ("CARACAL_SCALAR".into(), Backend::Scalar as i32),
            ("CARACAL_AVX2".into(), Backend::Avx2 as i32),
            ("CARACAL_AVX512BW".into(), Backend::Avx512Bw as i32),
            ("CARACAL_NEON".into(), Backend::Neon as i32),
            ("CARACAL_WASM_SIMD128".into(), Backend::WasmSimd128 as i32),
        ]
    );
    assert_eq!(
        parse_enum("caracal_profile_t"),
        vec![
            ("CARACAL_FAR".into(), Profile::Far as i32),
            ("CARACAL_GRID".into(), Profile::Grid as i32),
            ("CARACAL_ARRAY16".into(), Profile::Array16 as i32),
            ("CARACAL_SC2".into(), Profile::Sc2 as i32),
        ]
    );
    assert_eq!(
        parse_enum("caracal_model_t"),
        vec![
            ("CARACAL_PINHOLE".into(), Model::Pinhole as i32),
            ("CARACAL_BROWN_CONRADY".into(), Model::BrownConrady as i32),
            ("CARACAL_KANNALA_BRANDT".into(), Model::KannalaBrandt as i32),
        ]
    );
    assert_eq!(
        parse_enum("caracal_detect_flags_t"),
        vec![
            ("CARACAL_FLAG_NONE".into(), flags::NONE as i32),
            ("CARACAL_FLAG_ALLOW_MIRRORED".into(), flags::ALLOW_MIRRORED as i32),
            ("CARACAL_FLAG_ALLOW_INVERTED".into(), flags::ALLOW_INVERTED as i32),
            ("CARACAL_FLAG_POSE".into(), flags::POSE as i32),
            ("CARACAL_FLAG_REFINE".into(), flags::REFINE as i32),
            ("CARACAL_FLAG_UNDISTORT".into(), flags::UNDISTORT as i32),
            ("CARACAL_FLAG_FAST".into(), flags::FAST as i32),
            ("CARACAL_FLAG_MOTION_BLUR".into(), flags::MOTION_BLUR as i32),
        ]
    );
    assert_eq!(
        parse_enum("caracal_xr_profile_t"),
        vec![("CARACAL_XR_ANCHOR".into(), xr::Profile::Anchor as i32)]
    );
    assert_eq!(
        parse_enum("caracal_xr_key_mode_t"),
        vec![
            ("CARACAL_XR_PUBLIC".into(), xr::KeyMode::Public as i32),
            ("CARACAL_XR_SECRET".into(), xr::KeyMode::Secret as i32),
        ]
    );
    assert_eq!(
        parse_enum("caracal_data_size_t"),
        vec![
            ("CARACAL_DATA_16B".into(), data::Size::Data16B as i32),
            ("CARACAL_DATA_32B".into(), data::Size::Data32B as i32),
            ("CARACAL_DATA_64B".into(), data::Size::Data64B as i32),
        ]
    );
    assert_eq!(
        parse_enum("caracal_data_key_mode_t"),
        vec![
            ("CARACAL_DATA_PUBLIC".into(), data::KeyMode::Public as i32),
            ("CARACAL_DATA_SECRET".into(), data::KeyMode::Secret as i32),
        ]
    );
    assert_eq!(
        parse_enum("caracal_data_effort_t"),
        vec![
            ("CARACAL_DATA_ULTRA_FAST".into(), data::Effort::UltraFast as i32),
            ("CARACAL_DATA_FAST".into(), data::Effort::Fast as i32),
            ("CARACAL_DATA_BALANCED".into(), data::Effort::Balanced as i32),
            ("CARACAL_DATA_DEEP".into(), data::Effort::Deep as i32),
        ]
    );
    }
    for s in 0..=6 {
        assert_ne!(status_string(s), "unknown status");
    }
    assert_eq!(status_string(99), "unknown status");
    for b in 0..=5 {
        assert_ne!(backend_name(b), "unknown");
    }
    assert_eq!(backend_name(99), "unknown");
    assert!(backend_available(Backend::Scalar));
    assert!(!backend_available(Backend::WasmSimd128));
    assert_ne!(available_backends() & (1u32 << (Backend::Scalar as u32)), 0);
    assert!(active_backend(Backend::Auto) >= Backend::Scalar as i32);
}
