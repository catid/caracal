//! Reusable, exclusively borrowed reader for Caracal ABI 1.
mod ffi;
pub use ffi::{Camera, Config, Detection, Point, PoseOptions};
use std::mem::{size_of, MaybeUninit};
const _: () = assert!(size_of::<Config>() == 320 && size_of::<Detection>() == 4192);
#[derive(Debug, PartialEq)]
pub struct Error(pub i32);
pub struct Detector {
    pub config: Config,
    w: i32,
    h: i32,
    scratch: Vec<u8>,
}
impl Default for Detection {
    fn default() -> Self {
        // SAFETY: the C initializer writes the full fixed-layout output.
        unsafe {
            let mut d = MaybeUninit::uninit();
            ffi::caracal_detection_init(d.as_mut_ptr());
            d.assume_init()
        }
    }
}
impl Detector {
    pub fn new(w: i32, h: i32, profile: u32) -> Result<Self, Error> {
        // SAFETY: the ABI and fixed layouts are checked before initialization.
        unsafe {
            if ffi::caracal_abi_version() != 1 {
                return Err(Error(2));
            }
            let bytes = ffi::caracal_workspace_size(w, h);
            if bytes == 0 || profile > 4 {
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
