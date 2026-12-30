//! Printable optical data tags (16 / 32 / 64 B) with Bobcat 1.0 FEC and 40-bit SipHash-2-4.
use super::{ffi, Error, Status};
pub use ffi::{DataConfig as Config, DataDetection as Detection, DataPrint as Print};

#[repr(u32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Size {
    Data16B = ffi::CARACAL_DATA_16B,
    Data32B = ffi::CARACAL_DATA_32B,
    Data64B = ffi::CARACAL_DATA_64B,
}

impl Size {
    pub const fn payload_bytes(self) -> usize {
        match self {
            Self::Data16B => 16,
            Self::Data32B => 32,
            Self::Data64B => 64,
        }
    }
}

#[repr(u32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KeyMode {
    Public = ffi::CARACAL_DATA_PUBLIC,
    Secret = ffi::CARACAL_DATA_SECRET,
}

#[repr(u32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Effort {
    UltraFast = ffi::CARACAL_DATA_ULTRA_FAST,
    Fast = ffi::CARACAL_DATA_FAST,
    Balanced = ffi::CARACAL_DATA_BALANCED,
    Deep = ffi::CARACAL_DATA_DEEP,
}

fn check(rc: i32) -> Result<(), Error> {
    if rc == 0 {
        Ok(())
    } else {
        Err(Error(rc))
    }
}

/// Return a public data-tag print. For a private tenant set both `key_mode` and `key`.
/// `side_m` measures the outer-frame square in meters, excluding the 2-cell quiet zone.
pub fn marker(size: Size, side_m: f64) -> Print {
    let mut m = Print::default();
    m.size = size as u32;
    m.side_m = side_m;
    m
}

/// Return the padded side in cells (26, 32, or 40) and row-major ink bytes.
pub fn encode_grid(m: &Print, payload: &[u8]) -> Result<(usize, Vec<u8>), Error> {
    if payload.is_empty() {
        return Err(Error(Status::InvalidArgument as i32));
    }
    let mut ink = vec![0u8; 1600];
    let mut side = 0;
    check(unsafe {
        ffi::caracal_data_encode_grid(
            m,
            payload.as_ptr(),
            payload.len(),
            ink.as_mut_ptr(),
            ink.len(),
            &mut side,
        )
    })?;
    ink.truncate((side * side) as usize);
    Ok((side as usize, ink))
}

/// Return a tightly packed grayscale square at an integral cell pitch (>= 8 px/cell).
pub fn render(m: &Print, payload: &[u8], pixels: i32) -> Result<Vec<u8>, Error> {
    if payload.is_empty() || !(1..=16384).contains(&pixels) {
        return Err(Error(Status::InvalidArgument as i32));
    }
    let mut gray = vec![0u8; (pixels * pixels) as usize];
    check(unsafe {
        ffi::caracal_data_render_gray(
            m,
            payload.as_ptr(),
            payload.len(),
            pixels,
            gray.as_mut_ptr(),
            pixels,
            gray.len(),
        )
    })?;
    Ok(gray)
}

pub fn render_svg(m: &Print, payload: &[u8]) -> Result<String, Error> {
    if payload.is_empty() {
        return Err(Error(Status::InvalidArgument as i32));
    }
    let mut size = 0;
    check(unsafe {
        ffi::caracal_data_render_svg(
            m,
            payload.as_ptr(),
            payload.len(),
            std::ptr::null_mut(),
            0,
            &mut size,
        )
    })?;
    let mut svg = vec![0u8; size];
    check(unsafe {
        ffi::caracal_data_render_svg(
            m,
            payload.as_ptr(),
            payload.len(),
            svg.as_mut_ptr().cast(),
            svg.len(),
            &mut size,
        )
    })?;
    svg.pop();
    String::from_utf8(svg).map_err(|_| Error(Status::AbiMismatch as i32))
}

/// Set `config.camera` before detection. The workspace is reused across frames.
pub struct Detector {
    pub config: Config,
    w: i32,
    h: i32,
    scratch: Vec<u8>,
}

impl Detector {
    pub fn new(w: i32, h: i32, marker: Print) -> Result<Self, Error> {
        if unsafe { ffi::caracal_abi_version() } != 1 {
            return Err(Error(Status::AbiMismatch as i32));
        }
        let size = unsafe { ffi::caracal_data_workspace_size(w, h) };
        if size == 0 {
            return Err(Error(Status::InvalidArgument as i32));
        }
        let mut config = Config::default();
        config.marker = marker;
        Ok(Self {
            config,
            w,
            h,
            scratch: vec![0; size],
        })
    }

    pub fn detect(&mut self, gray: &[u8], stride: i32) -> Result<Option<Detection>, Error> {
        if stride < self.w
            || i64::from(self.h - 1) * i64::from(stride) + i64::from(self.w) > gray.len() as i64
        {
            return Err(Error(Status::InvalidArgument as i32));
        }
        let ws = ffi::Workspace {
            data: self.scratch.as_mut_ptr(),
            bytes: self.scratch.len(),
        };
        let mut hit = Detection::default();
        let mut n = 0;
        check(unsafe {
            ffi::caracal_data_detect(
                &self.config,
                ws,
                gray.as_ptr(),
                self.w,
                self.h,
                stride,
                &mut hit,
                &mut n,
            )
        })?;
        Ok((n == 1).then_some(hit))
    }
}

/// Extract the active payload slice (`16`, `32`, or `64` bytes) from a verified detection.
pub fn payload_slice(hit: &Detection) -> &[u8] {
    let n = (hit.payload_bytes as usize).min(hit.payload.len());
    &hit.payload[..n]
}

#[test]
fn roundtrip() {
    for (sz, padded_side) in [(Size::Data16B, 26), (Size::Data32B, 32), (Size::Data64B, 40)] {
        let w = padded_side * 12;
        let pay_len = sz.payload_bytes();
        let payload: Vec<u8> = (0..pay_len)
            .map(|i| (0x80u8.wrapping_add((i * 29) as u8)).wrapping_add(pay_len as u8))
            .collect();

        for key_mode in [KeyMode::Public, KeyMode::Secret] {
            let mut m = marker(sz, 0.12);
            m.tenant = 0x13572468;
            m.key_mode = key_mode as u32;
            if key_mode == KeyMode::Secret {
                assert!(encode_grid(&m, &payload).is_err());
                m.key = std::array::from_fn(|i| 0x21u8.wrapping_add((13 * i) as u8));
            }
            let (n, grid) = encode_grid(&m, &payload).unwrap();
            assert_eq!((n, grid.len()), (padded_side as usize, n * n));
            assert!(render_svg(&m, &payload).unwrap().contains("</svg>"));
            assert!(render(&m, &payload, w - 1).is_err());
            assert!(encode_grid(&m, &payload[..pay_len - 1]).is_err());

            let image = render(&m, &payload, w).unwrap();
            let mut d = Detector::new(w, w, m).unwrap();
            let c = &mut d.config.camera;
            c.fx = 900.0;
            c.fy = 900.0;
            c.cx = (w - 1) as f64 * 0.5;
            c.cy = c.cx;
            assert!(d.detect(&image[1..], w).is_err());

            for eff in [Effort::UltraFast, Effort::Fast, Effort::Balanced, Effort::Deep] {
                d.config.effort = eff as u32;
                let hit = d.detect(&image, w).unwrap().unwrap();
                assert_eq!(payload_slice(&hit), payload.as_slice());
                assert_eq!(hit.tenant, 0x13572468);
                assert_eq!(hit.payload_bytes as usize, pay_len);
                assert_eq!(hit.pose.covariance_valid, 1);
                assert!(hit.pose.inliers >= 4);
            }

            d.config.marker.tenant ^= 1;
            assert!(d.detect(&image, w).unwrap().is_none());
        }
    }
}
