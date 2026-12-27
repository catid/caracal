//! Monochrome XR markers. Payloads are little-endian zero-padded IDs or
//! 16 UUID octets in their supplied order.
use super::{ffi, Error, Status};
pub use ffi::{XrConfig as Config, XrDetection as Detection, XrPrint as Print};

#[repr(u32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Profile {
    Anchor = ffi::CARACAL_XR_ANCHOR,
    Tag32 = ffi::CARACAL_XR_TAG32,
    Uuid128 = ffi::CARACAL_XR_UUID128,
}

#[repr(u32)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KeyMode {
    Public = ffi::CARACAL_XR_PUBLIC,
    Secret = ffi::CARACAL_XR_SECRET,
}

fn check(rc: i32) -> Result<(), Error> {
    if rc == 0 {
        Ok(())
    } else {
        Err(Error(rc))
    }
}

/// Return a public print. For a private tenant set both key_mode and key.
/// The side includes any frame and excludes the quiet zone.
pub fn marker(profile: Profile, side_m: f64) -> Print {
    let mut m = Print::default();
    m.print = profile as u32;
    m.side_m = side_m;
    m
}

/// Return the padded side in cells and row-major ink bytes.
pub fn encode_grid(m: &Print, id: &[u8; 16]) -> Result<(usize, Vec<u8>), Error> {
    let mut ink = vec![0u8; 400];
    let mut side = 0;
    // SAFETY: id is fixed size, ink has room for the largest grid.
    check(unsafe {
        ffi::caracal_xr_encode_grid(m, id.as_ptr(), ink.as_mut_ptr(), ink.len(), &mut side)
    })?;
    ink.truncate((side * side) as usize);
    Ok((side as usize, ink))
}

/// Return a tightly packed grayscale square with integral cell pitch.
pub fn render(m: &Print, id: &[u8; 16], pixels: i32) -> Result<Vec<u8>, Error> {
    if !(1..=16384).contains(&pixels) {
        return Err(Error(Status::InvalidArgument as i32));
    }
    let mut gray = vec![0u8; (pixels * pixels) as usize];
    // SAFETY: the dimension bound keeps the product in range on all targets.
    check(unsafe {
        ffi::caracal_xr_render_gray(
            m,
            id.as_ptr(),
            pixels,
            gray.as_mut_ptr(),
            pixels,
            gray.len(),
        )
    })?;
    Ok(gray)
}

pub fn render_svg(m: &Print, id: &[u8; 16]) -> Result<String, Error> {
    let mut size = 0;
    // SAFETY: a null buffer and zero capacity query the size including NUL.
    check(unsafe {
        ffi::caracal_xr_render_svg(m, id.as_ptr(), std::ptr::null_mut(), 0, &mut size)
    })?;
    let mut svg = vec![0u8; size];
    // SAFETY: the allocation is as large as the capacity passed to C.
    check(unsafe {
        ffi::caracal_xr_render_svg(
            m,
            id.as_ptr(),
            svg.as_mut_ptr().cast(),
            svg.len(),
            &mut size,
        )
    })?;
    svg.pop();
    String::from_utf8(svg).map_err(|_| Error(Status::AbiMismatch as i32))
}

/// Set config.camera before detection. The workspace is reused across frames.
pub struct Detector {
    pub config: Config,
    w: i32,
    h: i32,
    scratch: Vec<u8>,
}

impl Detector {
    pub fn new(w: i32, h: i32, marker: Print) -> Result<Self, Error> {
        // SAFETY: these two queries take no pointers.
        if unsafe { ffi::caracal_abi_version() } != 1 {
            return Err(Error(Status::AbiMismatch as i32));
        }
        let size = unsafe { ffi::caracal_xr_workspace_size(w, h) };
        if size == 0 {
            return Err(Error(Status::InvalidArgument as i32));
        }
        let mut config = Config::default();
        config.marker = marker;
        Ok(Self {
            w,
            h,
            config,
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
        // SAFETY: the strided extent is checked and the exclusive receiver
        // owns the scratch. The output is a separate, initialized record.
        check(unsafe {
            ffi::caracal_xr_detect(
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

#[test]
fn roundtrip() {
    for (profile, side, bits) in [
        (Profile::Anchor, 18, 15),
        (Profile::Tag32, 16, 32),
        (Profile::Uuid128, 20, 128),
    ] {
        let w = side * 16;
        let mut id = [0u8; 16];
        for j in 0..bits {
            id[j / 8] |= 1 << (j % 8);
        }
        for key_mode in [KeyMode::Public, KeyMode::Secret] {
            let mut m = marker(profile, 0.14);
            m.tenant = 0xfedcba98;
            m.key_mode = key_mode as u32;
            if key_mode == KeyMode::Secret {
                assert!(encode_grid(&m, &id).is_err());
                m.key = std::array::from_fn(|i| i as u8);
            }
            let (n, grid) = encode_grid(&m, &id).unwrap();
            assert_eq!((n, grid.len()), (side as usize, n * n));
            assert!(render_svg(&m, &id).unwrap().contains("</svg>"));
            assert!(render(&m, &id, w - 1).is_err());
            let image = render(&m, &id, w).unwrap();
            let mut d = Detector::new(w, w, m).unwrap();
            let c = &mut d.config.camera;
            c.fx = 1400.;
            c.fy = 1400.;
            c.cx = (w - 1) as f64 * 0.5;
            c.cy = c.cx;
            assert!(d.detect(&image[1..], w).is_err());
            let hit = d.detect(&image, w).unwrap().unwrap();
            assert_eq!(hit.payload, id);
            assert_eq!(hit.tenant, 0xfedcba98);
            assert_eq!(hit.payload_bits as usize, bits);
            assert_eq!(hit.pose.iterations, 2);
            assert_eq!(hit.pose.covariance_valid, 1);
            assert_eq!(hit.point_count as i32, hit.pose.inliers);
            let o = &mut d.config.pose_options;
            o.has_prior_pose = 1;
            o.prior_rotation = hit.pose.pose.rotation;
            o.prior_translation = hit.pose.pose.translation;
            assert_eq!(d.detect(&image, w).unwrap().unwrap().payload, id);
            d.config.marker.tenant += 1;
            assert!(d.detect(&image, w).unwrap().is_none());
        }
    }
}
