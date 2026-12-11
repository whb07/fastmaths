unsafe extern "C" {
    pub fn fegetround() -> i32;
    fn fesetround(round: i32) -> i32;
}

// Linux glibc and macOS <fenv.h> values: the MXCSR/x87 rounding-control bits
// on x86_64, FPCR's RMode bits on aarch64.
#[cfg(target_arch = "x86_64")]
pub const FE_TONEAREST: i32 = 0x0000;
#[cfg(target_arch = "x86_64")]
pub const FE_DOWNWARD: i32 = 0x0400;
#[cfg(target_arch = "x86_64")]
pub const FE_UPWARD: i32 = 0x0800;
#[cfg(target_arch = "x86_64")]
pub const FE_TOWARDZERO: i32 = 0x0c00;
#[cfg(target_arch = "aarch64")]
pub const FE_TONEAREST: i32 = 0x0000;
#[cfg(target_arch = "aarch64")]
pub const FE_UPWARD: i32 = 0x40_0000;
#[cfg(target_arch = "aarch64")]
pub const FE_DOWNWARD: i32 = 0x80_0000;
#[cfg(target_arch = "aarch64")]
pub const FE_TOWARDZERO: i32 = 0xc0_0000;

#[allow(dead_code)]
pub const ALL_MODES: [i32; 4] = [FE_TONEAREST, FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];
#[allow(dead_code)]
pub const DIRECTED_MODES: [i32; 3] = [FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO];

struct RoundingModeGuard(i32);

impl Drop for RoundingModeGuard {
    fn drop(&mut self) {
        unsafe {
            let _ = fesetround(self.0);
        }
    }
}

pub fn with_rounding_mode<T>(mode: i32, f: impl FnOnce() -> T) -> T {
    unsafe {
        let old = fegetround();
        assert_eq!(fesetround(mode), 0, "failed to set rounding mode {mode:#x}");
        let _guard = RoundingModeGuard(old);
        // black_box: LLVM assumes the default rounding mode and could
        // otherwise compute f's (pure) result after the mode is restored.
        let out = core::hint::black_box(f());
        assert_eq!(fegetround(), mode, "rounding mode changed during test");
        out
    }
}
