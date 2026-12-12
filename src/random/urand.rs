use std::sync::LazyLock;

struct UrandParameters {
    ia: i32,
    ic: i32,
    m2: i32,
    mic: i32,
    s: f32,
}

static PARAMETERS: LazyLock<UrandParameters> = LazyLock::new(|| {
    let mut m = 1;
    let mut m2: i32;

    loop {
        m2 = m;
        m = m2.wrapping_mul(2);

        if m <= m2 {
            break;
        }
    }

    let halfm = m2 as f64;

    let ia = 8 * (halfm * 1.0_f64.atan() / 8.0_f64) as i32 + 5;
    let ic = 2 * (halfm * (0.5_f64 - 3.0_f64.sqrt() / 6.0_f64)) as i32 + 1;
    let mic = (m2 - ic) + m2;

    let s = (0.5 / halfm) as f32;

    UrandParameters {
        ia,
        ic,
        m2,
        mic,
        s,
    }
});

/// Generates a uniformly distributed pseudorandom number.
///
/// Updates the generator state in place.
///
/// Based on the original FMM URAND routine.
pub fn urand(iy: &mut i32) -> f32 {
    let params = &*PARAMETERS;

    *iy = (*iy).wrapping_mul(params.ia);

    if *iy > params.mic {
        *iy = (*iy - params.m2) - params.m2;
    }

    *iy = (*iy).wrapping_add(params.ic);

    if *iy / 2 > params.m2 {
        *iy = (*iy - params.m2) - params.m2;
    }

    if *iy < 0 {
        *iy = (*iy + params.m2) + params.m2;
    }

    *iy as f32 * params.s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_urand_sequence() {
        let expected = [
            1297131554,
            17103983,
            1426780792,
            2111429773,
            1142766270,
            888797147,
            1081516660,
            1471148505,
            488941338,
            1429379591,
        ];

        let mut iy = 1;

        for state in expected {
            let value = urand(&mut iy);

            assert_eq!(iy, state);
            assert_eq!(value, state as f32 / 2147483648.0);
        }
    }
}