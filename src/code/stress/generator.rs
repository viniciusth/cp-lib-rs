use std::{
    error::Error,
    io::{BufWriter, Write},
};

use rand::{rngs::StdRng, Rng};

pub fn generate_case<T: Write>(
    rng: &mut StdRng,
    mut output: BufWriter<T>,
) -> Result<(), Box<dyn Error + 'static>> {
    writeln!(output, "1")?;
    let n = rng.gen_range(1..=6);
    let m = rng.gen_range(1..=6);
    writeln!(output, "{n} {m}")?;
    // bias toward more R/W skew sometimes to hit edge cases (no writes, all writes)
    let p_w: f64 = rng.gen_range(0.0..=1.0);
    let mut gen = |len: usize| -> String {
        (0..len)
            .map(|_| if rng.gen_bool(p_w) { 'W' } else { 'R' })
            .collect()
    };
    let s = gen(n);
    let t = gen(m);
    writeln!(output, "{s}")?;
    writeln!(output, "{t}")?;
    Ok(())
}
