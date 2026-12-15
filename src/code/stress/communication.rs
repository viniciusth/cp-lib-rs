//! Per-problem spec for `stress --mode communication` (two-pass / "run twice" problems):
//! rewrite these four functions for each problem.
//!
//! The runner generates a case, builds the first run's input from it with `first_input`,
//! runs the solution, builds the second run's input from the case and the first run's
//! output with `second_input`, runs the solution again, and validates with `check`.
//! Any `Err` stops the stress test and is shown next to all four inputs/outputs.
//!
//! Currently a toy example: the first run gets a number `x` and may print anything, the
//! second run gets only what the first one printed and must print `x` back.

use std::{
    error::Error,
    io::{BufWriter, Write},
};

use rand::{rngs::StdRng, Rng};

use crate::library::io::Scanner;

pub fn generate_case<T: Write>(
    rng: &mut StdRng,
    mut output: BufWriter<T>,
) -> Result<(), Box<dyn Error + 'static>> {
    writeln!(output, "{}", rng.gen_range(1..=100))?;
    Ok(())
}

/// Input of the first run, built from the case.
pub fn first_input(case: &[u8], input: &mut Vec<u8>) -> Result<(), String> {
    let x = Scanner::new(case).usize();
    writeln!(input, "first\n{x}").unwrap();
    Ok(())
}

/// Input of the second run, built from the case and what the first run printed.
/// Validate the first run's output here (format, length limits, ...) and return `Err` if bad.
pub fn second_input(_case: &[u8], first_output: &[u8], input: &mut Vec<u8>) -> Result<(), String> {
    writeln!(input, "second").unwrap();
    input.extend_from_slice(first_output);
    Ok(())
}

/// Checks the second run's output.
pub fn check(case: &[u8], _first_output: &[u8], second_output: &[u8]) -> Result<(), String> {
    let x = Scanner::new(case).usize();
    let got = String::from_utf8_lossy(second_output);
    match got.trim().parse::<usize>() {
        Ok(y) if y == x => Ok(()),
        _ => Err(format!("expected {x}, got {:?}", got.trim())),
    }
}
