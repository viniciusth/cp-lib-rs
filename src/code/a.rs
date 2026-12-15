use std::{
    collections::{HashMap, HashSet, VecDeque},
    error::Error,
    fmt::Binary,
    io::{BufRead, BufWriter, Write},
    thread,
};

use crate::library::{
    io::{create_io, Scanner},
    utils::vec_print::Print,
};

pub fn solve<I: BufRead, O: Write>(
    input: &mut Scanner<I>,
    output: &mut BufWriter<O>,
) -> Result<(), Box<dyn Error>> {
    Ok(())
}

pub fn run<I: BufRead, O: Write>(
    input: &mut Scanner<I>,
    output: &mut BufWriter<O>,
) -> Result<(), Box<dyn Error>> {
    let t = input.usize();
    for _ in 0..t {
        solve(input, output)?;
    }
    Ok(())

    // solve(input, output)
}

pub fn main() -> Result<(), Box<dyn Error>> {
    // 1GB
    const STACK_SIZE: usize = 1024 * 1024 * 1024;
    thread::Builder::new()
        .stack_size(STACK_SIZE)
        .spawn(|| {
            let (mut input, mut output) = create_io();
            run(&mut input, &mut output).unwrap()
        })
        .unwrap()
        .join()
        .unwrap();
    Ok(())
}
