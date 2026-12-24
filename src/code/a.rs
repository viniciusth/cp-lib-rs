use std::{
    collections::{HashMap, HashSet, VecDeque},
    error::Error,
    fmt::Binary,
    io::{BufRead, BufWriter, Write},
    thread,
};

use crate::library::{
    io::{Scanner, create_io}, utils::vec_print::Print,
};

pub fn solve<I: BufRead, O: Write>(
    input: &mut Scanner<I>,
    output: &mut BufWriter<O>,
) -> Result<(), Box<dyn Error>> {
    let n = input.usize();
    let k = input.usize();
    let a = input.pair_array::<i64>(n);
    let s = a[0].0 + a[0].1;
    let t = a[n-1].0 + a[n-1].1;
    let ans = t - s;
    if ans <= 1 {
        writeln!(output, "{}", ans.max(0))?;
        return Ok(());
    }

    let mut paths: HashMap<i64, usize> = HashMap::new();
    for i in 1..n {
        let x = a[i].0 + a[i].1;
        if x <= s || x >= t { continue; }
        if s + 1 == x {
            *paths.entry(x).or_default() += 1;
        } else if let Some (y) = paths.get(&(x - 1)) {
            if *y > 0 {
                paths.entry(x-1).and_modify(|x| *x -= 1);
                *paths.entry(x).or_default() += 1;
            }
        }
    }

    if *paths.entry(t-1).or_default() <= k {
        writeln!(output, "-1")?;
        return Ok(());
    }

    writeln!(output, "{ans}")?;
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
