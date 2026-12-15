use std::{
    error::Error,
    io::{BufRead, BufWriter, Write},
    thread,
};

use crate::library::io::{create_io, Scanner};

pub fn solve<I: BufRead, O: Write>(
    input: &mut Scanner<I>,
    output: &mut BufWriter<O>,
) -> Result<(), Box<dyn Error>> {
    // if you can compute up to i, what is the best solution so far, the problem is solved
    let n = input.usize();
    let mut a = input.vec::<usize>(n);
    writeln!(output, "{n} {a:?}")?;
    if n == 1 {
        writeln!(output, "0")?;
        return Ok(());
    }
    let mut compute = |a: &Vec<_>| {
        let mut cnt = input.vec::<usize>(n + 1);
        let mut pf = input.vec::<usize>(n);
        for i in 0..n {
            cnt[a[i]] += 1;
            let mut lo = a[i];
            let mut hi = lo;
            while lo > 0 && cnt[lo] > 0 {
                lo -= 1;
            }
            while hi <= n && cnt[hi] > 0 {
                hi += 1;
            }
            // (lo, hi)
            let mut j = i;
            while j > 0 && lo < a[j - 1] && a[j - 1] < hi {
                j -= 1;
            }
            pf[i] = if i > 0 {
                pf[i - 1].max(i - j + 1)
            } else {
                j - i + 1
            };
        }
        return pf;
    };

    let pf = compute(&a);
    a.reverse();
    let mut sf = compute(&a);
    sf.reverse();

    let mut ans = 0;
    for i in 0..n - 1 {
        ans = ans.max(pf[i].min(sf[i + 1]));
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
