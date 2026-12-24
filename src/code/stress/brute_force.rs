use std::{
    collections::HashSet,
    error::Error,
    io::{BufRead, BufWriter, Write},
};

use crate::library::{io::Scanner, utils::vec_print::Print};

/// Enumerates every interleaving of s and t (DFS over (i, j) with the current cell value).
/// A WRITE at global timestamp k stores k; a READ records the current cell value.
/// For every READ, prints the number of distinct values it can observe.
/// Output: one line for the READs of s (in order), one line for the READs of t.
pub fn solve<I: BufRead, O: Write>(
    mut input: Scanner<I>,
    mut output: BufWriter<O>,
) -> Result<(), Box<dyn Error + 'static>> {
    let tc = input.usize();
    for _ in 0..tc {
        let (n, m) = (input.usize(), input.usize());
        let s = input.bytes();
        let t = input.bytes();
        assert!(
            n + m <= 20,
            "n + m = {} is too big for the brute force",
            n + m
        );

        let mut seen_s = vec![HashSet::new(); n];
        let mut seen_t = vec![HashSet::new(); m];

        fn dfs(
            s: &[u8],
            t: &[u8],
            i: usize,
            j: usize,
            cell: usize,
            seen_s: &mut [HashSet<usize>],
            seen_t: &mut [HashSet<usize>],
        ) {
            let ts = i + j + 1;
            if i < s.len() {
                if s[i] == b'W' {
                    dfs(s, t, i + 1, j, ts, seen_s, seen_t);
                } else {
                    seen_s[i].insert(cell);
                    dfs(s, t, i + 1, j, cell, seen_s, seen_t);
                }
            }
            if j < t.len() {
                if t[j] == b'W' {
                    dfs(s, t, i, j + 1, ts, seen_s, seen_t);
                } else {
                    seen_t[j].insert(cell);
                    dfs(s, t, i, j + 1, cell, seen_s, seen_t);
                }
            }
        }
        dfs(&s, &t, 0, 0, 0, &mut seen_s, &mut seen_t);

        let collect = |cmd: &[u8], seen: &[HashSet<usize>]| -> Vec<usize> {
            (0..cmd.len())
                .filter(|&k| cmd[k] == b'R')
                .map(|k| seen[k].len())
                .collect()
        };
        writeln!(output, "{}", collect(&s, &seen_s).print())?;
        writeln!(output, "{}", collect(&t, &seen_t).print())?;
    }
    Ok(())
}
