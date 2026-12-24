//! Per-problem spec for `stress --mode interactive`: rewrite both functions for each problem.
//!
//! `generate_case` writes the *full* test, hidden data included.
//! `interact` reads that test and plays the judge's side: it sends the public part to the
//! solution, answers its queries and checks its answer, returning `Err` with the reason on
//! failure (the runner shows it next to the whole transcript).
//!
//! Currently: "My Mind Is Going" (bipartite graph, find one of two hidden edges, 33 queries).

use std::{
    collections::HashSet,
    error::Error,
    io::{BufRead, BufWriter, Write},
};

use rand::{rngs::StdRng, seq::SliceRandom, Rng};

use crate::library::io::Scanner;

const MAX_QUERIES: usize = 33;

fn is_bipartite(adj: &[Vec<bool>], vertices: &[usize]) -> bool {
    let n = adj.len();
    let mut inside = vec![false; n];
    for &v in vertices {
        inside[v] = true;
    }
    let mut color = vec![usize::MAX; n];
    for &s in vertices {
        if color[s] != usize::MAX {
            continue;
        }
        color[s] = 0;
        let mut stack = vec![s];
        while let Some(u) = stack.pop() {
            for v in 0..n {
                if !adj[u][v] || !inside[v] {
                    continue;
                }
                if color[v] == usize::MAX {
                    color[v] = color[u] ^ 1;
                    stack.push(v);
                } else if color[v] == color[u] {
                    return false;
                }
            }
        }
    }
    true
}

/// Case format: `t`, then per test `n m`, `m` edges, and a hidden line `a b c d` (e1 = ab, e2 = cd).
pub fn generate_case<T: Write>(
    rng: &mut StdRng,
    mut output: BufWriter<T>,
) -> Result<(), Box<dyn Error + 'static>> {
    let t = 1;
    writeln!(output, "{t}")?;
    for _ in 0..t {
        loop {
            let n = rng.gen_range(4..=8);
            let side: Vec<bool> = (0..n).map(|_| rng.gen()).collect();
            let p = rng.gen_range(0.1..=0.9);
            let mut adj = vec![vec![false; n]; n];
            let mut edges = vec![];
            for u in 0..n {
                for v in u + 1..n {
                    if side[u] != side[v] && rng.gen_bool(p) {
                        adj[u][v] = true;
                        adj[v][u] = true;
                        edges.push(if rng.gen() { (u, v) } else { (v, u) });
                    }
                }
            }
            if edges.is_empty() {
                continue;
            }

            let all: Vec<usize> = (0..n).collect();
            let mut single_ok = vec![];
            for u in 0..n {
                for v in u + 1..n {
                    if adj[u][v] {
                        continue;
                    }
                    adj[u][v] = true;
                    adj[v][u] = true;
                    if is_bipartite(&adj, &all) {
                        single_ok.push((u, v));
                    }
                    adj[u][v] = false;
                    adj[v][u] = false;
                }
            }
            let mut pairs = vec![];
            for i in 0..single_ok.len() {
                for j in i + 1..single_ok.len() {
                    let (e1, e2) = (single_ok[i], single_ok[j]);
                    let mut g = adj.clone();
                    for (u, v) in [e1, e2] {
                        g[u][v] = true;
                        g[v][u] = true;
                    }
                    if !is_bipartite(&g, &all) {
                        pairs.push((e1, e2));
                    }
                }
            }
            let Some(&((a, b), (c, d))) = pairs.choose(rng) else {
                continue;
            };

            edges.shuffle(rng);
            writeln!(output, "{n} {}", edges.len())?;
            for (u, v) in edges {
                writeln!(output, "{} {}", u + 1, v + 1)?;
            }
            writeln!(output, "{} {} {} {}", a + 1, b + 1, c + 1, d + 1)?;
            break;
        }
    }
    Ok(())
}

/// Sends `-1` (so a correct solution would exit) and fails with `msg`.
fn reject<O: Write>(output: &mut BufWriter<O>, msg: String) -> Result<(), String> {
    writeln!(output, "-1").unwrap();
    output.flush().unwrap();
    Err(msg)
}

pub fn interact<I: BufRead, O: Write>(
    case: &[u8],
    input: &mut Scanner<I>,
    output: &mut BufWriter<O>,
) -> Result<(), String> {
    let mut case = Scanner::new(case);
    let t = case.usize();
    writeln!(output, "{t}").unwrap();
    output.flush().unwrap();

    for tc in 1..=t {
        let (n, m) = (case.usize(), case.usize());
        let mut adj = vec![vec![false; n + 1]; n + 1];
        writeln!(output, "{n} {m}").unwrap();
        for _ in 0..m {
            let (u, v) = (case.usize(), case.usize());
            writeln!(output, "{u} {v}").unwrap();
            adj[u][v] = true;
            adj[v][u] = true;
        }
        output.flush().unwrap();
        let hidden = [(case.usize(), case.usize()), (case.usize(), case.usize())];
        for (u, v) in hidden {
            adj[u][v] = true;
            adj[v][u] = true;
        }

        let in_range = |x: i64| 1 <= x && x <= n as i64;
        let mut queries = 0;
        loop {
            let token = input.string();
            match token.as_str() {
                "?" => {
                    queries += 1;
                    if queries > MAX_QUERIES {
                        return reject(
                            output,
                            format!("test {tc}: more than {MAX_QUERIES} queries"),
                        );
                    }
                    match input.i64() {
                        1 => {
                            let k = input.i64();
                            if !in_range(k) {
                                return reject(output, format!("test {tc}: invalid k = {k}"));
                            }
                            let vs: Vec<i64> = input.vec(k as usize);
                            if let Some(v) = vs.iter().find(|&&v| !in_range(v)) {
                                return reject(
                                    output,
                                    format!("test {tc}: vertex {v} out of range"),
                                );
                            }
                            if vs.iter().collect::<HashSet<_>>().len() != vs.len() {
                                return reject(output, format!("test {tc}: repeated vertices"));
                            }
                            let vs: Vec<usize> = vs.into_iter().map(|v| v as usize).collect();
                            writeln!(output, "{}", is_bipartite(&adj, &vs) as i32).unwrap();
                        }
                        2 => {
                            let (u, v) = (input.i64(), input.i64());
                            if !in_range(u) || !in_range(v) || u == v {
                                return reject(
                                    output,
                                    format!("test {tc}: invalid edge query {u} {v}"),
                                );
                            }
                            writeln!(output, "{}", adj[u as usize][v as usize] as i32).unwrap();
                        }
                        ty => return reject(output, format!("test {tc}: unknown query type {ty}")),
                    }
                    output.flush().unwrap();
                }
                "!" => {
                    let (u, v) = (input.usize(), input.usize());
                    let ok = hidden
                        .iter()
                        .any(|&(a, b)| (a, b) == (u, v) || (a, b) == (v, u));
                    if !ok {
                        return Err(format!(
                            "test {tc}: answered {u} {v}, hidden edges are {} {} and {} {}",
                            hidden[0].0, hidden[0].1, hidden[1].0, hidden[1].1
                        ));
                    }
                    break;
                }
                other => {
                    return reject(
                        output,
                        format!("test {tc}: expected '?' or '!', got {other:?}"),
                    )
                }
            }
        }
    }
    Ok(())
}
