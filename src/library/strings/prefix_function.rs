pub fn prefix_function(s: &[u8]) -> Vec<usize> {
    let n = s.len();
    let mut pi = vec![0; n];
    for i in 1..n {
        let mut j = pi[i - 1];
        while j > 0 && s[i] != s[j] {
            j = pi[j - 1];
        }
        if s[i] == s[j] {
            j += 1;
        }
        pi[i] = j;
    }
    pi
}

#[derive(Debug, Clone)]
pub struct Matcher {
    pi: Vec<usize>,
    pattern_len: usize,
}

impl Matcher {
    pub fn new(pattern: &[u8], text: &[u8]) -> Self {
        let pi = prefix_function(&[pattern, b"$", text].concat());
        Self {
            pi,
            pattern_len: pattern.len(),
        }
    }

    /// Returns the indices of the text where the pattern starts.
    pub fn matches(&self) -> impl Iterator<Item = usize> + '_ {
        self.pi[self.pattern_len + 1..]
            .iter()
            .enumerate()
            .filter_map(move |(i, &x)| {
                if x == self.pattern_len {
                    Some(i + 1 - self.pattern_len)
                } else {
                    None
                }
            })
    }

    /// Returns the amount of characters matched for each prefix of the text.
    pub fn pi(&self) -> &[usize] {
        &self.pi[self.pattern_len + 1..]
    }
}

/// KMP transition table of size `s.len() + 1` over alphabet `[base, base + ALPHA)` for string DP.
/// `aut[i][c]` is the next matched prefix length from state `i` on byte `base + c as u8`.
pub fn kmp_automaton<const ALPHA: usize>(s: &[u8], base: u8) -> Vec<[usize; ALPHA]> {
    debug_assert!(
        s.iter()
            .all(|&b| b >= base && ((b - base) as usize) < ALPHA),
        "byte outside [base, base + ALPHA)"
    );
    let n = s.len();
    let pi = prefix_function(s);
    let mut aut = vec![[0usize; ALPHA]; n + 1];
    for i in 0..=n {
        for c in 0..ALPHA {
            if i < n && (s[i] - base) as usize == c {
                aut[i][c] = i + 1;
            } else if i > 0 {
                aut[i][c] = aut[pi[i - 1]][c];
            }
        }
    }
    aut
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn test_prefix_function() {
        let s = b"abacaba";
        let pi = prefix_function(s);
        assert_eq!(pi, vec![0, 0, 1, 0, 1, 2, 3]);
    }

    #[test]
    fn string_matching() {
        let matcher = Matcher::new(b"uk", b"snukesu");
        assert_eq!(matcher.matches().collect::<Vec<_>>(), vec![2]);
    }

    #[test]
    fn test_kmp_automaton() {
        let aut = kmp_automaton::<3>(b"aba", b'a');
        assert_eq!(aut.len(), 4);
        assert_eq!(aut[0], [1, 0, 0]);
        assert_eq!(aut[1], [1, 2, 0]);
        assert_eq!(aut[2], [3, 0, 0]);
        assert_eq!(aut[3], [1, 2, 0]);

        let empty = kmp_automaton::<2>(b"", b'a');
        assert_eq!(empty, vec![[0, 0]]);
    }

    #[test]
    fn random_kmp_automaton() {
        let mut rng = StdRng::seed_from_u64(707);
        for _ in 0..300 {
            let pat_len = rng.gen_range(0..=15);
            let pat: Vec<u8> = (0..pat_len).map(|_| b'a' + rng.gen_range(0..4)).collect();
            let aut = kmp_automaton::<4>(&pat, b'a');

            let text_len = rng.gen_range(0..=50);
            let text: Vec<u8> = (0..text_len).map(|_| b'a' + rng.gen_range(0..4)).collect();

            let mut state = 0;
            for (idx, &b) in text.iter().enumerate() {
                state = aut[state][(b - b'a') as usize];
                let prefix = &text[..=idx];
                let mut expected = pat.len().min(prefix.len());
                while expected > 0 && !prefix.ends_with(&pat[..expected]) {
                    expected -= 1;
                }
                assert_eq!(state, expected);
            }
        }
    }
}
