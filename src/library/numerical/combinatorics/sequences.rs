use crate::library::{
    math::{field::Field, ring::Ring, sequence::Sequence},
    numerical::{combinatorics::factorials::Factorial, modular_int::ModInt},
};

/// `C(n, k) mod P` for prime `P` via Lucas' theorem in O(log_P n) steps.
///
/// Requires `P` to be prime and `fact` precomputed up to at least `P - 1`.
pub fn ncr_lucas<const P: u32>(mut n: u64, mut k: u64, fact: &Factorial<ModInt<P>>) -> ModInt<P> {
    if k > n {
        return ModInt::zero();
    }
    let p = P as u64;
    let mut res = ModInt::one();
    while n > 0 || k > 0 {
        let ni = (n % p) as usize;
        let ki = (k % p) as usize;
        if ki > ni {
            return ModInt::zero();
        }
        res *= fact.binomial(ni, ki);
        n /= p;
        k /= p;
    }
    res
}

/// `n`-th Catalan number `C_n = C(2n, n) / (n + 1)` in O(1).
///
/// Requires `fact` precomputed up to at least `2 * n` (for `n >= 1`).
pub fn catalan<T: Field + Sequence>(n: usize, fact: &Factorial<T>) -> T {
    if n == 0 {
        return T::one();
    }
    fact.factorial(2 * n) * fact.inv_factorial(n) * fact.inv_factorial(n + 1)
}

/// Unsigned Stirling numbers of the first kind `c[i][j]` (`0 <= i, j <= n`) in O(n^2):
/// number of permutations of `i` elements with `j` cycles.
///
/// Signed Stirling numbers of the first kind are `(-1)^(i - j) * c[i][j]`.
pub fn stirling1_table<T: Ring + Sequence>(n: usize) -> Vec<Vec<T>> {
    let mut c = vec![vec![T::zero(); n + 1]; n + 1];
    c[0][0] = T::one();
    for i in 1..=n {
        let im1 = T::try_from(i - 1).unwrap();
        for j in 1..=i {
            c[i][j] = c[i - 1][j - 1].clone() + im1.clone() * c[i - 1][j].clone();
        }
    }
    c
}

/// Stirling numbers of the second kind `S[i][j]` (`0 <= i, j <= n`) in O(n^2):
/// number of partitions of `i` labeled elements into `j` non-empty unlabeled subsets.
pub fn stirling2_table<T: Ring + Sequence>(n: usize) -> Vec<Vec<T>> {
    let mut s = vec![vec![T::zero(); n + 1]; n + 1];
    s[0][0] = T::one();
    for i in 1..=n {
        for j in 1..=i {
            let jt = T::try_from(j).unwrap();
            s[i][j] = s[i - 1][j - 1].clone() + jt * s[i - 1][j].clone();
        }
    }
    s
}

/// Bell numbers `B[0..=n]` (partitions of a set of size `i`) in O(n^2) time and O(n) scratch space.
pub fn bell_table<T: Ring + Sequence>(n: usize) -> Vec<T> {
    let mut bell = Vec::with_capacity(n + 1);
    bell.push(T::one());
    if n == 0 {
        return bell;
    }
    let mut row = vec![T::one()];
    for i in 1..=n {
        let mut next = Vec::with_capacity(i + 1);
        next.push(row[i - 1].clone());
        for j in 1..=i {
            next.push(next[j - 1].clone() + row[j - 1].clone());
        }
        bell.push(next[0].clone());
        row = next;
    }
    bell
}

/// Derangements (subfactorials) `!0 ..= !n` in O(n).
///
/// `!i` is the number of permutations of `i` elements with no fixed points (`!0 = 1, !1 = 0`).
pub fn derangements<T: Ring + Sequence>(n: usize) -> Vec<T> {
    let mut d = Vec::with_capacity(n + 1);
    d.push(T::one());
    if n == 0 {
        return d;
    }
    d.push(T::zero());
    for i in 2..=n {
        let im1 = T::try_from(i - 1).unwrap();
        let val = im1 * (d[i - 1].clone() + d[i - 2].clone());
        d.push(val);
    }
    d
}

/// Multinomial coefficient `(sum counts)! / prod (c_i!)` in O(counts.len()).
///
/// Requires `fact` precomputed up to at least `counts.iter().sum()`.
pub fn multinomial<T: Field + Sequence>(counts: &[usize], fact: &Factorial<T>) -> T {
    let total: usize = counts.iter().sum();
    let mut res = fact.factorial(total);
    for &c in counts {
        res = res * fact.inv_factorial(c);
    }
    res
}

/// Lexicographic 0-indexed rank in `0..n!` of permutation `perm` of `0..n` (`n <= 20`).
pub fn perm_to_rank(perm: &[usize]) -> u64 {
    let n = perm.len();
    assert!(n <= 20, "n must be <= 20 so n! fits in u64");
    let mut fact = [1u64; 21];
    for i in 1..=n {
        fact[i] = fact[i - 1] * i as u64;
    }
    let mut rank = 0u64;
    for i in 0..n {
        let smaller_after = perm[i + 1..].iter().filter(|&&x| x < perm[i]).count() as u64;
        rank += smaller_after * fact[n - 1 - i];
    }
    rank
}

/// Permutation of `0..n` at 0-indexed lexicographic `rank` in `0..n!` (`n <= 20`).
pub fn rank_to_perm(n: usize, mut rank: u64) -> Vec<usize> {
    assert!(n <= 20, "n must be <= 20 so n! fits in u64");
    let mut fact = [1u64; 21];
    for i in 1..=n {
        fact[i] = fact[i - 1] * i as u64;
    }
    assert!(rank < fact[n], "rank out of range");
    let mut avail: Vec<usize> = (0..n).collect();
    let mut res = Vec::with_capacity(n);
    for i in (0..n).rev() {
        let idx = (rank / fact[i]) as usize;
        rank %= fact[i];
        res.push(avail.remove(idx));
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, seq::SliceRandom, Rng, SeedableRng};

    #[test]
    fn lucas_and_catalan_and_multinomial() {
        const P: u32 = 13;
        let fact_p = Factorial::<ModInt<P>>::new((P - 1) as usize);
        let fact_big = Factorial::<ModInt<1_000_000_007>>::new(1000);
        // Compare Lucas against full Pascal triangle mod P for small n, k.
        let mut pas = vec![vec![ModInt::<P>::zero(); 80]; 80];
        for n in 0..80 {
            pas[n][0] = ModInt::one();
            for k in 1..=n {
                pas[n][k] = pas[n - 1][k - 1] + pas[n - 1][k];
            }
            for k in 0..85 {
                let want = if k <= n { pas[n][k] } else { ModInt::zero() };
                assert_eq!(ncr_lucas(n as u64, k as u64, &fact_p), want, "n={n} k={k}");
            }
        }
        assert_eq!(ncr_lucas(0, 0, &fact_p), ModInt::one());
        assert_eq!(ncr_lucas(5, 7, &fact_p), ModInt::zero());

        // Catalan
        let expected_cat = [1, 1, 2, 5, 14, 42, 132, 429, 1430];
        for (i, &w) in expected_cat.iter().enumerate() {
            assert_eq!(catalan(i, &fact_big), ModInt::from(w));
        }

        // Multinomial
        assert_eq!(multinomial(&[], &fact_big), ModInt::one());
        assert_eq!(multinomial(&[2, 1, 2], &fact_big), ModInt::from(30));
        assert_eq!(multinomial(&[0, 3, 0, 2], &fact_big), ModInt::from(10));
    }

    #[test]
    fn stirling_bell_derangements() {
        let s1 = stirling1_table::<i64>(10);
        let s2 = stirling2_table::<i64>(10);
        let bell = bell_table::<i64>(10);
        let der = derangements::<i64>(10);

        assert_eq!(bell[..=6], [1, 1, 2, 5, 15, 52, 203]);
        assert_eq!(der[..=6], [1, 0, 1, 2, 9, 44, 265]);

        let mut fact = 1i64;
        for n in 0..=10 {
            if n > 0 {
                fact *= n as i64;
            }
            // Row sum of unsigned Stirling 1st kind == n!
            assert_eq!(s1[n].iter().sum::<i64>(), fact);
            // Row sum of Stirling 2nd kind == B_n
            assert_eq!(s2[n].iter().sum::<i64>(), bell[n]);
        }

        // Inversion identity between Stirling 1st and 2nd kind:
        // sum_{k} (-1)^{n-k} c(n, k) * S(k, m) == [n == m]
        for n in 0..=10 {
            for m in 0..=10 {
                let mut sum = 0i64;
                for k in m..=n {
                    let sign = if (n - k) % 2 == 0 { 1 } else { -1 };
                    sum += sign * s1[n][k] * s2[k][m];
                }
                assert_eq!(sum, i64::from(n == m), "n={n} m={m}");
            }
        }
    }

    #[test]
    fn perm_rank_exhaustive_and_random() {
        assert_eq!(perm_to_rank(&[]), 0);
        assert_eq!(rank_to_perm(0, 0), Vec::<usize>::new());
        // Exhaustive n = 5 (5! = 120)
        for r in 0..120u64 {
            let p = rank_to_perm(5, r);
            assert_eq!(perm_to_rank(&p), r);
            if r > 0 {
                assert!(rank_to_perm(5, r - 1) < p);
            }
        }

        // Randomized for n = 20
        let mut rng = StdRng::seed_from_u64(0x5EED_0909);
        for _ in 0..200 {
            let n = rng.gen_range(1..=20);
            let mut p: Vec<usize> = (0..n).collect();
            p.shuffle(&mut rng);
            let r = perm_to_rank(&p);
            assert_eq!(rank_to_perm(n, r), p);
        }
    }
}
