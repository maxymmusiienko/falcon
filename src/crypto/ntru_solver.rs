use num_bigint::BigInt;
use num_traits::{FromPrimitive, One};
use crate::crypto::crypto_utils::CryptoUtil;
use crate::math::fft::FFTUtil;
use crate::math::polynomial::Polynomial;
use crate::math::polynomial_int::IntPolynomial;
use crate::utils::config::FalconDegree;

/// Number of leading bits that f64 represents exactly
const FLOAT_BITS: u64 = 53;
/// How many bits of the quotient k are removed from (F, G) per reduction step
const QUOTIENT_BITS: u64 = 30;
/// Keys that reduce properly need at most a few hundred steps even for n = 1024
const MAX_REDUCE_STEPS: usize = 1000;

//todo wrap this in util struct
#[derive(Debug)]
pub(crate) struct NtruSolved {
    pub(crate) F : IntPolynomial,
    pub(crate) G : IntPolynomial,
}

impl NtruSolved {
    pub(crate) fn new(F : IntPolynomial, G : IntPolynomial) -> Self {
        NtruSolved {F,G}
    }
}

/// Finds short (F, G) such that f*G - g*F = q mod x^n + 1.
///
/// Returns `None` if this (f, g) can't be used, the caller should sample a new pair:
/// - N(f) and N(g) are not coprime, or
/// - the reduction stalls, because f*adj(f) + g*adj(g) is too ill-conditioned for f64.
pub(crate) fn ntru_solve(f : IntPolynomial, g : IntPolynomial, n : u32) -> Option<NtruSolved> {
    if n == 1 {
        let (gcd, u, v) = CryptoUtil::egcd(&f.coefficients[0], &g.coefficients[0]);
        if !gcd.is_one() {
            return None;
        }
        let q = BigInt::from(FalconDegree::q as i64);
        let F = IntPolynomial::new(vec![-v * &q]);
        let G = IntPolynomial::new(vec![u * &q]);
        Some(NtruSolved::new(F, G))
    } else {
        let solved = ntru_solve(f.field_norm(), g.field_norm(), n / 2)?;
        let mut F = solved.F.get_polynomial_in_square().multiply(&g.get_polynomial_adjoint());
        let mut G = solved.G.get_polynomial_in_square().multiply(&f.get_polynomial_adjoint());
        if !reduce(&f, &g, &mut F, &mut G) {
            return None;
        }
        Some(NtruSolved::new(F, G))
    }
}

/// Babai reduction: subtracts k*(f, g) from (F, G), where
/// k = round((F*adj(f) + G*adj(g)) / (f*adj(f) + g*adj(g))).
///
/// Only the leading bits of the inputs go through the floating-point FFT, so k is
/// approximate. The subtraction is exact, therefore an imprecise k can never break
/// the NTRU equation, it only makes the reduction slower.
///
/// Returns false if the reduction doesn't converge.
fn reduce(f: &IntPolynomial, g: &IntPolynomial, F: &mut IntPolynomial, G: &mut IntPolynomial) -> bool {
    let fg_bits = f.max_bits().max(g.max_bits()).max(FLOAT_BITS);
    let f_top = f.to_float_scaled(fg_bits - FLOAT_BITS);
    let g_top = g.to_float_scaled(fg_bits - FLOAT_BITS);
    let f_adj = f_top.get_hermitian_adjoint();
    let g_adj = g_top.get_hermitian_adjoint();

    let ff = FFTUtil::multiply_two_polynomials(&f_top, &f_adj);
    let gg = FFTUtil::multiply_two_polynomials(&g_top, &g_adj);
    let denom = ff.add_new(&gg);

    for _ in 0..MAX_REDUCE_STEPS {
        let FG_bits = F.max_bits().max(G.max_bits()).max(FLOAT_BITS);
        if FG_bits < fg_bits {
            return true;
        }

        let F_top = F.to_float_scaled(FG_bits - FLOAT_BITS);
        let G_top = G.to_float_scaled(FG_bits - FLOAT_BITS);
        let F_f = FFTUtil::multiply_two_polynomials(&F_top, &f_adj);
        let G_g = FFTUtil::multiply_two_polynomials(&G_top, &g_adj);
        let quotient = FFTUtil::divide_two_polynomials(&F_f.add_new(&G_g), &denom);

        // The real quotient is quotient * 2^scale. Part of the scale is applied before
        // rounding, otherwise k could round to 0 while (F, G) is still large.
        let scale = FG_bits - fg_bits;
        let k_scale = scale.min(QUOTIENT_BITS);
        let Some(k) = round_quotient(&quotient.mul_by_scalar((1u64 << k_scale) as f64)) else {
            return false;
        };

        if k.max_bits() == 0 {
            return true;
        }

        F.sub_shifted(&k.multiply(f), scale - k_scale);
        G.sub_shifted(&k.multiply(g), scale - k_scale);
    }
    false
}

/// Rounds to the nearest integers, with halves (up to FFT noise) going towards zero.
/// With f64::round a quotient of 0.5 gives k = 1, then -0.5 gives k = -1, and so on forever.
/// Returns None if there is a non-finite coefficient.
fn round_quotient(quotient: &Polynomial) -> Option<IntPolynomial> {
    let coefs: Option<Vec<BigInt>> = quotient.coefficients
        .iter()
        .map(|&c| BigInt::from_f64(c.signum() * (c.abs() - 0.5 - 1e-6).ceil().max(0.0)))
        .collect();
    coefs.map(IntPolynomial::new)
}

#[cfg(test)]
mod tests {
    //! Unit tests for [`ntru_solve`] and [`reduce`], verifying algebraic correctness
    //! of the NTRU invariant and lattice reduction quality across multiple ring degrees.

    use super::*;

    /// Verifies exactly that the solved polynomial pair `(F, G)` satisfies the NTRU equation:
    /// $$f \cdot G - g \cdot F \equiv q \pmod{x^n + 1}$$
    fn verify_ntru_equation(f: &IntPolynomial, g: &IntPolynomial, solved: &NtruSolved) {
        let mut diff = f.multiply(&solved.G);
        diff.sub_shifted(&g.multiply(&solved.F), 0);

        let mut expected = vec![0; f.coefficients.len()];
        expected[0] = FalconDegree::q as i64;
        assert_eq!(diff, IntPolynomial::from_i64(&expected), "f*G - g*F must be equal to q");
    }

    fn solve_and_verify(f: &[i64], g: &[i64]) -> NtruSolved {
        let (f, g) = (IntPolynomial::from_i64(f), IntPolynomial::from_i64(g));
        let n = f.coefficients.len() as u32;
        let solved = ntru_solve(f.clone(), g.clone(), n).expect("ntru_solve must find a solution");
        verify_ntru_equation(&f, &g, &solved);
        solved
    }

    /// Deterministic Xorshift64 PRNG with Box-Muller, to avoid external crates.
    struct TestRng(u64);

    impl TestRng {
        fn uniform(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
        }

        /// Rounded Gaussian with Falcon's standard deviation 1.17 * sqrt(q / 2n)
        fn short_polynomial(&mut self, n: usize) -> IntPolynomial {
            let sigma = 1.17 * (FalconDegree::q as i64 as f64 / (2 * n) as f64).sqrt();
            let coefs: Vec<i64> = (0..n)
                .map(|_| {
                    let radius = (-2.0 * self.uniform().ln()).sqrt();
                    let angle = std::f64::consts::TAU * self.uniform();
                    (radius * angle.cos() * sigma).round() as i64
                })
                .collect();
            IntPolynomial::from_i64(&coefs)
        }
    }

    /// Solves `keys` random Falcon-sized pairs, resampling on `None` as key generation does.
    fn check_random_keys(n: usize, keys: usize) {
        let mut rng = TestRng(0x5EED_FA1C_0128_0001 ^ n as u64);
        let mut solved_keys = 0;
        for _ in 0..20 * keys {
            let (f, g) = (rng.short_polynomial(n), rng.short_polynomial(n));
            if let Some(solved) = ntru_solve(f.clone(), g.clone(), n as u32) {
                verify_ntru_equation(&f, &g, &solved);
                // Without the reduction F and G have thousands of bits
                let bits = solved.F.max_bits().max(solved.G.max_bits());
                assert!(bits <= 12, "F, G are not reduced for n = {n}: {bits} bits");
                solved_keys += 1;
                if solved_keys == keys {
                    return;
                }
            }
        }
        panic!("only {solved_keys} of {keys} keys were solved for n = {n}");
    }

    /// Tests the base case ($n = 1$) of [`ntru_solve`] over $\mathbb{Z}$,
    /// validating Bézout coefficient signs and scaling by $q$.
    #[test]
    fn test_ntru_solve_n1() {
        solve_and_verify(&[3], &[5]);
        solve_and_verify(&[3], &[-1]);
    }

    /// Tests recursive field-norm projection, lifting, and Babai reduction
    /// in the cyclotomic ring $\mathbb{Z}[x]/(x^4 + 1)$ ($n = 4$).
    ///
    /// Also asserts that [`reduce`] keeps the infinity norm of `(F, G)` bounded.
    #[test]
    fn test_ntru_solve_n4() {
        let solved = solve_and_verify(&[2, -1, 1, 0], &[1, 1, -1, 2]);
        // |coef| < 2^16
        assert!(solved.F.max_bits() <= 16 && solved.G.max_bits() <= 16, "check reduce(): {solved:?}");
    }

    /// Tests deeper recursion ($n = 8 \to 4 \to 2 \to 1$) in $\mathbb{Z}[x]/(x^8 + 1)$
    /// to ensure multi-level lifting and reduction remain numerically stable.
    #[test]
    fn test_ntru_solve_n8() {
        solve_and_verify(&[1, 2, -1, 0, 1, -2, 0, 1], &[2, -1, 0, 1, -1, 1, 2, -1]);
    }

    /// Verifies that [`ntru_solve`] gracefully aborts and returns `None` when
    /// $f$ and $g$ share a common factor, resulting in $\gcd(N(f), N(g)) \neq 1$.
    #[test]
    fn test_ntru_solve_no_solution() {
        let f = IntPolynomial::from_i64(&[2, 4, -2, 2]);
        let g = IntPolynomial::from_i64(&[4, -2, 6, 2]);

        let solved = ntru_solve(f, g, 4);
        assert!(
            solved.is_none(),
            "ntru_solve must return None when gcd(N(f), N(g)) != 1"
        );
    }

    #[test]
    fn test_ntru_solve_random_n8_to_n64() {
        for n in [8, 16, 32, 64] {
            check_random_keys(n, 20);
        }
    }

    #[test]
    fn test_ntru_solve_random_n128() {
        check_random_keys(128, 5);
    }

    #[test]
    fn test_ntru_solve_random_n512() {
        check_random_keys(512, 2);
    }

    #[test]
    fn test_ntru_solve_random_n1024() {
        check_random_keys(1024, 1);
    }

    /// Here the quotient is exactly 1/2, so plain rounding alternates between
    /// (F, G) = (1, 0) and (0, -1) forever.
    #[test]
    fn test_reduce_terminates_on_tie() {
        let one = IntPolynomial::from_i64(&[1]);
        let (mut F, mut G) = (one.clone(), IntPolynomial::from_i64(&[0]));
        assert!(reduce(&one, &one, &mut F, &mut G));
        assert_eq!((F, G), (one, IntPolynomial::from_i64(&[0])));
    }

    /// The denominator is zero, so no finite quotient exists
    #[test]
    fn test_reduce_reports_failure() {
        let zero = IntPolynomial::from_i64(&[0, 0]);
        let (mut F, mut G) = (IntPolynomial::from_i64(&[1, 2]), IntPolynomial::from_i64(&[3, 4]));
        assert!(!reduce(&zero, &zero, &mut F, &mut G));
    }
}
