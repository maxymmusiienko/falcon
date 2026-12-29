use num_bigint::BigInt;
use num_traits::{One, Zero};

pub(crate) struct CryptoUtil {
}

impl CryptoUtil {
    /// Returns (gcd, u, v) such that u*a + v*b = gcd in Z, with gcd >= 0.
    ///
    /// Iterative, because at n = 1024 the inputs have about 6000 bits and
    /// the algorithm takes thousands of steps.
    pub(crate) fn egcd(a: &BigInt, b: &BigInt) -> (BigInt, BigInt, BigInt) {
        // invariant: r_i = u_i * a + v_i * b
        let (mut r0, mut u0, mut v0) = (a.clone(), BigInt::one(), BigInt::zero());
        let (mut r1, mut u1, mut v1) = (b.clone(), BigInt::zero(), BigInt::one());

        while !r1.is_zero() {
            let quotient = &r0 / &r1;
            let r2 = &r0 - &quotient * &r1;
            let u2 = &u0 - &quotient * &u1;
            let v2 = &v0 - &quotient * &v1;
            (r0, u0, v0) = (r1, u1, v1);
            (r1, u1, v1) = (r2, u2, v2);
        }

        if r0 < BigInt::zero() {
            (-r0, -u0, -v0)
        } else {
            (r0, u0, v0)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_egcd_bezout_identity_and_signs() {
        let cases = [(3, 5, 1), (12, 18, 6), (-3, 5, 1), (3, -1, 1), (-4, -6, 2), (0, 7, 7), (7, 0, 7)];
        for (a, b, expected) in cases {
            let (a, b) = (BigInt::from(a), BigInt::from(b));
            let (gcd, u, v) = CryptoUtil::egcd(&a, &b);
            assert_eq!(gcd, BigInt::from(expected), "gcd({a}, {b})");
            assert_eq!(u * &a + v * &b, gcd, "Bezout identity for ({a}, {b})");
        }
    }
}
