use num_bigint::BigInt;
use num_traits::{ToPrimitive, Zero};
use crate::math::polynomial::Polynomial;

/// Polynomial with exact integer coefficients in Z[x]/(x^n + 1), n is a power of 2.
///
/// NTRUSolve needs exact arithmetic on numbers with thousands of bits, so floats
/// (see [`Polynomial`]) are used only to approximate quotients there.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct IntPolynomial {
    //same order as in Polynomial: index 0 is coef for x^0
    pub(crate) coefficients: Vec<BigInt>,
}

impl IntPolynomial {
    pub(crate) fn new(coefficients: Vec<BigInt>) -> IntPolynomial {
        IntPolynomial { coefficients }
    }

    pub(crate) fn from_i64(coefficients: &[i64]) -> IntPolynomial {
        IntPolynomial::new(coefficients.iter().map(|&c| BigInt::from(c)).collect())
    }

    /// Exact schoolbook multiplication modulo x^n + 1
    pub(crate) fn multiply(&self, other: &IntPolynomial) -> IntPolynomial {
        let n = self.coefficients.len();
        if n != other.coefficients.len() {
            panic!("IntPolynomial must have the same length");
        }
        let mut res = vec![BigInt::zero(); n];
        for (i, a) in self.coefficients.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in other.coefficients.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let term = a * b;
                if i + j < n {
                    res[i + j] += term;
                } else {
                    res[i + j - n] -= term; // x^n = -1
                }
            }
        }
        IntPolynomial::new(res)
    }

    /// N(f) = f0^2 - x * f1^2, where f(x) = f0(x^2) + x * f1(x^2)
    pub(crate) fn field_norm(&self) -> IntPolynomial {
        let even = IntPolynomial::new(self.coefficients.iter().step_by(2).cloned().collect());
        let odd = IntPolynomial::new(self.coefficients.iter().skip(1).step_by(2).cloned().collect());

        let mut res = even.multiply(&even);
        let odd_sq = odd.multiply(&odd);
        let half = res.coefficients.len();
        for i in 0..half - 1 {
            res.coefficients[i + 1] -= &odd_sq.coefficients[i];
        }
        res.coefficients[0] += &odd_sq.coefficients[half - 1]; // -x * x^(half - 1) = 1
        res
    }

    /// f(x) -> f(x^2)
    pub(crate) fn get_polynomial_in_square(&self) -> IntPolynomial {
        let mut res = Vec::with_capacity(self.coefficients.len() * 2);
        for coef in &self.coefficients {
            res.push(coef.clone());
            res.push(BigInt::zero());
        }
        IntPolynomial::new(res)
    }

    /// f(x) -> f(-x)
    pub(crate) fn get_polynomial_adjoint(&self) -> IntPolynomial {
        let mut res = self.clone();
        for coef in res.coefficients.iter_mut().skip(1).step_by(2) {
            *coef = -&*coef;
        }
        res
    }

    /// self -= other * 2^shift
    pub(crate) fn sub_shifted(&mut self, other: &IntPolynomial, shift: u64) {
        for (a, b) in self.coefficients.iter_mut().zip(other.coefficients.iter()) {
            *a -= b << shift;
        }
    }

    /// Bit length of the largest coefficient
    pub(crate) fn max_bits(&self) -> u64 {
        self.coefficients.iter().map(|c| c.bits()).max().unwrap_or(0)
    }

    /// Approximates self / 2^shift. The shifted coefficients must fit in f64 range.
    pub(crate) fn to_float_scaled(&self, shift: u64) -> Polynomial {
        let coefs = self.coefficients
            .iter()
            .map(|c| (c >> shift).to_f64().unwrap_or(f64::NAN))
            .collect();
        Polynomial::new(coefs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_multiply_wraps_with_minus_sign() {
        // (1 + 2x)(3 + 4x) = 3 + 10x + 8x^2 = -5 + 10x mod x^2 + 1
        let res = IntPolynomial::from_i64(&[1, 2]).multiply(&IntPolynomial::from_i64(&[3, 4]));
        assert_eq!(res, IntPolynomial::from_i64(&[-5, 10]));
    }

    /// Defining property of the norm: N(f)(x^2) = f(x) * f(-x)
    #[test]
    fn test_field_norm_matches_definition() {
        let f = IntPolynomial::from_i64(&[1, 2, -1, 0, 3, -2, 0, 5]);
        assert_eq!(
            f.field_norm().get_polynomial_in_square(),
            f.multiply(&f.get_polynomial_adjoint())
        );
    }
}
