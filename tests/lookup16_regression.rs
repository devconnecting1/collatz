#[path = "../main.rs"]
mod collatz;

use collatz::{precompute_multistep_array, STEPSIZE};

// Apply one accelerated Collatz step to x, then add one, matching the
// internal representation used by main.rs: T(x) + 1.
fn reference_step(value_plus_one: u128) -> u128 {
    assert!(value_plus_one > 0);
    let value = value_plus_one - 1;

    if value & 1 == 0 {
        value / 2 + 1
    } else {
        (3 * value + 1) / 2 + 1
    }
}

#[test]
fn lookup16_obeys_affine_identity_for_every_low_word() {
    let mut table = vec![0u32; 1usize << STEPSIZE];
    precompute_multistep_array(&mut table);

    // q is the high part in x = q * 2^16 + r. Multiple values ensure
    // the table's result is independent of the high part q.
    let high_words = [
        0u128,
        1,
        2,
        17,
        0x12345,
        (1u128 << 32) + 7,
        (1u128 << 48) + 31,
    ];

    for residue in 0..(1u32 << STEPSIZE) {
        let packed = table[residue as usize];
        let three_exponent = packed & 0x1f;
        let additive_term = (packed >> 5) as u128;

        assert!(
            three_exponent <= STEPSIZE as u32,
            "invalid exponent for residue {residue}"
        );

        let factor = 3u128.pow(three_exponent);

        for &q in &high_words {
            let start = (q << STEPSIZE) + residue as u128;
            if start == 0 {
                // The transformed value is T^k(n) + 1, so zero is outside
                // the algorithm's input domain.
                continue;
            }

            let mut actual = start;
            for _ in 0..STEPSIZE {
                actual = reference_step(actual);
            }

            let expected = q * factor + additive_term;
            assert_eq!(
                actual, expected,
                "affine lookup mismatch: residue={residue}, high_word={q}, exponent={three_exponent}"
            );
        }
    }
}
