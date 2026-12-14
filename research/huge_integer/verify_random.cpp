// Independent GMP implementation of standard-polynomial macro steps.
//
// The shortcut Collatz map is T(n)=n/2 for even n and (3n+1)/2 for odd n.
// For every k-bit residue r, T^k(n) is represented on n == r (mod 2^k)
// by one exact polynomial (a*n+b)/2^c.
//
// This program is an experimental single-input verifier. It is NOT an
// exhaustive verification over an interval and does not prove the conjecture.

#include <gmpxx.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <sys/resource.h>
#include <vector>

struct StandardPolynomial {
    mpz_class a;
    mpz_class b;
    unsigned long shift;
};

static StandardPolynomial identity_polynomial() {
    return {mpz_class(1), mpz_class(0), 0};
}

static mpz_class mod_power_of_two(const mpz_class& value, unsigned long bits) {
    mpz_class result;
    mpz_fdiv_r_2exp(result.get_mpz_t(), value.get_mpz_t(), bits);
    return result;
}

static mpz_class evaluate(const StandardPolynomial& p, const mpz_class& x) {
    mpz_class numerator = p.a * x + p.b;
    if (!mpz_divisible_2exp_p(numerator.get_mpz_t(), p.shift)) {
        throw std::runtime_error("standard polynomial did not evaluate to an integer");
    }
    mpz_class result;
    mpz_fdiv_q_2exp(result.get_mpz_t(), numerator.get_mpz_t(), p.shift);
    return result;
}

// Return outer(inner(x)).
static StandardPolynomial compose(
    const StandardPolynomial& outer,
    const StandardPolynomial& inner
) {
    mpz_class a = outer.a * inner.a;
    mpz_class b = outer.a * inner.b;
    b += (outer.b << inner.shift);
    return {std::move(a), std::move(b), outer.shift + inner.shift};
}

// Construct the standard polynomial directly from one residue pattern.
static StandardPolynomial polynomial_direct(mpz_class residue, unsigned long steps) {
    StandardPolynomial p = identity_polynomial();

    for (unsigned long j = 0; j < steps; ++j) {
        if (mpz_even_p(residue.get_mpz_t())) {
            mpz_fdiv_q_2exp(residue.get_mpz_t(), residue.get_mpz_t(), 1);
            ++p.shift;
        } else {
            // Update the residue by T, and compose T after the current map.
            residue *= 3;
            residue += 1;
            mpz_fdiv_q_2exp(residue.get_mpz_t(), residue.get_mpz_t(), 1);

            p.a *= 3;
            p.b *= 3;
            p.b += (mpz_class(1) << p.shift);
            ++p.shift;
        }
    }
    return p;
}

using BaseTable = std::vector<std::vector<StandardPolynomial>>;

static BaseTable build_base_table() {
    BaseTable table(9);
    for (unsigned long steps = 1; steps <= 8; ++steps) {
        const unsigned long count = 1UL << steps;
        table[steps].reserve(count);
        for (unsigned long residue = 0; residue < count; ++residue) {
            table[steps].push_back(polynomial_direct(mpz_class(residue), steps));
        }
    }
    return table;
}

// Build the standard polynomial by binary splitting, using T^(u+v)=T^u o T^v.
static StandardPolynomial polynomial_fast(
    const mpz_class& residue,
    unsigned long steps,
    const BaseTable& base
) {
    if (steps == 0) return identity_polynomial();

    if (steps <= 8) {
        const unsigned long index = mpz_fdiv_ui(residue.get_mpz_t(), 1UL << steps);
        return base[steps][index];
    }

    const unsigned long first_steps = steps / 2;
    const unsigned long second_steps = steps - first_steps;

    const mpz_class first_residue = mod_power_of_two(residue, first_steps);
    const StandardPolynomial first = polynomial_fast(first_residue, first_steps, base);

    const mpz_class full_residue = mod_power_of_two(residue, steps);
    const mpz_class after_first = evaluate(first, full_residue);
    const mpz_class second_residue = mod_power_of_two(after_first, second_steps);
    const StandardPolynomial second = polynomial_fast(second_residue, second_steps, base);

    return compose(second, first);
}

static mpz_class scalar_steps(mpz_class n, unsigned long steps) {
    for (unsigned long i = 0; i < steps; ++i) {
        if (mpz_even_p(n.get_mpz_t())) {
            mpz_fdiv_q_2exp(n.get_mpz_t(), n.get_mpz_t(), 1);
        } else {
            n *= 3;
            n += 1;
            mpz_fdiv_q_2exp(n.get_mpz_t(), n.get_mpz_t(), 1);
        }
    }
    return n;
}

static void self_test(const BaseTable& base) {
    uint64_t checked = 0;

    // Exhaust all 2-adic residues through 16 steps. Three lifts test that the
    // selected polynomial is valid for the whole residue family, not only r.
    for (unsigned long steps = 1; steps <= 16; ++steps) {
        const unsigned long count = 1UL << steps;
        for (unsigned long residue = 0; residue < count; ++residue) {
            const mpz_class r(residue);
            const StandardPolynomial p = polynomial_fast(r, steps, base);

            for (unsigned long lift : {0UL, 1UL, 17UL}) {
                mpz_class n = r + (mpz_class(lift) << steps);
                if (n == 0) continue;
                const mpz_class expected = scalar_steps(n, steps);
                const mpz_class actual = evaluate(p, n);
                if (actual != expected) {
                    throw std::runtime_error(
                        "polynomial/scalar mismatch at steps=" + std::to_string(steps) +
                        ", residue=" + std::to_string(residue) +
                        ", lift=" + std::to_string(lift)
                    );
                }
                ++checked;
            }
        }
    }

    std::cout << "self_test=passed\n";
    std::cout << "residue_family_cases=" << checked << "\n";
}

static mpz_class deterministic_random_integer(
    unsigned long decimal_digit_target,
    uint64_t seed
) {
    constexpr long double LOG2_10 = 3.32192809488736234787L;
    const unsigned long bit_count = static_cast<unsigned long>(
        static_cast<long double>(decimal_digit_target) * LOG2_10
    );
    const size_t word_count = (bit_count + 63UL) / 64UL;

    std::mt19937_64 rng(seed);
    std::vector<uint64_t> words(word_count);
    for (uint64_t& word : words) word = rng();

    const unsigned long high_bits = bit_count % 64UL;
    if (high_bits == 0) {
        words.back() |= (uint64_t(1) << 63);
    } else {
        words.back() &= ((uint64_t(1) << high_bits) - 1);
        words.back() |= (uint64_t(1) << (high_bits - 1));
    }

    mpz_class n;
    mpz_import(
        n.get_mpz_t(),
        words.size(),
        -1,                 // least-significant word first
        sizeof(uint64_t),
        0,                  // native byte order within each word
        0,
        words.data()
    );
    if (n <= 1) throw std::runtime_error("random generator produced a trivial input");
    return n;
}

struct RunReport {
    unsigned long macro_steps = 0;
    uint64_t elementary_steps = 0;
    unsigned long initial_bits = 0;
    unsigned long maximum_bits = 0;
    double elapsed_seconds = 0;
};

static RunReport verify_one(
    mpz_class n,
    const BaseTable& base,
    unsigned long denominator,
    unsigned long max_macro_steps
) {
    if (n <= 1) throw std::invalid_argument("input must be greater than one");
    if (denominator < 2 || denominator > 5) {
        throw std::invalid_argument("macro-step denominator must be in [2,5]");
    }

    RunReport report;
    report.initial_bits = mpz_sizeinbase(n.get_mpz_t(), 2);
    report.maximum_bits = report.initial_bits;

    const auto start = std::chrono::steady_clock::now();

    while (n != 1 && report.macro_steps < max_macro_steps) {
        const unsigned long bits = mpz_sizeinbase(n.get_mpz_t(), 2);
        const unsigned long step_size = std::max(1UL, bits / denominator);
        const mpz_class residue = mod_power_of_two(n, step_size);
        const StandardPolynomial p = polynomial_fast(residue, step_size, base);
        mpz_class next = evaluate(p, n);

        if (next == 0) throw std::runtime_error("positive Collatz orbit reached zero");
        if (step_size > std::numeric_limits<uint64_t>::max() - report.elementary_steps) {
            throw std::overflow_error("elementary-step counter overflow");
        }

        report.elementary_steps += step_size;
        ++report.macro_steps;
        report.maximum_bits = std::max(
            report.maximum_bits,
            static_cast<unsigned long>(mpz_sizeinbase(next.get_mpz_t(), 2))
        );
        n = std::move(next);
    }

    const auto stop = std::chrono::steady_clock::now();
    report.elapsed_seconds = std::chrono::duration<double>(stop - start).count();

    if (n != 1) {
        throw std::runtime_error(
            "inconclusive: did not reach 1 within the macro-step budget; no counterexample inferred"
        );
    }
    return report;
}

static unsigned long parse_unsigned(const char* text, const char* name) {
    char* end = nullptr;
    const unsigned long value = std::strtoul(text, &end, 10);
    if (end == text || *end != '\0') {
        throw std::invalid_argument(std::string("invalid value for ") + name);
    }
    return value;
}

int main(int argc, char** argv) {
    try {
        unsigned long digits = 10'000'000UL;
        unsigned long denominator = 2;
        unsigned long max_macro_steps = 10'000;
        uint64_t seed = 0xC011A7ZULL; // overwritten below with a valid fixed seed
        seed = 0xC011A7ULL;

        bool run_self_test = false;
        for (int i = 1; i < argc; ++i) {
            const std::string arg(argv[i]);
            if (arg == "--self-test") {
                run_self_test = true;
            } else if (arg == "--digits" && i + 1 < argc) {
                digits = parse_unsigned(argv[++i], "--digits");
            } else if (arg == "--denominator" && i + 1 < argc) {
                denominator = parse_unsigned(argv[++i], "--denominator");
            } else if (arg == "--max-macro-steps" && i + 1 < argc) {
                max_macro_steps = parse_unsigned(argv[++i], "--max-macro-steps");
            } else if (arg == "--seed" && i + 1 < argc) {
                seed = std::stoull(argv[++i], nullptr, 0);
            } else {
                throw std::invalid_argument("unknown or incomplete argument: " + arg);
            }
        }

        const BaseTable base = build_base_table();
        if (run_self_test) self_test(base);

        const mpz_class input = deterministic_random_integer(digits, seed);
        std::cout << "target_decimal_digits_approx=" << digits << "\n";
        std::cout << "input_bit_length=" << mpz_sizeinbase(input.get_mpz_t(), 2) << "\n";
        std::cout << "seed=" << seed << "\n";
        std::cout << "macro_step_denominator=" << denominator << "\n";

        const RunReport report = verify_one(input, base, denominator, max_macro_steps);
        std::cout << "status=reached_1\n";
        std::cout << "macro_steps=" << report.macro_steps << "\n";
        std::cout << "elementary_steps=" << report.elementary_steps << "\n";
        std::cout << "maximum_bit_length=" << report.maximum_bits << "\n";
        std::cout << "elapsed_seconds=" << report.elapsed_seconds << "\n";

        struct rusage usage {};
        if (getrusage(RUSAGE_SELF, &usage) == 0) {
            std::cout << "peak_rss_kib=" << usage.ru_maxrss << "\n";
        }
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}
