// *Really* minimal PCG64 code, mirroring PCG32 by M.E. O'Neill / pcg-random.org
// Based on: https://www.pcg-random.org/pdf/hmc-cs-2014-0905.pdf
// Licensed under Apache License 2.0 (NO WARRANTY, etc. see website)

struct pcg64_random_t
{
    using type = __uint128_t;

    type initialState;
    type state;

    pcg64_random_t(type initialState, type state)
        : initialState(initialState), state(state) {}

    // Default seed: use get_cur_nano() for both the low and high 64 bits,
    // mirroring pcg32_random_t's default constructor behaviour.
    pcg64_random_t(uint64_t seedLo = get_cur_nano(),
                   uint64_t seedHi = get_cur_nano())
        : initialState(((type)seedHi << 64) | seedLo)
        , state      (((type)seedHi << 64) | seedLo)
    {}
};

class Integer_Core64
{
public:
    // Requirements for UniformRandomBitGenerator
    using result_type = uint64_t;
    static constexpr result_type min() { return std::numeric_limits<result_type>::min(); }
    static constexpr result_type max() { return std::numeric_limits<result_type>::max(); }

    inline void setSeed(Seed64* rng, bool owns_rng = false) const
    {
        this->rng      = rng;
        this->owns_rng = owns_rng;
    }

    Integer_Core64(const Integer_Core64&)            = delete;
    Integer_Core64& operator=(const Integer_Core64&) = delete;

protected:
    using Seed64 = pcg64_random_t;

    mutable Seed64* rng      = nullptr;
    mutable bool    owns_rng = false;

    Integer_Core64() {}

    ~Integer_Core64()
    {
        if (owns_rng && rng)
            delete rng;
    }

    result_type pcg64_random_r() const
    {
        if (rng)
        {
            // PCG64 — XSH RR output function, 128-bit LCG state
            // Multiplier and increment from the official PCG reference implementation:
            // https://github.com/imneme/pcg-cpp
            using u128 = __uint128_t;

            constexpr u128 kMultiplier =
                ((u128)2549297995355413924ULL << 64) | 4865540595714422341ULL;

            const u128 oldstate = rng->state;

            // Advance internal state (128-bit LCG step)
            rng->state = oldstate * kMultiplier + (rng->initialState | 1u);

            // Output function: XSH RR (xorshift high bits, random rotate)
            // Mirrors the PCG32 output function, scaled to 64-bit output.
            //
            //  xorshifted = ((old >> 29) ^ old) >> 58   — 64-bit result
            //  rot        = old >> 122                   — 6-bit rotation amount
            const result_type xorshifted =
                static_cast<result_type>(((oldstate >> 29u) ^ oldstate) >> 58u);
            const result_type rot =
                static_cast<result_type>(oldstate >> 122u);

            return (xorshifted >> rot) | (xorshifted << ((-rot) & 63u));
        }

        // Should never happen, but avoids undefined behaviour if
        // someone forgets to call setSeed() — mirrors PCG32 behaviour.
        return std::numeric_limits<result_type>::quiet_NaN();
    }
};



// *Really* minimal PCG64 code, mirroring PCG32 by M.E. O'Neill / pcg-random.org
// Based on: https://www.pcg-random.org/pdf/hmc-cs-2014-0905.pdf
// Licensed under Apache License 2.0 (NO WARRANTY, etc. see website)
// Portable implementation: uses two uint64_t instead of __uint128_t

class pcg64_random_t_port
{
    using type = uint64_t; // Each half of the 128-bit state is a uint64_t

    // 128-bit state stored as hi/lo pair
    type stateHi;
    type stateLo;

    // 128-bit initial state (increment) stored as hi/lo pair
    type initialStateHi;
    type initialStateLo;

    // Explicit constructor: full 128-bit control
    pcg64_random_t_port(type initialStateHi, type initialStateLo,
                   type stateHi,        type stateLo)
        : initialStateHi(initialStateHi), initialStateLo(initialStateLo)
        , stateHi(stateHi),               stateLo(stateLo)
    {}

    // Default constructor: mirrors pcg32_random_t — get_cur_nano() for each word
    pcg64_random_t_port(type seedLo = get_cur_nano(),
                   type seedHi = get_cur_nano())
        : initialStateHi(seedHi), initialStateLo(seedLo)
        , stateHi(seedHi),        stateLo(seedLo)
    {}
};

class Integer_Core64_port
{
public:
    // Requirements for UniformRandomBitGenerator
    using result_type = uint64_t;
    static constexpr result_type min() { return std::numeric_limits<result_type>::min(); }
    static constexpr result_type max() { return std::numeric_limits<result_type>::max(); }

    inline void setSeed(Seed64* rng, bool owns_rng = false) const
    {
        this->rng      = rng;
        this->owns_rng = owns_rng;
    }

    Integer_Core64(const Integer_Core64&)            = delete;
    Integer_Core64& operator=(const Integer_Core64&) = delete;

protected:
    using Seed64 = pcg64_random_t_port;

    mutable Seed64* rng      = nullptr;
    mutable bool    owns_rng = false;

    Integer_Core64() {}

    ~Integer_Core64()
    {
        if (owns_rng && rng)
            delete rng;
    }

    // -------------------------------------------------------------------
    // 128-bit arithmetic helpers (portable, no __uint128_t)
    // -------------------------------------------------------------------

    // Multiply two 128-bit numbers (hi/lo pairs),
    // keeping only the low 128 bits (all PCG needs).
    //
    // Expanding (aHi:aLo) * (bHi:bLo) mod 2^128:
    //   = aLo*bLo + (aLo*bHi + aHi*bLo)*2^64   (aHi*bHi >= 2^128, dropped)
    //
    // aLo*bLo itself is split into 32-bit halves to avoid overflow:
    //   aLo = aL1:aL0,  bLo = bL1:bL0
    static void mul128(uint64_t  aHi, uint64_t  aLo,
                       uint64_t  bHi, uint64_t  bLo,
                       uint64_t& rHi, uint64_t& rLo) noexcept
    {
        const uint64_t aL0 = aLo & 0xFFFFFFFFULL;
        const uint64_t aL1 = aLo >> 32;
        const uint64_t bL0 = bLo & 0xFFFFFFFFULL;
        const uint64_t bL1 = bLo >> 32;

        const uint64_t p00 = aL0 * bL0;
        const uint64_t p01 = aL0 * bL1;
        const uint64_t p10 = aL1 * bL0;
        const uint64_t p11 = aL1 * bL1;

        const uint64_t mid = (p00 >> 32) + (p01 & 0xFFFFFFFFULL) + p10;

        rLo  = (p00 & 0xFFFFFFFFULL) | (mid << 32);
        rHi  = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
        rHi += aLo * bHi + aHi * bLo; // cross terms
    }

    // Add two 128-bit numbers with carry propagation
    static void add128(uint64_t& rHi, uint64_t& rLo,
                       uint64_t  aHi, uint64_t  aLo) noexcept
    {
        const uint64_t newLo = rLo + aLo;
        const uint64_t carry = (newLo < rLo) ? 1ULL : 0ULL;
        rLo  = newLo;
        rHi += aHi + carry;
    }

    // -------------------------------------------------------------------
    // PCG64 core — XSH RR output function scaled to 128-bit state
    //
    // Mirrors PCG32's XSH RR, with bit widths scaled up:
    //   PCG32 (64-bit  state → 32-bit output): shift=18, xshift=27, rotbits=5
    //   PCG64 (128-bit state → 64-bit output): shift=29, xshift=58, rotbits=6
    // -------------------------------------------------------------------
    result_type pcg64_random_r() const
    {
        if (rng)
        {
            // Official PCG64 multiplier (from pcg-cpp reference implementation)
            // = 2549297995355413924 * 2^64 + 4865540595714422341
            constexpr uint64_t kMulHi = 2549297995355413924ULL;
            constexpr uint64_t kMulLo = 4865540595714422341ULL;

            // Capture old state for output (max ILP — mirrors PCG32)
            const uint64_t oldHi = rng->stateHi;
            const uint64_t oldLo = rng->stateLo;

            // Advance: state = state * multiplier + (increment | 1)
            // Increment must be odd to ensure full 2^128 period
            uint64_t newHi = 0, newLo = 0;
            mul128(oldHi, oldLo, kMulHi, kMulLo, newHi, newLo);
            add128(newHi, newLo,
                   rng->initialStateHi,
                   rng->initialStateLo | 1ULL);

            rng->stateHi = newHi;
            rng->stateLo = newLo;

            // Output function: XSH RR
            //
            // Step 1 — ">> 29" on 128-bit old state:
            //   hi part: oldHi >> 29
            //   lo part: (oldLo >> 29) | (oldHi << 35)  ← carry bits from hi
            const uint64_t sHi = oldHi >> 29;
            const uint64_t sLo = (oldLo >> 29) | (oldHi << 35);

            // Step 2 — XOR with original 128-bit state
            const uint64_t xHi = sHi ^ oldHi;
            const uint64_t xLo = sLo ^ oldLo;

            // Step 3 — ">> 58" on the 128-bit xor result (keep low 64 bits)
            const result_type xorshifted = (xLo >> 58) | (xHi << 6);

            // Step 4 — rotation amount: top 6 bits of old state (bits 122..127)
            const result_type rot = static_cast<result_type>(oldHi >> 58);

            return (xorshifted >> rot) | (xorshifted << ((-rot) & 63u));
        }

        // Should never happen — mirrors PCG32's quiet_NaN fallback
        return std::numeric_limits<result_type>::quiet_NaN();
    }
};