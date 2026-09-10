template<typename RNG>
class ZigguratNormal_64 : public RNG {
private:
    static constexpr int N = 128;  // Number of layers
    static constexpr double R = 3.442619855899;  // Right-most x value
    
    // Precomputed tables
    double x[N + 1];
    double y[N + 1];
    uint64_t k[N];
    double w[N];
    double f[N];
    
    // Initialize the ziggurat tables
    void initialize() {
        constexpr double v = 9.91256303526217e-3;  // Area of each rectangle
        constexpr double m = 1ULL << 63;  // 2^63 for scaling
        constexpr double rr = -0.5 * R * R;
        
        // Set up the rightmost layer
        x[0] = v / std::exp(rr);
        x[1] = R;
        x[N] = 0.0;
        
        // Set up remaining layers
        for (int i = 2; i < N; ++i) {
            x[i] = std::sqrt(-2.0 * std::log(v / x[i - 1] + std::exp(-0.5 * x[i - 1] * x[i - 1])));
        }
        
        // Precompute y values (pdf values at x)
        for (int i = 0; i < N; ++i) {
            y[i] = std::exp(-0.5 * x[i] * x[i]);
        }
        y[N] = 0.0;
        
        // Precompute k and w values for fast lookup
        for (int i = 0; i < N; ++i) {
            k[i] = static_cast<uint64_t>((x[i] / x[i + 1]) * m);
            w[i] = x[i] / m;
            f[i] = y[i + 1] / y[i];
        }
    }
    
    // Generate uniform random uint64_t
    inline uint64_t random_uint64() {
        return this->pcg64_random_r();
    }
    
    // Generate uniform random double in [0, 1)
    inline double random_uniform() {
        return (this->pcg64_random_r() >> 11) * (1.0 / 9007199254740992.0);
    }
    
    // Tail sampling using Marsaglia's method
    double sample_tail() {
        double x, y;
        constexpr double r = -1.0 / R;
        do {
            x = std::log(random_uniform()) * r;
            y = -std::log(random_uniform());
        } while (y + y < x * x);
        return R + x;
    }
    
public:
    // Constructor with optional seed
    ZigguratNormal2(){
        this->setSeed(new Seed64(),true);
        initialize();
    }
    
    // Generate a standard normal random variable
    double operator()() {
        while (true) {
            uint64_t u = random_uint64();
            int i = u & 0x7F;  // Get layer index (lower 7 bits)
            int64_t sign = u & 0x80 ? -1 : 1;  // Get sign bit
            uint64_t j = u >> 8;  // Get x coordinate
            
            // Fast path: inside the rectangle
            if (j < k[i]) {
                return sign * j * w[i];
            }
            
            // Check if we're in the right wedge
            if (i == 0) {
                // Tail case
                return sign * sample_tail();
            }
            
            // Slower path: check if point is under the curve
            double xx = j * w[i];
            if (y[i + 1] + (y[i] - y[i + 1]) * random_uniform() < std::exp(-0.5 * xx * xx)) {
                return sign * xx;
            }
        }
    }
    
};