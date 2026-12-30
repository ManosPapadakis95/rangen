// Standalone ThreadSanitizer harness. Random.h needs only zigg and the standard
// library, so this runs the generator core with no R and no Rcpp in the way.
#include <rangen2/Random.h>
#include <cstdio>
#include <vector>
#include <string>
#include <thread>

static const size_t NCOL = 8, NROW = 20000;

// Mirrors what colRng does: one Seed per column, one distribution object per
// column, columns filled in parallel.
template <class Dist, class... Args>
double run(int threads, Args... args)
{
    rangen2::Seed parent(12345);
    std::vector<rangen2::Seed> seeds = parent.derive(NCOL);
    std::vector<double> out(NROW * NCOL, 0.0);

    // std::thread, not OpenMP: TSan understands pthread_join, while GCC's
    // libgomp barriers are not annotated for it and get reported as races
    // between code before and after the barrier.
    auto work = [&](size_t from, size_t to) {
        for (size_t i = from; i < to; ++i) {
            Dist d(args...);
            d.setSeed(&seeds[i]);
            for (size_t j = 0; j < NROW; ++j) out[i * NROW + j] = d();
        }
    };
    std::vector<std::thread> ts;
    const size_t chunk = (NCOL + threads - 1) / threads;
    for (int t = 0; t < threads; ++t) {
        const size_t from = t * chunk, to = std::min(NCOL, from + chunk);
        if (from < to) ts.emplace_back(work, from, to);
    }
    for (auto &t : ts) t.join();

    double s = 0;
    for (double v : out) s += v;
    return s;
}

int main(int argc, char **argv)
{
    const std::string which = argc > 1 ? argv[1] : "all";
    const int threads = argc > 2 ? std::atoi(argv[2]) : 2;
    double s = 0;

    if (which == "gamma_shared")   s = run<rangen2::Gamma>(threads, 2.0, 1.0);
    else if (which == "gamma_own") s = run<rangen2::Gamma_parallel>(threads, 2.0, 1.0);
    else if (which == "cauchy_shared") s = run<rangen2::Cauchy>(threads, 0.0, 1.0);
    else if (which == "cauchy_own")    s = run<rangen2::Cauchy_parallel>(threads, 0.0, 1.0);
    else if (which == "beta_own")      s = run<rangen2::Beta_parallel>(threads, 2.0, 3.0);
    else if (which == "t_own")         s = run<rangen2::StudentT_parallel>(threads, 5.0, 0.0);
    else if (which == "exp_own")       s = run<rangen2::Exp_parallel>(threads, 2.0);
    else if (which == "chisq_own")     s = run<rangen2::Chisq_parallel>(threads, 4.0);
    else if (which == "geom_own")      s = run<rangen2::Geom_parallel>(threads, 0.3);
    else if (which == "pareto_own")    s = run<rangen2::Pareto_parallel>(threads, 3.0, 2.0);
    else if (which == "frechet_own")   s = run<rangen2::Frechet_parallel>(threads, 2.0, 0.0, 1.0);
    else if (which == "laplace_own")   s = run<rangen2::Laplace_parallel>(threads, 0.0, 1.0);
    else if (which == "gumbel_own")    s = run<rangen2::Gumbel_parallel>(threads, 0.0, 1.0);
    else if (which == "arcsine_own")   s = run<rangen2::Arcsine_parallel>(threads, 0.0, 1.0);
    else if (which == "betaone_own")   s = run<rangen2::BetaOne_parallel>(threads, 2.0);
    else if (which == "unif_own")      s = run<rangen2::rUniform>(threads, 0.0, 1.0);
    else { std::fprintf(stderr, "unknown: %s\n", which.c_str()); return 2; }

    std::printf("%s threads=%d checksum=%.6f\n", which.c_str(), threads, s / (NROW * NCOL));
    return 0;
}
