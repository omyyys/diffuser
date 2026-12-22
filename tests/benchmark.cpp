#include "../include/solver.hpp"

#include <algorithm>
#include <chrono>
#include <random>

// A repeatable moving source with occasional splashes. Time just the CPU
// simulation and fade, excluding input generation, startup and rendering.
static void benchmark(int nx, int ny, double diffusion, double viscosity) {
    Fluid fluid(nx, ny, diffusion, viscosity, 1.0 / 240);
    std::mt19937 random(777);
    std::vector<double> timings;
    using Clock = std::chrono::steady_clock;

    for (int t = 0; t < 120; ++t) {
        if (t % 60 == 0) {
            for (int k = 0; k < 120; ++k) {
                const int x = 3 + random() % (nx - 6);
                const int y = 3 + random() % (ny - 6);
                const int u = int(random() % 201) - 100;
                const int v = int(random() % 201) - 100;
                fluid.add_density(x, y, 1);
                fluid.add_velocity(x, y, u, v);
            }
        }
        const int x = nx * (0.5 + 0.29 * std::sin(t * 0.055));
        const int y = ny * (0.5 + 0.28 * std::cos(t * 0.08));
        fluid.add_velocity(x, y, 3 * std::cos(t * 0.055), -3 * std::sin(t * 0.08));
        fluid.add_density(x, y, 3);

        const auto start = Clock::now();
        fluid.step();
        fluid.fade_density(0.0003 + 0.001 * viscosity);
        const auto elapsed = Clock::now() - start;
        if (t >= 5) timings.push_back(std::chrono::duration<double, std::milli>(elapsed).count());
    }

    double mass = 0;
    for (const auto value : fluid.density.elements) mass += value;
    std::sort(timings.begin(), timings.end());
    std::printf("%dx%d  diff %.3f  visc %.3f  median %.3f ms  p95 %.3f ms  density sum %.3f\n",
                nx, ny, diffusion, viscosity, timings[timings.size()/2],
                timings[timings.size()*95/100], mass);
}

int main() {
    for (auto [nx, ny] : {std::pair{198, 129}, std::pair{247, 162}}) {
        benchmark(nx, ny, 0, 0);
        benchmark(nx, ny, 0.001, 0.001);
        benchmark(nx, ny, 0.01, 0.1);
    }
}
