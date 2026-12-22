#include "../include/solver.hpp"

#include <cassert>

static void check_grid(int nx, int ny) {
    Fluid fluid(nx, ny, 0, 0, 1.0 / 240);
    const int x = nx - 2, y = ny - 2;
    fluid.add_density(nx + 1, ny + 1, 1);
    fluid.add_velocity(nx + 1, ny + 1, 2, 3);
    assert(fluid.density[nx - 1][ny - 1] == 1);
    assert(fluid.velocity.y[nx - 1][ny - 1] == 3);
    fluid.reset();

    // Exercise the far end of the longer dimension, including both derivatives.
    fluid.add_velocity(x - 1, y, 2, 4);
    fluid.add_velocity(x, y - 1, 6, 8);
    const auto gradient = fluid.velocity.grad();
    assert(gradient.x[x][y] == -1 && gradient.y[x][y] == -3);
    assert(fluid.velocity.curl()[x][y] == 1);
    assert(fluid.velocity.div()[x][y] == 5);
    fluid.reset();

    fluid.add_density(x, y, 1);
    fluid.step();
    fluid.fade_density(0.25);
    assert(fluid.density[x][y] == 0.75);
    assert(fluid.density[nx - 1][ny - 1] == 0);

    fluid.diffusion = fluid.viscosity = 0.001;
    fluid.add_velocity(x, y, -2, -1);
    fluid.step();
    assert(fluid.density[x - 1][y] > 0 && fluid.density[x][y - 1] > 0);
    fluid.reset();
    assert(fluid.density[x][y] == 0 && fluid.velocity.x[x][y] == 0);
}

// Reference checkerboard update on an unpacked field. Compare every cell,
// including the unpaired end of odd rows and all zero boundaries.
static void check_sweeps(int nx, int ny) {
    Fluid fluid(nx, ny, 0, 0, 1.0 / 240);
    ScalarField source(nx, ny), actual(nx, ny);
    for (int i = 1; i < nx - 1; ++i) {
        for (int j = 1; j < ny - 1; ++j) {
            source[i][j] = std::sin(i + j * 0.7);
            actual[i][j] = std::cos(i * j);
        }
    }
    for (double a : {1., 0.08, 0.6, 16., 0.}) {
        ScalarField expected = actual;
        for (int step = 0; step < 20; ++step) {
            for (int colour = 0; colour < 2; ++colour) {
                for (int i = 1; i < nx - 1; ++i) {
                    for (int j = 1; j < ny - 1; ++j) {
                        if ((i + j) % 2 != colour) continue;
                        const double sum = expected[i-1][j] + expected[i+1][j]
                                         + expected[i][j-1] + expected[i][j+1];
                        expected[i][j] = (source[i][j] + a * sum) / (1 + 4 * a);
                    }
                }
            }
        }
        fluid.gauss_seidel_solve(actual, source, a);
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                assert(std::abs(expected[i][j] - actual[i][j]) < 5e-6);
            }
        }
    }
}

static void check_advection() {
    Fluid fluid(31, 24, 0, 0, 1.0 / 240);
    fluid.add_velocity(7, 16, 2, -3);
    fluid.add_velocity(8, 16, -1, 4);
    fluid.step();
    ScalarField u(31, 24), v(31, 24);
    auto& prev = fluid.velocity_prev;
    fluid.advect(u, prev.x, prev.x, prev.y);
    fluid.advect(v, prev.y, prev.x, prev.y);
    for (size_t i = 0; i < u.elements.size(); ++i) {
        assert(std::abs(fluid.velocity.x.elements[i] - u.elements[i]) < 1e-6);
        assert(std::abs(fluid.velocity.y.elements[i] - v.elements[i]) < 1e-6);
    }
    fluid.reset();
    fluid.step();
    for (Real value : fluid.velocity.x.elements) assert(value == 0);
    for (Real value : fluid.velocity.y.elements) assert(value == 0);
}

int main() {
    check_sweeps(6, 7);
    check_sweeps(37, 122);
    check_sweeps(120, 37);
    check_advection();
    check_grid(80, 80);
    check_grid(121, 37);
    check_grid(37, 121);
}
