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

int main() {
    check_grid(80, 80);
    check_grid(121, 37);
    check_grid(37, 121);
}
