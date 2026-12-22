#include <algorithm>
#include <cassert>
#include <cmath>
#include <utility>

#include "../raylib/include/raylib.h"
#include "../raylib/include/raymath.h"

#include "../include/solver.hpp"

constexpr int VELOCITY_LINE_THICKNESS = 3;

// Clamps value to range [range_start, range_end], making sure it can never be out of that range
inline double constrain(double value, double range_start, double range_end) {
    return (value > range_end) ? range_end : (value < range_start) ? range_start : value;
}

// Translate value from range [cur_min, cur_max] to [res_min, res_max]. For example, 0.5 tranlated from [0, 1] to [0, 10] is 5.
double translate_value(double value, double cur_min, double cur_max, double res_min, double res_max) {
    value = constrain(value, cur_min, cur_max); 

    double cur_range = cur_max - cur_min;
    double res_range = res_max - res_min;

    double normalised_value = (value - cur_min) / cur_range;

    return res_min + normalised_value * res_range;
}

struct Sample {
    int x, y;
    Real fx, fy;

    Sample(Real px, Real py, int nx, int ny) {
        px = std::clamp(px, Real(0.5), nx + Real(0.5));
        py = std::clamp(py, Real(0.5), ny + Real(0.5));
        x = std::min(int(px), nx - 2);
        y = std::min(int(py), ny - 2);
        fx = px - x;
        fy = py - y;
    }

    Real interpolate(const ScalarField& field) const {
        const auto* a = field[x] + y;
        const auto* b = field[x + 1] + y;
        return (1 - fx) * ((1 - fy) * a[0] + fy * a[1]) +
                    fx * ((1 - fy) * b[0] + fy * b[1]);
    }
};

static Color get_colour_temp(Color color, Color complement, double val, double min, double max) {
    return (Color){
        (unsigned char) translate_value(val, min, max, complement.r, color.r),
        (unsigned char) translate_value(val, min, max, complement.g, color.g),
        (unsigned char) translate_value(val, min, max, complement.b, color.b),
        (unsigned char) translate_value(std::abs(val), 0, max, 0, 255),
    };
}

ScalarField::ScalarField(int rows, int cols)
    : rows(rows), cols(cols), elements(rows * cols, 0) {}

ScalarField ScalarField::operator+(const ScalarField& b) {
    ScalarField result(rows, cols);

    for (int i = 1; i < rows - 1; i++) {
        for (int j = 1; j < cols - 1; j++) {
            result[i][j] = (*this)[i][j] + b[i][j];
        }
    }

    return result;
}

ScalarField ScalarField::operator-(const ScalarField& b) {
    ScalarField result(rows, cols);

    for (int i = 1; i < rows - 1; i++) {
        for (int j = 1; j < cols - 1; j++) {
            result[i][j] = (*this)[i][j] - b[i][j];
        }
    }

    return result;
}

// Set the boundaries (the values on the edges) of the field to a given value bnd_val. The default is 0.0.
void ScalarField::set_bounds(double bnd_val) {
    if (rows == 0 || cols == 0) return;

    for (int i = 0; i < rows; i++) {
        (*this)[i][0] = (*this)[i][cols - 1] = bnd_val;
    }

    for (int j = 0; j < cols; j++) {
        (*this)[0][j] = (*this)[rows - 1][j] = bnd_val;
    }
}

void ScalarField::reset() {
    std::fill(elements.begin(), elements.end(), 0);
}

Fluid::Fluid(int _nx, int _ny, double _diff, double _visc, double _dt) {
    nx = _nx;
    ny = _ny;
    resolution = std::sqrt(double(nx) * ny);
    diffusion = _diff;
    viscosity = _visc;
    dt = _dt;

    for (int colour = 0; colour < 2; ++colour) {
        work[colour] = ScalarField(nx, (ny - 1) / 2 + 2);
        rhs[colour] = ScalarField(nx, (ny - 1) / 2 + 2);
    }
    density_temp = ScalarField(nx, ny);
    density = ScalarField(nx, ny);

    velocity = VectorField (
        ScalarField(nx, ny),
        ScalarField(nx, ny)
    );

    velocity_prev = VectorField (
        ScalarField(nx, ny),
        ScalarField(nx, ny)
    );
}

VectorField::VectorField(ScalarField _x, ScalarField _y)
    : x(std::move(_x)), y(std::move(_y)) {}

VectorField VectorField::operator+(const VectorField& b) {
    return VectorField(x + b.x, y + b.y);
}

VectorField VectorField::operator-(const VectorField& b) {
    return VectorField(x - b.x, y - b.y);
}

// https://en.wikipedia.org/wiki/Gradient
VectorField VectorField::grad(double h) {
    VectorField result(x, y);

    for (int i = 1; i < x.rows - 1; i++) {
        for (int j = 1; j < y.cols - 1; j++) {
            result.x[i][j] = 0.5 * (x[i+1][j] - x[i-1][j]) * h;
            result.y[i][j] = 0.5 * (x[i][j+1] - x[i][j-1]) * h;
        }
    }

    return result;
}

// https://en.wikipedia.org/wiki/Divergence
ScalarField VectorField::div(double h) {
    ScalarField result(x.rows, x.cols);

    for (int i = 1; i < x.rows - 1; i++) {
        for (int j = 1; j < y.cols - 1; j++) {
            result[i][j] = -0.5 * (
                    x[i+1][j] - x[i-1][j] +
                    y[i][j+1] - y[i][j-1]

                ) / h;
        }
    }

    return result;
}

// https://scicomp.stackexchange.com/questions/21915/discrete-definitions-of-curl-nabla-times-f
ScalarField VectorField::curl(double h) {
    ScalarField result(x.rows, x.cols);

    for (int i = 1; i < x.rows - 1; i++) {
        for (int j = 1; j < y.cols - 1; j++) {
            double dv_dx = (y[i+1][j] - y[i-1][j]) / (2*h);
            double du_dy = (x[i][j+1] - x[i][j-1]) / (2*h);

            result[i][j] = dv_dx - du_dy;
        }
    }

    return result;
}

// Packed index k starts at 1. Adjacent cells along y share k, with the odd
// cell first. Which colour owns that odd cell alternates with x.
static void pack(const ScalarField& field, ScalarField (&packed)[2]) {
    for (int i = 1; i < field.rows - 1; ++i) {
        auto* odd = packed[(i + 1) & 1][i];
        auto* even = packed[i & 1][i];
        const int pairs = (field.cols - 2) / 2;
        for (int k = 1; k <= pairs; ++k) {
            odd[k] = field[i][2*k - 1];
            even[k] = field[i][2*k];
        }
        if (field.cols & 1) odd[pairs + 1] = field[i][field.cols - 2];
    }
}

static void unpack(ScalarField& field, const ScalarField (&packed)[2]) {
    for (int i = 1; i < field.rows - 1; ++i) {
        const auto* odd = packed[(i + 1) & 1][i];
        const auto* even = packed[i & 1][i];
        const int pairs = (field.cols - 2) / 2;
        for (int k = 1; k <= pairs; ++k) {
            field[i][2*k - 1] = odd[k];
            field[i][2*k] = even[k];
        }
        if (field.cols & 1) field[i][field.cols - 2] = odd[pairs + 1];
    }
    field.set_bounds();
}

template<bool check>
static Real sweep(ScalarField& out, const ScalarField& other, const ScalarField& source,
                  int colour, int ny, Real a, Real inverse) {
    Real max_change = 0;
    for (int i = 1; i < out.rows - 1; ++i) {
        const bool odd = (i & 1) != colour;
        const int count = (ny - 2 + odd) / 2;
        const auto* left = other[i - 1];
        const auto* right = other[i + 1];
        const auto* same = other[i];
        const auto* shifted = same + (odd ? -1 : 1);
        const auto* b = source[i];
        auto* row = out[i];
        for (int k = 1; k <= count; ++k) {
            const Real next = (b[k] + a * (left[k] + right[k] + same[k] + shifted[k])) * inverse;
            if constexpr (check) max_change = std::max(max_change, std::abs(next - row[k]));
            row[k] = next;
        }
    }
    return max_change;
}

void Fluid::gauss_seidel_solve(ScalarField &x, ScalarField &x0, double field_coefficient, int iter) {
    assert(x.rows == nx && x.cols == ny && x0.rows == nx && x0.cols == ny);
    if (iter <= 0) return;
    const Real a = field_coefficient;
    if (a == 0) {
        x = x0;
        x.set_bounds();
        return;
    }

    // Only interiors are packed or written. Padding and boundary cells stay zero.
    pack(x0, rhs);
    pack(x, work);
    const Real inverse = 1 / (4 * a + 1);
    // Strong diffusion and pressure typically need the entire sweep budget.
    // Only measure convergence when the iteration contracts quickly.
    const bool adaptive = a < 1;
    Real peak = 0;
    if (adaptive) {
        for (Real v : x0.elements) peak = std::max(peak, std::abs(v));
    }
    const Real tolerance = peak * Real(1e-6);
    for (int k = 1; k <= iter; ++k) {
        sweep<false>(work[0], work[1], rhs[0], 0, ny, a, inverse);
        if (adaptive && k % 4 == 0 && k < iter) {
            const Real change = sweep<true>(work[1], work[0], rhs[1], 1, ny, a, inverse);
            if (change <= tolerance) break;
        } else {
            sweep<false>(work[1], work[0], rhs[1], 1, ny, a, inverse);
        }
    }
    unpack(x, work);
}

void Fluid::advect(ScalarField &field, ScalarField &field_prev, ScalarField &vel_x, ScalarField &vel_y) {
    const Real displacement = dt * (resolution - 2);
    for (int i = 1; i < nx - 1; ++i) {
        for (int j = 1; j < ny - 1; ++j) {
            Sample sample(i - displacement * vel_x[i][j], j - displacement * vel_y[i][j], nx, ny);
            field[i][j] = sample.interpolate(field_prev);
        }
    }
    field.set_bounds();
}

void Fluid::advect_velocity() {
    const Real displacement = dt * (resolution - 2);
    for (int i = 1; i < nx - 1; ++i) {
        for (int j = 1; j < ny - 1; ++j) {
            Sample sample(i - displacement * velocity_prev.x[i][j],
                          j - displacement * velocity_prev.y[i][j], nx, ny);
            velocity.x[i][j] = sample.interpolate(velocity_prev.x);
            velocity.y[i][j] = sample.interpolate(velocity_prev.y);
        }
    }
    velocity.x.set_bounds();
    velocity.y.set_bounds();
}

void Fluid::project_velocity() {
    // The advection output buffers are available as scratch until the projection ends.
    auto& pressure = velocity.x;
    auto& divergence = velocity.y;
    auto& u = velocity_prev.x;
    auto& v = velocity_prev.y;
    pressure.reset();
    const Real scale = -0.5 / resolution;
    for (int i = 1; i < nx - 1; ++i) {
        for (int j = 1; j < ny - 1; ++j) {
            divergence[i][j] = scale * (u[i+1][j] - u[i-1][j] + v[i][j+1] - v[i][j-1]);
        }
    }
    divergence.set_bounds();
    // Retain the original damped pressure equation (5p - sum(neighbours) = divergence).
    gauss_seidel_solve(pressure, divergence, 1);

    const Real gradient = 0.5 * resolution;
    for (int i = 1; i < nx - 1; ++i) {
        for (int j = 1; j < ny - 1; ++j) {
            u[i][j] -= gradient * (pressure[i+1][j] - pressure[i-1][j]);
            v[i][j] -= gradient * (pressure[i][j+1] - pressure[i][j-1]);
        }
    }
    u.set_bounds();
    v.set_bounds();
}

void Fluid::diffuse_velocity() {
    double velocity_diffusion = dt * viscosity * resolution * resolution;

    gauss_seidel_solve(velocity_prev.x, velocity.x, velocity_diffusion);
    gauss_seidel_solve(velocity_prev.y, velocity.y, velocity_diffusion);
}

void Fluid::diffuse_density() {
    double density_diffusion = dt * diffusion * resolution * resolution;
    gauss_seidel_solve(density_temp, density, density_diffusion);
}

void Fluid::step() {
    diffuse_velocity();
    project_velocity();
    advect_velocity();

    diffuse_density();
    advect(density, density_temp, velocity.x, velocity.y);
}

void Fluid::add_density(int x, int y, double amt) {
    density[std::clamp(x, 0, nx-1)][std::clamp(y, 0, ny-1)] += amt;
}

void Fluid::add_velocity(int x, int y, double amt_x, double amt_y) {    
    velocity.x[std::clamp(x, 0, nx-1)][std::clamp(y, 0, ny-1)] += amt_x;
    velocity.y[std::clamp(x, 0, nx-1)][std::clamp(y, 0, ny-1)] += amt_y;
}

void Fluid::render_density(float scale, Color colour, float particle_size) {
    for (int i = 1; i < nx - 1; i++) {
        for (int j = 1; j < ny - 1; j++) {
            const Real dens = density[i][j];
            if (dens < 1.f/255) continue;
            colour.a = static_cast<unsigned char>(std::min(dens, Real(1)) * 255);
            DrawRectangleRec({i*scale, j*scale, particle_size*scale, particle_size*scale}, colour);
        }
    }
}

void Fluid::render_velocity(float scale, Color colour, float line_length) {
    for (int i = 1; i < nx - 1; i++) {
        for (int j = 1; j < ny - 1; j++) {
            Vector2 position = {.x = (float) (i*scale), .y = (float) (j*scale) };
            Vector2 cell_velocity = {.x = (float) velocity.x[i][j], .y = (float) velocity.y[i][j]};
            Vector2 cell_velocity_normal = Vector2Normalize(cell_velocity) * line_length;

            if (cell_velocity_normal == Vector2Zero()) DrawPixelV(position, colour);
            else DrawLineEx(position, cell_velocity_normal + position, VELOCITY_LINE_THICKNESS, colour);
        }
    }
}

void Fluid::render_vorticity(float scale, Color colour, float particle_size) {
    const double colour_rng = viscosity == 0 ? 0.02 : 0.05;
    const Vector3 hsv = ColorToHSV(colour);
    const Color complement = ColorFromHSV((int(hsv.x) + 180) % 360, hsv.y, hsv.z);
    for (int i = 2; i < nx - 2; i++) {
        for (int j = 2; j < ny - 2; j++) {
            const Real vort = 0.5f * (velocity.y[i+1][j] - velocity.y[i-1][j] -
                                      (velocity.x[i][j+1] - velocity.x[i][j-1]));
            if (std::abs(vort) < colour_rng / 255) continue;
            DrawRectangleRec({i*scale, j*scale, (particle_size/4)*scale, (particle_size/4)*scale},
                    get_colour_temp(colour, complement, vort, -colour_rng, colour_rng));
        }
    }
}

void Fluid::fade_density(double fade) {
    for (Real& value : density.elements) {
        value = std::clamp(value - Real(fade), Real(0), Real(1));
    }
}

void Fluid::reset() {
    density_temp.reset();
    density.reset();
    velocity.x.reset();
    velocity.y.reset();
    velocity_prev.x.reset();
    velocity_prev.y.reset();
}
